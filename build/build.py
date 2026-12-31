"""Builds the Sniper engine from the sources of this repository (Windows 10/11, 64-bit).

Produces, in --out (default: build-out next to this script):
  x091/bin/gapminer-cuda.dll   GPU sieve and primality kernels (CUDA + CGBN)
  x091/bin/x091-record.exe     host program: off-chain hunt, GMP verification
  x091/bin/libgmp-10.dll, libwinpthread-1.dll   copied from the UCRT64 toolchain

Needs:
  - Visual Studio 2022 (or Build Tools) with the "Desktop development with C++" workload (cl.exe, dumpbin).
  - NVIDIA CUDA Toolkit 12.8 (nvcc). The release was built with 12.8.
  - MSYS2 UCRT64 with g++ and GMP:  pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gmp

Usage:
  python build.py [--ucrt C:\\msys64\\ucrt64] [--cuda "C:\\Program Files\\NVIDIA GPU Computing Toolkit\\CUDA\\v12.8"]
                  [--out DIR] [--host-only]
These are the same compiler commands and flags as the release build.
"""
import argparse, hashlib, os, shutil, subprocess as sp, sys, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / 'src'
STEMS = ('X16Sieve', 'X16Prp', 'X23PrpA', 'X23PrpB', 'X23PrpC', 'X24PrpLo', 'X24PrpMid', 'X26Scalar', 'X29Scalar')


def fail(msg):
    sys.exit('build failed: ' + msg)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest().upper()


def vs_env():
    """Environment of the Visual Studio x64 developer prompt."""
    vswhere = Path(os.environ.get('ProgramFiles(x86)', r'C:\Program Files (x86)')) / 'Microsoft Visual Studio/Installer/vswhere.exe'
    roots = []
    if vswhere.is_file():
        out = sp.run([str(vswhere), '-latest', '-products', '*', '-requires', 'Microsoft.VisualStudio.Component.VC.Tools.x86.x64',
                      '-property', 'installationPath'], capture_output=True, text=True).stdout.strip()
        if out:
            roots.append(Path(out))
    for base in (r'C:\Program Files\Microsoft Visual Studio\2022', r'C:\Program Files (x86)\Microsoft Visual Studio\2022'):
        roots.extend(Path(base).glob('*'))
    for r in roots:
        bat = r / 'VC/Auxiliary/Build/vcvars64.bat'
        if bat.is_file():
            out = sp.run('cmd /s /c ""%s" >nul && set"' % bat, capture_output=True, text=True, shell=True).stdout
            env = dict(line.split('=', 1) for line in out.splitlines() if '=' in line)
            if 'VCToolsVersion' in env or 'VCTOOLSVERSION' in env:
                return env
    fail('Visual Studio 2022 with the C++ x64 tools not found')


def build_cuda(args, obj, bin_dir, gmp_h):
    env = vs_env()
    cuda = Path(args.cuda or os.environ.get('CUDA_PATH_V12_8') or os.environ.get('CUDA_PATH')
                or r'C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.8')
    nvcc = cuda / 'bin/nvcc.exe'
    if not nvcc.is_file():
        fail('nvcc.exe not found under %s (use --cuda)' % cuda)
    env['PATH'] = str(nvcc.parent) + os.pathsep + env['PATH']
    env['CUDA_PATH'] = str(cuda)
    # cl.exe only needs gmp.h from the toolchain, not the MinGW search paths.
    shutil.copyfile(gmp_h, obj / 'gmp.h')
    flags = ['-m64', '-std=c++17', '-O3', '--default-stream=per-thread', '--cudart=static',
             '-gencode=arch=compute_86,code=sm_86', '-gencode=arch=compute_86,code=compute_86',
             '-Xcompiler=/MD,/bigobj,/Zc:preprocessor', '-Xptxas=-v', '-I', str(obj), '-I', str(SRC / 'cgbn/include')]
    objects = []
    for stem in STEMS:
        out = obj / (stem + '.obj')
        print('nvcc', stem, flush=True)
        sp.run([str(nvcc), *flags, '-c', str(SRC / 'cuda' / (stem + '.cu')), '-o', str(out)], env=env, cwd=obj, check=True)
        objects.append(str(out))
    dll = bin_dir / 'gapminer-cuda.dll'
    sp.run([str(nvcc), '-m64', '--shared', '--cudart=static', '-Xcompiler=/MD', *objects, '-o', str(dll)], env=env, cwd=obj, check=True)
    exports = sp.run(['dumpbin', '/nologo', '/exports', str(dll)], env=env, cwd=obj, capture_output=True, text=True, shell=True).stdout
    for sym in ('x16_sieve_create', 'x16_prp_run', 'x24_sieve_configure', 'x25_sieve_create', 'x26_prp_configure'):
        if sym not in exports:
            fail('symbol %s missing from gapminer-cuda.dll' % sym)
    print('gapminer-cuda.dll', sha(dll), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ucrt', type=Path, default=Path(r'C:\msys64\ucrt64'), help='MSYS2 UCRT64 folder with g++ and GMP')
    ap.add_argument('--cuda', type=Path, help='CUDA Toolkit 12.8 folder')
    ap.add_argument('--out', type=Path, default=HERE / 'build-out')
    ap.add_argument('--host-only', action='store_true', help='build only x091-record.exe (no CUDA needed)')
    args = ap.parse_args()

    tc = args.ucrt.resolve()
    gcc = tc / 'bin/g++.exe'
    if not gcc.is_file() or not (tc / 'include/gmpxx.h').is_file():
        fail('%s needs bin/g++.exe and include/gmpxx.h (pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gmp)' % tc)
    out = args.out.resolve()
    global SRC
    if not (SRC / 'hors-chaine/X16Record.cpp').is_file():
        # Release archive: the sources are packed in scripts/sniper-sources.zip.
        packed = HERE.parent / 'scripts/sniper-sources.zip'
        if not packed.is_file():
            fail('sources not found: neither src/ nor scripts/sniper-sources.zip')
        SRC = out / 'src'
        with zipfile.ZipFile(packed) as z:
            for n in z.namelist():
                if n.startswith(('/', '\\')) or '..' in Path(n).parts or ':' in n:
                    fail('unsafe path in sniper-sources.zip: ' + n)
            z.extractall(SRC)
    bin_dir = out / 'x091/bin'
    obj = out / 'obj'
    bin_dir.mkdir(parents=True, exist_ok=True)
    obj.mkdir(parents=True, exist_ok=True)

    env = dict(os.environ)
    env['PATH'] = str(tc / 'bin') + os.pathsep + env['PATH']
    env['LIBRARY_PATH'] = str(tc / 'lib')
    for key in ('CPLUS_INCLUDE_PATH', 'C_INCLUDE_PATH'):
        env.pop(key, None)
    exe = bin_dir / 'x091-record.exe'
    print('g++ X16Record.cpp', flush=True)
    sp.run([str(gcc), '-pipe', '-s', '-O3', '-march=x86-64', '-mtune=generic', '-std=gnu++17', '-pthread',
            '-static-libgcc', '-static-libstdc++', '-Wl,--no-insert-timestamp',
            '-idirafter', str(tc / 'include'), '-L', str(tc / 'lib'),
            str(SRC / 'hors-chaine/X16Record.cpp'), '-o', str(exe), '-lgmp'], env=env, check=True)
    print('x091-record.exe', sha(exe), flush=True)
    for dll in ('libgmp-10.dll', 'libwinpthread-1.dll'):
        shutil.copyfile(tc / 'bin' / dll, bin_dir / dll)

    if not args.host_only:
        build_cuda(args, obj, bin_dir, tc / 'include/gmp.h')
    with open(out / 'x091.sha256', 'w', encoding='ascii', newline='\n') as f:
        for p in sorted(bin_dir.iterdir()):
            f.write('%s  %s\n' % (sha(p), p.name))
    print('PASS', out, flush=True)


if __name__ == '__main__':
    main()
