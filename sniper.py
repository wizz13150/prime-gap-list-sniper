# SNIPER - continuous prime-gap hunt, no Gapcoin prefix, at ANY number size from 512 to 16384 bits.
# The numbers are plain integers of exactly N bits (start = head * 2^shift + CRT offset + row * primorial);
# the search settings for the chosen size are generated on this PC in a few seconds. Same GPU module as hunt.py.
# Every gap is compared with the Prime Gap List (primegaps.cloudygo.com).
# Usage: python sniper.py [bits] [report] [device] [mode]     without [bits] the size is asked at the keyboard
# One mode: always the settings measured best for the highest merits (a window with no prime is followed past its edges).
import ctypes, os, secrets, subprocess as sp, sys, threading, time, urllib.request
from pathlib import Path
HERE = Path(__file__).resolve().parent
if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(6000)   # 4933 digits at 16384 bits
BASE = HERE / 'hunt-output'; BASE.mkdir(exist_ok=True)
KIT = HERE / 'scripts'; RUN = HERE / 'engine'
DRY = '--dry' in sys.argv
arg = [a for a in sys.argv[1:] if not a.startswith('--')]
LOW, HIGH, USUAL = 512, 16384, 1920
def size(txt):
    return int(txt) if txt.isdigit() and LOW <= int(txt) <= HIGH else None
BITS = size(arg[0]) if arg else None
if arg and BITS is None: print('"%s" is not a size this engine accepts.' % arg[0])
while BITS is None:
    print()
    print(' Number size in bits: any whole number from %d to %d.' % (LOW, HIGH))
    print(' Small numbers: more tests per second and higher merits. Large numbers: longer gaps, where the Prime Gap List is easier to beat.')
    print(' Avoid 2048 exactly (the list is very strong there). Above 4608 bits the search can be slow.')
    try: txt = input(' Type the size then Enter [%d]: ' % USUAL).strip() or str(USUAL)
    except EOFError: txt = str(USUAL)
    BITS = size(txt)
    if BITS is None: print(' Please type a whole number from %d to %d.' % (LOW, HIGH))
MODE = arg[3] if len(arg) > 3 and arg[3] in ('record', 'libre') else 'record'
PROFILE = '%s-%d' % (MODE, BITS)
REPORT = arg[1] if len(arg) > 1 else '22'
DEVICE = arg[2] if len(arg) > 2 else '0'
if not DRY and os.name == 'nt':
    try:
        ctypes.windll.kernel32.SetConsoleTitleW('Sniper - %d-bit numbers' % BITS)
        os.system('mode con: cols=120 lines=16 >nul')
    except Exception: pass
def load_list():
    f = BASE / 'merits.txt'
    try:
        if not f.exists() or time.time() - f.stat().st_mtime > 6 * 3600:
            req = urllib.request.Request('https://primegaps.cloudygo.com/merits.txt', headers={'User-Agent': 'gap-list-reader'})
            data = urllib.request.urlopen(req, timeout=40).read()
            if len(data) > 100000: f.write_bytes(data)
    except Exception as e:
        print('Prime Gap List not downloaded:', e)
    best = {}
    if f.exists():
        for line in f.read_text(errors='replace').splitlines():
            t = line.replace(',', ' ').split()
            try: g = int(t[0]); m = float(t[1])
            except Exception: continue
            if m > best.get(g, 0): best[g] = m
    return best
LIST = {} if DRY else load_list()
if LIST: print('Prime Gap List: %d gap sizes loaded, highest merit %.4f' % (len(LIST), max(LIST.values())))
elif not DRY: print('Prime Gap List not available: every gap will be written to gaps.txt only.')
st = dict(beat=0, best=0.0, n22=0, n30=0)
def restore():
    # Counters continue from the files already written for this number size.
    for name in ('gaps.txt', 'records-to-submit.txt'):
        f = BASE / name
        if not f.exists(): continue
        for line in f.read_text().splitlines():
            t = line.split()
            try: m = float(t[1]); p = int(t[2])
            except Exception: continue
            if not BITS - 1 <= p.bit_length() <= BITS: continue
            if name != 'gaps.txt': st['beat'] += 1; continue
            st['best'] = max(st['best'], m); st['n22'] += m >= 22; st['n30'] += m >= 30
if not DRY: restore()
done = dict(raw=0, tests=0, retired=0); cur = dict(raw=0, tests=0, retired=0); t0 = time.time(); camp = None; pos = 0
GPU = []
GPU_LAST = 0.0
def gpu_watch():
    global GPU_LAST
    while True:
        try:
            r = sp.run(['nvidia-smi', '--query-gpu=utilization.gpu', '--format=csv,noheader,nounits', '-i', DEVICE],
                       stdout=sp.PIPE, stderr=sp.DEVNULL, text=True, timeout=10, creationflags=0x08000000)
            GPU.append(float(r.stdout.split()[0])); del GPU[:-20]; GPU_LAST = time.monotonic()
        except Exception: pass
        time.sleep(3)
def status():
    el = max(1e-9, time.time() - t0)
    raw = done['raw'] + cur['raw']; tests = done['tests'] + cur['tests']; retired = done['retired'] + cur['retired']
    util = ('%3.0f %%' % (sum(GPU) / len(GPU))) if GPU and time.monotonic()-GPU_LAST < 12 else 'n/a'
    line = '%s  above list: %d  best %.2f | %.0f raw/s %.1f done/s %.0f tests/s GPU %s | M22+ %d M30+ %d' % (
        time.strftime('%H:%M:%S'), st['beat'], st['best'], raw / el, retired / el, tests / el, util, st['n22'], st['n30'])
    sys.stdout.write('\r' + line[:118].ljust(118)); sys.stdout.flush()
    (BASE / 'status.txt').write_text(line + '\n')
def _primes(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\0\0'
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]
_PR = _primes(20000)
def crt_form(p, g):
    # CRT form used by the Gapcoin miners: A * P# + CRT offset - distance to the gap start.
    best = None; P = 1
    for q in _PR:
        P *= q
        if P.bit_length() > p.bit_length() + 2: break
        for d in (30030, 2310, 210, 30, 6, 2, 1):
            if P % d: continue
            M = P // d
            if M <= 1000 * g: continue
            c = -(-p // M) * M
            if c < p + g: best = (q, d, c // M, c - p, M)
    if not best: return None
    q, d, A, off, M = best
    a, r = divmod(A, d)
    if a * M * d + r * M - off != p: return None
    return '%d*%d#+%d-%d' % (a, q, r * M, off) if r else '%d*%d#-%d' % (a, q, off)
def add_record(txt):
    # records-to-submit.txt is kept sorted, highest merit first.
    f = BASE / 'records-to-submit.txt'
    try:
        rows = set(l.strip() for l in (f.read_text().splitlines() if f.exists() else []) if l.strip()); rows.add(txt)
        rows = sorted(rows, key=lambda l: -float(l.split()[1]))
        tmp = BASE / 'records-to-submit.tmp'; tmp.write_text('\n'.join(rows) + '\n'); os.replace(tmp, f)
    except Exception:
        with f.open('a') as o: o.write(txt + '\n')
    try:
        short = []
        for l in f.read_text().splitlines():
            if not l.strip(): continue
            g, m, p = l.split()[:3]; s = crt_form(int(p), int(g))
            short.append('%s %s %s' % (g, m, s if s else p))
        tmp = BASE / 'records-crt-form.tmp'; tmp.write_text('\n'.join(short) + '\n'); os.replace(tmp, BASE / 'records-crt-form.txt')
    except Exception:
        pass
def gaps():
    global pos
    if camp is None: return
    f = camp / 'gaps.tsv'
    if not f.exists(): return
    with f.open('r') as src:
        src.seek(pos)
        while True:
            line = src.readline()
            if not line or not line.endswith('\n'): break
            pos = src.tell(); t = line.split()
            if len(t) not in (3, 4): continue
            g = int(t[0]); m = float(t[1]); txt = '%d %.4f %s' % (g, m, t[2])
            st['best'] = max(st['best'], m); st['n22'] += m >= 22; st['n30'] += m >= 30
            with (BASE / 'gaps.txt').open('a') as o: o.write(txt + '\n')
            ref = LIST.get(g)
            if LIST and (ref is None or m > ref):
                st['beat'] += 1
                add_record(txt)
                note = 'ABOVE THE LIST (%s)' % ('size not in the list' if ref is None else 'list %.2f' % ref)
                sys.stdout.write('\r' + ('%s  gap %d  merit %.2f  %s' % (time.strftime('%H:%M:%S'), g, m, note))[:118].ljust(118) + '\n'); sys.stdout.flush()
def kill_tree(p):
    # Stops the launcher and the engine it started (the engine is a grandchild process).
    if os.name == 'nt': sp.run(['taskkill', '/F', '/T', '/PID', str(p.pid)], stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    else: p.terminate()
def watch(p, out):
    # STOP first lets the engine finish the windows already half tested (a few seconds); after 20 s it is stopped hard.
    while p.poll() is None:
        if (BASE / 'STOP').exists():
            out.mkdir(parents=True, exist_ok=True)
            (out / 'STOP').touch(exist_ok=True)
            print('\nFinishing the windows already started (at most 20 seconds)...', flush=True)
            end = time.time() + 20
            while p.poll() is None and time.time() < end: time.sleep(.25)
            if p.poll() is None: kill_tree(p)
            return
        time.sleep(.25)
def tuned(bits):
    # Measured on an RTX 3090 with each engine build; one setting per size, no user choice.
    # 1920 and 4608 bits: pinned merit zone and strong selection (v10, about twice the gaps of v9 at 1920).
    aim = str(max(30.0, float(REPORT)))
    if bits <= 1536:
        return ['--pipeline', '--dense', '3', '--select', '12' if bits <= 1024 else '16', '--prp-tpi', '4',
                '--prp-grid', '32768', '--batch', '32768', '--active', '98304', '--flights', '2', '--drain', 'mature']
    if bits == 1920 and MODE == 'record':
        return ['--pipeline', '--dense', '2', '--select', '48', '--zone', '--target', aim, '--prp-tpi', '8',
                '--prp-grid', '32768', '--batch', '32768', '--active', '32768', '--burst', '8', '--fill', '16', '--drain', 'mature']
    if bits <= 2048:
        return ['--pipeline', '--dense', '2', '--prp-tpi', '8', '--prp-grid', '32768', '--batch', '32768',
                '--active', '32768', '--burst', '8', '--fill', '16', '--drain', 'mature']
    if bits == 4608 and MODE == 'record':
        checks = str(max(1, min(6, (os.cpu_count() or 4) - 2)))
        return ['--pipeline', '--dense', '3', '--select', '300', '--zone', '--target', aim, '--prp-grid', '8192',
                '--batch', '8192', '--active', '16384', '--priority', '25', '--lead', '7', '--drain', 'mature',
                '--async-checks', '--check-depth', '100000000', '--check-threads', checks]
    if bits <= 4608:
        return ['--pipeline', '--dense', '2', '--prp-grid', '8192', '--batch', '8192', '--active', '8192',
                '--burst', '64', '--fill', '16', '--drain', 'mature']
    return []

TUNED = tuned(BITS)
NEXT = BASE / ('next-head-%s%s.txt' % (PROFILE, '-zone' if '--zone' in TUNED else ''))
WORKERS = str(max(2, min(6, (os.cpu_count() or 4) - 2)))
# Settings for this size: generated once (a few seconds), then checked together with the engine files.
print('Preparing the search for %d-bit numbers...' % BITS)
pre = sp.run([sys.executable, '-B', str(KIT / 'chasse-tour18.py'), '--run', str(RUN), '--profile', PROFILE, '--report', REPORT, '--prepare'] + TUNED,
             cwd=str(HERE), stdout=sp.PIPE, stderr=sp.STDOUT, text=True, errors='replace')
info = {}
for line in pre.stdout.splitlines():
    if line.startswith('PROFILE '):
        t = line.split(); info = dict(zip(t[2::2], t[3::2]))
if pre.returncode or 'head_bits' not in info:
    print(pre.stdout[-1500:]); print('The search for %d bits could not be prepared (exit code %s).' % (BITS, pre.returncode))
    with (BASE / 'errors.txt').open('a') as o: o.write('%s prepare %s exit code %s\n%s\n' % (time.strftime('%H:%M:%S'), PROFILE, pre.returncode, pre.stdout[-1500:]))
    sys.exit(1)
HEAD = int(info['head_bits'])
print('%d-bit numbers, search window %s, %s batches per start word, aiming at merit %s.' % (BITS, info.get('width', '?'), info.get('plans', '?'), info.get('target', '?')))
if DRY: print('dry run ok', info); sys.exit(0)
print('Engine starting (first status line after about 20 seconds)...')
threading.Thread(target=gpu_watch, daemon=True).start()
while not (BASE / 'STOP').exists():
    # Each PC starts at its own random head word, then continues with the next ones.
    head = secrets.randbelow(1 << (HEAD - 1)) + (1 << (HEAD - 1))
    try:
        saved = int(NEXT.read_text().strip())
        if (1 << (HEAD - 1)) <= saved < (1 << HEAD): head = saved
    except Exception: pass
    out = BASE / ('%s%d-%s' % (MODE, BITS, time.strftime('%m%d-%H%M%S')))
    cmd = [sys.executable, '-B', str(KIT / 'chasse-tour18.py'), '--run', str(RUN), '--profile', PROFILE, '--campaigns', '0',
           '--report', REPORT, '--workers', WORKERS, '--first', str(head), '--out', str(out)] + TUNED
    proc = sp.Popen(cmd, cwd=str(HERE), stdout=sp.PIPE, stderr=sp.STDOUT, text=True, errors='replace', env=dict(os.environ, CUDA_VISIBLE_DEVICES=DEVICE))
    threading.Thread(target=watch, args=(proc,out), daemon=True).start()
    camp = None; pos = 0
    for line in proc.stdout:
        if line.startswith('BEGIN '):
            gaps(); parts = line.strip().rsplit(' H ', 1); camp = Path(parts[0][6:].strip()); pos = 0
            try: NEXT.write_text(parts[1].split()[2])
            except Exception: pass
        elif line.startswith(('[x18-progress]', '[x18-total]')):
            kv = dict(t.split('=', 1) for t in line.split()[1:] if '=' in t)
            try: cur = dict(raw=int(kv['raw']), tests=int(kv['tests']), retired=int(kv['retired']))
            except Exception: pass
            if line.startswith('[x18-total]'):
                for k in done: done[k] += cur[k]
                cur = dict(raw=0, tests=0, retired=0)
            gaps(); status()
        elif 'Traceback' in line or 'Error' in line or 'x16-failed' in line or 'x18-failed' in line:
            sys.stdout.write('\n' + line)
            with (BASE / 'errors.txt').open('a') as o: o.write(time.strftime('%H:%M:%S ') + line)
    code = proc.wait(); gaps()
    for k in done: done[k] += cur[k]
    cur = dict(raw=0, tests=0, retired=0)
    if (BASE / 'STOP').exists():
        if code: raise SystemExit('Stop failed, launcher exit code %s. Check the last counters.' % code)
        break
    if code:
        with (BASE / 'errors.txt').open('a') as o: o.write('%s exit code %s %s\n' % (time.strftime('%H:%M:%S'), code, out))
        print('\nengine stopped with exit code %s, see hunt-output\\errors.txt. Retrying in 10 s.' % code); time.sleep(10)
    else:
        try: NEXT.unlink()
        except Exception: pass
print('\nstop requested' if (BASE / 'STOP').exists() else '\nfinished')
