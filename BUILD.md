# Building the engine

The release archive already contains a built engine. To rebuild it from this repository:

1. Install Visual Studio 2022 (or the Build Tools) with "Desktop development with C++".
2. Install the NVIDIA CUDA Toolkit 12.8.
3. Install MSYS2 (https://www.msys2.org) and, in its UCRT64 shell:
   `pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gmp`
4. Run: `python build\build.py --ucrt C:\msys64\ucrt64`
   In the release archive the sources are packed in `scripts\sniper-sources.zip`: the script unpacks them
   itself, and the bundled `python\python.exe` can run it.

The result lands in `build\build-out\x091\bin`: `gapminer-cuda.dll`, `x091-record.exe`, `libgmp-10.dll`,
`libwinpthread-1.dll`, with their SHA-256 in `build\build-out\x091.sha256`. Copy these four files over
`engine\x091\bin` of an unzipped release to use them.
`--host-only` builds only `x091-record.exe` (no CUDA needed).

The script uses exactly the compiler commands and flags of the release build: GPU code for the RTX 30
architecture (sm_86) plus portable PTX that newer drivers compile for RTX 40 and RTX 50 cards.
Binaries built with other compiler versions work the same but are not byte-identical to the release.
