# Third-party notices and credits

## Licence of this project

Prime Gap List Sniper is free software under the **GNU General Public License version 3** (`LICENSE`).
Its engine derives from GapMiner, Copyright (C) 2014 The Gapcoin developers, GPL-3.0
(original header kept in `licenses/GapMiner-header.txt`).
The complete source of the engine and the script that builds it are in this repository (see `BUILD.md`).

## Inspiration (ideas only, no code copied)

- **BEACON** by M. Vojvoda (Djuk8) — https://github.com/djuk8/beacon
  (code Apache-2.0, paper and data CC BY 4.0). Reading BEACON and its paper (survivor law, pricing of
  search windows) shaped how the Sniper chooses which windows deserve a full test. No BEACON code is
  included: a line-by-line comparison of the two code bases finds no shared code beyond one generic line.
- **Gap_miner_v2** by benxy031 — https://github.com/benxy031/Gap_miner_v2 (GPL-3.0).
  Its code and results were studied, ideas were discussed with its author and re-implemented here;
  no code was copied.
- The **Prime Gap List** (https://primegaps.cloudygo.com) and the prime gap community, whose public list
  the Sniper downloads to tell which gaps are records.

## Components included in the source or in the release archive

- **CGBN** (CUDA big-number library), Copyright (c) 2015 NVIDIA Corporation, MIT-style licence:
  `src/cgbn/LICENSE`, also `licenses/CGBN-LICENSE.txt`. Included in source form.
- **GNU MP (GMP) 6.3.0**, `libgmp-10.dll` in the release archive, unmodified build from the MSYS2 UCRT64
  distribution. GMP is free software under the GNU LGPL version 3 (`licenses/LGPL-3.0.txt`, which builds on
  `licenses/GPL-3.0.txt`). Its source is available at https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz and
  from the MSYS2 package sources (https://github.com/msys2/MINGW-packages, package `mingw-w64-gmp`).
  The engine links to it dynamically: the DLL can be replaced by any compatible GMP build.
- **winpthreads** (mingw-w64), `libwinpthread-1.dll` in the release archive, MIT-style licence:
  `licenses/winpthreads-COPYING.txt`.
- **Python 3.10 embeddable package** (`python/` folder of the release archive), Python Software Foundation
  licence, with the licences of the libraries it bundles (OpenSSL, libffi): `python/LICENSE.txt`.
- **Microsoft Visual C++ runtime** (`msvcp140.dll`, `vcruntime140.dll`, `vcruntime140_1.dll`),
  redistributed as allowed by the Microsoft Visual Studio redistribution terms.
- The CUDA runtime is linked statically into `gapminer-cuda.dll` (NVIDIA CUDA Toolkit 12.8), as allowed by
  the CUDA Toolkit end-user licence agreement.
