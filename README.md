# Prime Gap List Sniper

**Sniper** hunts for prime gaps that beat the [Prime Gap List](https://primegaps.cloudygo.com) at the size you choose,
from 512 to 16384 bits, on an NVIDIA graphics card. Its only purpose is to find gaps above the list: it is not a
miner, talks to no wallet or network (except one download of the public list), and the numbers carry no block hash.

Each gap it reports is verified before it is written, and every line comes in two forms: the full decimal start
prime, and the CRT form `A*P#+offset-distance` used by the Gapcoin miners.

## Download

Take the ready-to-run archive from the [Releases](../../releases) page (Windows 10/11, 64-bit).
Python, the Microsoft C++ runtime and the GPU engine are inside: nothing to install.

1. Unzip anywhere (a short path such as `C:\sniper` is best).
2. Double-click `Start.bat` and type the size of the numbers in bits (Enter alone = 1920), or run `Start.bat 4608`.
3. `Stop.bat` lets the engine finish the windows already started, then stops it (at most 20 seconds).

There is a single search mode: each size always runs with the settings that measured best on our card.
Each PC starts at its own random position, so two PCs never repeat the same search.

## Requirements

- NVIDIA RTX 30, RTX 40 or RTX 50 series card, up-to-date driver, about 3 GB of free video memory.
  Tested on an RTX 3090; RTX 20 and older, AMD and Intel cards will not work.

## Output (folder `hunt-output`)

- `records-to-submit.txt` — gaps above the list, highest merit first: `gap_length merit start_prime`.
- `records-crt-form.txt` — the same gaps as `gap_length merit A*P#+offset-distance`, each checked to give back
  exactly the decimal start prime.
- `gaps.txt` — every gap at merit 22 or more. `status.txt` — last status line. `errors.txt` — engine errors.

## Figures measured on our RTX 3090 (core clock locked at 1500 MHz)

Version 10, from a fresh folder:

- 1024 bits: 910 000 tests/s, 163 gaps of merit 22+ in 3 minutes.
- 1920 bits: 141 000 tests/s, 70 gaps of merit 22+ in 4 minutes.
- 4608 bits: 13 900 tests/s, 10 gaps of merit 22+ in 7 minutes, first after 90 seconds.

Best merits found so far: **34.33 at 1920 bits** (gap 45662) and **31.17 at 4608 bits** (gap 99534).
The world record is 42.73: that is the target.

## How it works

- The search centre is `A * P# / d`, in a CRT class chosen so that small primes already remove most candidates.
  At 1920 and 4608 bits the search is pinned to a CRT zone chosen for high merits, and only the best windows
  (1 in 48, 1 in 300) are tested in full.
- The card sieves each window, then runs Fermat tests with CGBN; only the most promising windows are completed.
- Both end primes are confirmed with GMP (Baillie-PSW plus Miller-Rabin rounds) and the whole interior is
  rebuilt and re-tested on the CPU before a gap is written. Please re-check any gap independently before
  submitting it.

## Repository layout

- `sniper.py`, `Start.bat`, `Stop.bat` — launcher: one question (the size), settings per size, live status.
- `scripts/` — the hunt driver, the CRT profile generator and the pinned CRT zones for high merits.
- `src/cuda/` — GPU sieve and primality kernels. `src/hors-chaine/` — host side (off-chain hunt, verification).
- `src/cgbn/` — NVIDIA CGBN big-number library (its own licence inside).
- `build/build.py` — builds the engine from these sources (see `BUILD.md`).
- `licenses/` — full texts of the licences of the project and of the bundled libraries.

## Licence

GPL-3.0 (see `LICENSE`), as the GapMiner code the engine derives from. The libraries bundled in the release
(CGBN, GMP, winpthreads, Python, Microsoft C++ runtime) keep their own licences: see `THIRD-PARTY-NOTICES.md`.

## Credits and inspiration

- **BEACON** by M. Vojvoda — https://github.com/djuk8/beacon. Reading BEACON and its paper shaped how the Sniper
  chooses which search windows deserve a full test. Ideas only: no BEACON code is included.
- **Gap_miner_v2** by benxy031 — https://github.com/benxy031/Gap_miner_v2. Its code and results were studied and
  ideas discussed with its author, then re-implemented here. Ideas only: no code copied.
- **GapMiner** by the Gapcoin developers, the base of the engine.
- The **Prime Gap List** (https://primegaps.cloudygo.com) and the prime gap community.
- Built for the [Prime Gap Network](https://github.com/wizz13150/prime-gap-network) project.
