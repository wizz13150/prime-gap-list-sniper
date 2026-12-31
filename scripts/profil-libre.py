"""Profil arithmetique libre Sniper T23. Python 3.10, CPU, aucun module externe."""
import argparse
from bisect import bisect_left
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile, sys
if hasattr(sys, 'set_int_max_str_digits') and 0 < sys.get_int_max_str_digits() < 5500:
    sys.set_int_max_str_digits(5500)  # 4933 digits at 16384 bits, CRT and verified endpoints.


ROOT = Path(__file__).resolve().parent / 'profils-sniper'
ROWS = 262144
MIN_PLANS = 28


def check(ok, why):
    if not ok:
        raise ValueError(why)


def primes():
    mask = bytearray(b'\1') * 18001
    for p in range(2, len(mask)):
        if mask[p]:
            yield p
            mask[p*p::p] = bytes(len(range(p*p, len(mask), p)))


PRIMES = tuple(primes())


def resize(cfg):
    # Bound the sieve bitmap for the widest profiles without shortening the domain.
    rows = ROWS
    while rows > 32768 and rows * cfg['width'] > 46000000000:
        rows //= 2
    cfg['plans'] *= cfg['rows'] // rows
    cfg['rows'] = rows


def layout(bits):
    check(type(bits) is int and 512 <= bits <= 16384, '512 <= bits <= 16384')
    # One period for rounding up to the lattice, one for offset and edges.
    reserve = ROWS * MIN_PLANS + 2
    ceiling = (1 << (bits - 16)) // reserve
    period = 1
    for k, p in enumerate(PRIMES):
        if period * p > ceiling:
            break
        period *= p
    else:
        raise ValueError('prime table exhausted')
    shift = (period * reserve - 1).bit_length()
    head = bits - shift
    plans = ((1 << shift) // period - 2) // ROWS
    storage = max(1024, ((bits + 255) // 256) * 256)
    grid = 8192 if storage < 2816 else 4096 if storage < 3584 else 2048 if storage <= 6144 else 1024
    # T20 used 70k at 2560, 77k at 2816, 84k at 3072 and 43 ln p at 3328.
    width = 4 * ((875 * bits + 127) // 128)
    if bits >= 3328:
        width = 4 * math.ceil(43 * (bits * math.log(2) + math.log(.75)) / 4)
    check(16 <= head <= 30 and MIN_PLANS <= plans < 2*MIN_PLANS, 'head or plans')
    check(width < period and (plans*ROWS + 2)*period <= 1 << shift, 'domain')
    cfg = dict(version=23, profile=f'libre-{bits}', bits=bits, storage_bits=storage,
               k=k, shift=shift, head_bits=head, first=1 << (head - 1), heads=1 << (head - 1),
               width=width, plans=plans, rows=ROWS, batch=grid, grid=grid,
               kernel_bits=storage if storage<=4608 else (storage+1023)//1024*1024,
               tpi=32 if storage>4608 else 16 if storage % 512 == 0 else 8, target=35., report=30.,
               select=50, wave=1, active=8192, workers=6, rescue=4, depth=1000000000,
               ring_cut=(7244*bits + 1015)//2030)
    resize(cfg)
    return cfg, period


def choose(cfg):
    """T20 nearest-prime model on the two flanks. Ranking only, no primality tests."""
    ps = PRIMES[:cfg['k']]
    logp = cfg['bits'] * math.log(2) + math.log(.75)
    gap = 2 * (int(logp * cfg['target'] / 2) + 1)
    gate = cfg['ring_cut'] + 1
    span = gap - gate + 2
    hit = 1. / (logp * math.prod(1. - 1./p for p in ps))
    q = [1.]
    for _ in range(2*span + 4):
        q.append(q[-1] * (1.-hit))

    def score(a, b):
        i = bisect_left(a, gate)
        r = bisect_left(b, gate)
        j = len(b)
        pr = 0.
        while i < len(a) and a[i] < gap - gate:
            while j > r and a[i] + b[j-1] >= gap:
                j -= 1
            pr += hit * q[i+j]
            i += 1
        return pr + q[i+r]

    # Exhaust 210 and 2310. Also try all coprime lifts of the best 16 phases to 30030.
    best = (-1., 0, 0)
    for d in (210, 2310, 30030):
        good = bytearray(b'\1') * (2*span+1)
        for p in ps:
            if d % p:
                j = (span+1) % p
                good[j::p] = bytes(len(range(j, len(good), p)))
        left = [(i, (-i-1) % d) for i in range(1, span+1, 2) if good[span-i]]
        right = [(i, (i-1) % d) for i in range(1, span+1, 2) if good[span+i]]
        cop = bytes(int(math.gcd(j, d) == 1) for j in range(d))*2
        phases = range(1, d, 2) if d < 30030 else (v + j*2310 for v in top for j in range(13))
        scores = []
        for v in phases:
            if cop[v]:
                a = [i for i, j in left if cop[j+v]]
                b = [i for i, j in right if cop[j+v]]
                value = score(a, b)
                scores.append((value, v))
                if value > best[0]:
                    best = (value, d, v)
        if d == 2310:
            top = [v for _, v in sorted(scores, reverse=True)[:16]]
    return best[1:]


# T24 optional fixed phases, validated against the same live geometry.
ROUES={
    1664: (192, 2686530, 1499833),
    2176: (241, 3398010, 1855573),
    2304: (253, 3398010, 1855573),
    2432: (265, 3398010, 1855573),
    2560: (277, 4003230, 2703343),
    2688: (289, 4003230, 2703343),
    2816: (301, 4003230, 2703343),
    2944: (312, 4779390, 3511843),
    3072: (324, 4779390, 1267547),
    3328: (347, 5407710, 3961157),
    3456: (358, 4881030, 2741441),
    4352: (437, 6447210, 328219),
    4480: (448, 6447210, 328219),
    4608: (459, 83813730, 81402289),
    8192: (755, 170840670, 160077971),
    10240: (916, 30030, 1231),
    12288: (1075, 201471270, 179337929),
    13312: (1153, 510510, 359321),
    14336: (1230, 510510, 273673),
    15360: (1307, 510510, 84431),
    16000: (1354, 510510, 359657),
    16384: (1383, 510510, 146327),
}
def materialize(cfg, period, divisor, phase):
    opt = cfg['profile'].startswith('roue-')
    check(type(divisor) is int and ((cfg['k'], divisor, phase) == ROUES.get(cfg['bits'])
          if opt else divisor in (210, 2310, 30030)) and period % divisor == 0,
          'wheel divisor')
    check(type(phase) is int and 0 < phase < divisor and math.gcd(phase, divisor) == 1,
          'wheel phase')
    part = period // divisor
    coefficient = (phase * pow(part, -1, divisor)) % divisor
    width = cfg['width']
    offset = (coefficient*part - width//2 - 1) % period
    anchor = offset + width//2 + 1
    check(offset % 2 == 0 and math.gcd(anchor, period) == part and anchor % divisor == phase,
          'CRT anchor')
    for high in (cfg['first'], cfg['first'] + cfg['heads'] - 1):
        bottom = high << cfg['shift']
        origin = ((bottom + period - 1)//period)*period + offset
        end = origin + (cfg['rows']*cfg['plans'] - 1)*period + width - 1
        check(bottom <= origin <= end < bottom + (1 << cfg['shift'])
              and origin.bit_length() == end.bit_length() == cfg['bits'], 'campaign bounds')
    live = bytearray(b'\1') * width
    for p in PRIMES[:cfg['k']]:
        j = (-offset) % p
        live[j::p] = bytes(len(range(j, width, p)))
    ranks = sum(live)
    check(0 < ranks <= width//2, 'empty CRT')
    crt = (f"|== ChineseSet ==|\nn_primes:     {cfg['k']}\nsize:         {width}\n"
           f"n_candidates: {ranks}\noffset:       {offset}\n").encode('ascii')
    meta = dict(cfg, divisor=divisor, phase=phase, coefficient=coefficient, ranks=ranks,
                crt='crt.txt', crt_sha256=hashlib.sha256(crt).hexdigest().upper())
    return meta, crt


def encode(meta):
    return (json.dumps(meta, sort_keys=True, indent=2) + '\n').encode('ascii')


def campaign(bits, mode='libre'):
    cfg, period = layout(bits)
    if mode == 'libre':
        return cfg, period
    check(mode in ('record', 'riche', 'haut', 'roue'), 'unknown mode')
    if mode == 'haut':
        cfg.update(target=39., width=4*math.ceil(50*(bits*math.log(2)+math.log(.75))/4))
    if mode == 'riche':
        period *= PRIMES[cfg['k']]
        cfg['k'] += 1
    if mode == 'roue':
        check(bits in ROUES and cfg['k'] == ROUES[bits][0], 'roue available at '+str(sorted(ROUES)))
    # Longer words amortize the CPU table and device plan. Never group across N.
    initial = (period * (ROWS * MIN_PLANS + 2) - 1).bit_length()
    group = min(4, bits - initial - 2)
    check(group >= 0, 'not enough room for the high word')
    shift = initial + group
    head = bits - shift
    first = 1 << (head - 1)
    plans = (((1 << initial) // period - 2) // ROWS) << group
    check(2 <= head <= 30 and plans * ROWS * period + 2 * period <= 1 << shift,
          'extended campaign domain')
    cfg.update(version=23, profile=f'{mode}-{bits}', shift=shift, head_bits=head,
               first=first, heads=first, plans=plans, rows=ROWS, group_bits=group,
               select=32, active=16384, growth=1.0, prefilter=8)
    resize(cfg)
    if mode == 'haut':
        cfg['select'] = (32 if bits <= 2560 else 50 if bits < 3072 else 100 if bits < 4096
                         else 150 if bits <= 4608 else 200)
        cfg['active'] = 2*cfg['grid']
    return cfg, period


def obtain(bits, mode='libre'):
    cfg, period = campaign(bits, mode)
    dest = ROOT / cfg['profile']
    if not dest.exists():
        pair = ROUES[bits][1:] if mode == 'roue' else choose(dict(cfg, target=35.))
        meta, crt = materialize(cfg, period, *pair)
        ROOT.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=ROOT, prefix='.profil-') as name:
            folder = Path(name) / 'complete'
            folder.mkdir()
            (folder/'crt.txt').write_bytes(crt)
            (folder/'profil.json').write_bytes(encode(meta))
            try:
                os.rename(folder, dest)
            except OSError:
                if not dest.is_dir():
                    raise
    # Never run a partially written or modified pair. Rebuild the CRT from its phase.
    path, info = dest/'crt.txt', dest/'profil.json'
    check(0 < info.stat().st_size < 8192 and 0 < path.stat().st_size < 16384, 'file size')
    raw = info.read_bytes()
    obj = json.loads(raw)
    check(isinstance(obj, dict), 'profile format')
    valid, crt = materialize(cfg, period, obj.get('divisor'), obj.get('phase'))
    check(raw == encode(valid) and path.read_bytes() == crt, 'invalid profile or CRT in '+str(dest))
    return valid, path


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bits', type=int, required=True, help='512..16384')
    parser.add_argument('--mode', choices=('libre', 'record', 'riche', 'haut', 'roue'), default='libre')
    args = parser.parse_args()
    try:
        meta, path = obtain(args.bits, args.mode)
    except (OSError, ValueError) as err:
        parser.error(str(err))
    print(json.dumps(meta, sort_keys=True))
    print(path)
