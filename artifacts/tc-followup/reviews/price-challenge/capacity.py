"""Rebuild the public bank and sum a pair of bounding affine forms per group."""

from bisect import bisect_left
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
import sys


PRICE = Path(__file__).resolve().parent.parent / "price"
sys.path.insert(0, str(PRICE.parents[1] / "normal-bits"))
import construction


G = 76
UNIT = 1 << 22
BF = tuple(m << (e + 15) for e in range(-14, 4) for m in range(128, 256))


def half_units(code):
    """Nonnegative finite binary16 in units of 2^-24."""
    exponent, fraction = divmod(code, 1024)
    return fraction if exponent == 0 else (1024 + fraction) << (exponent - 1)


HALVES = tuple(half_units(code) for code in range(0x3c01))


@cache
def scale_quarters(peak, divisor):
    if peak == 0:
        return 4 * UNIT
    target = 4 * peak
    above = bisect_left(HALVES, (target + divisor - 1) // divisor)
    assert 0 < above < len(HALVES)
    code = min((above - 1, above), key=lambda j: (abs(HALVES[j] * divisor - target), j % 2))
    return HALVES[code]


def code_at(x, scale, cap):
    step, residue = divmod(abs(x), scale)
    rounded = step + int(2 * residue > scale or (2 * residue == scale and step % 2 == 1))
    return min(cap, rounded) * (-1 if x < 0 else 1)


def encode(values, divisor):
    quarter_scale = scale_quarters(max(map(abs, values.values()), default=0), divisor)
    s, rem = divmod(quarter_scale, 4)
    assert rem == 0
    cap = 127 if divisor == 127 else 7
    return s, {j: q for j, x in values.items() if (q := code_at(x, s, cap))}


@cache
def cells(s):
    peaks = [x for x in BF if scale_quarters(x, 127) == 4 * s]
    assert len(peaks) == 1
    values = defaultdict(list)
    values[0].append(0)
    for x in BF:
        if x > peaks[0]:
            break
        for sign in (-1, 1):
            v = sign * x
            values[code_at(v, s, 127)].append(v)
    return {q: (min(entries), max(entries)) for q, entries in values.items()}


@cache
def bank(task):
    return [encode(x, 127) for x in construction.activation_columns([0], task, [0] * 4)]


@cache
def rows(tile):
    return [(m, w, encode(w, 7), encode(w, 8)) for m, w in construction.weight_rows(tile)]


def dot(left, right):
    return sum(v * right.get(j, 0) for j, v in left.items())


def limits(weights, codes, endpoints):
    lo = hi = 0
    for address, w in weights.items():
        a, b = endpoints[codes.get(address, 0)]
        left, right = w * a, w * b
        lo += min(left, right)
        hi += max(left, right)
    return lo, hi


def public_geometry(task):
    fields = Counter()
    z0 = z1 = h0 = h1 = known = square8 = 0
    for s, codes in bank(task):
        endpoints = cells(s)
        common = defaultdict(int)
        private = defaultdict(int)
        for row, (m, w, (s7, w7), (s8, w8)) in enumerate(rows(0)):
            a, b = s * s7 * dot(w7, codes), s * s8 * dot(w8, codes)
            assert b % 8 == 0 and all(value % 8 == 0 for value in w.values())
            if row == len(rows(0)) - 1:
                assert a == b == 0
                copies = 1
            else:
                copies = G
            shared = {j: v for j, v in w.items() if j < construction.PRIVATE}
            own = {j: v for j, v in w.items() if j >= construction.PRIVATE}
            assert all(j not in codes for j in own)
            for group, part in ((common, shared), (private, own)):
                for j, v in part.items():
                    group[j] += m * 2 * (a - b) * v
            fields[(*limits(shared, codes, endpoints), *limits(own, codes, endpoints), a, b)] += copies * m
            known += m * (b * b - a * a)
            square8 += copies * m * b * b
        ca, cb = limits(common, codes, endpoints)
        pa, pb = limits(private, codes, endpoints)
        z0 += ca
        z1 += cb
        h0 += pa
        h1 += pb
    assert sum(fields.values()) == 32 * (63 * G + 1)
    assert all(x % 32 == 0 for x in (z0, z1, h0, h1))
    return fields, z0, z1, h0, h1, known, square8


def rectangle_bounds(fields, den, i, j):
    lo = hi = 0
    for (cl, ch, pl, ph, a, b), multiplicity in fields.items():
        # Scale both coordinates by den. The edge stationary points are integers.
        cl, ch, pl, ph = den * cl, den * ch, den * pl, den * ph
        diff = a - b
        fixed = i * den * (b * b - a * a)
        candidates = [(c, p) for c in (cl, ch) for p in (pl, ph)]
        for c in (cl, ch):
            candidates.append((c, max(pl, min(ph, den * a - c - j * diff))))
        for p in (pl, ph):
            candidates.append((max(cl, min(ch, den * a - p - i * diff)), p))
        values = [(c + p - den * a) ** 2 + 2 * diff * (i * c + j * p) + fixed
                  for c, p in candidates]
        lo += multiplicity * min(values)
        hi += multiplicity * max(values)
    return lo, hi


def aggregate_cap(task, geometry):
    fields, z0, z1, h0, h1, known, _ = geometry
    den = 32
    tick = 256 * den ** 2
    n, c = (h1 - h0) // 32 + 1, (z1 - z0) // 32
    full, inner = n ** G, (n - 1) ** G
    face = full - inner
    first_moment = (full * (n - 1) - inner * (n - 2)) // 2
    # Each shell contributes sum min(r) = inner by telescoping its level sets.
    constant = known + z0 + h0
    initial_gain = G * (constant * full + 16 * (n - 1) * full)
    groups = [(full, initial_gain, G * full * h0, G * full * h1)]
    for group in range(24):
        left, right = c * group // 24 + 1, c * (group + 1) // 24
        shifts = right - left + 1
        size = face * shifts
        shift_sum = (right + left) * shifts // 2
        gain = G * (constant * size + 32 * (shift_sum * face + shifts * first_moment))
        top = G * (h0 * size + 32 * shifts * first_moment)
        groups.append((size, gain, top - 32 * G * shifts * inner, top))
    assert sum(group[0] for group in groups) == full + c * face
    planes = []
    for a in range(9, 23):
        for b in range(11, 18):
            i, j = (a, b) if task == 0 else (den - a, den - b)
            planes.append((i, j, *rectangle_bounds(fields, den, i, j)))
    numerator = 0
    for size, gain, low_private, high_private in groups:
        lows, highs = [], []
        for i, j, l, u in planes:
            a, b = (j - i) * low_private, (j - i) * high_private
            lows.append(size * l - den * (i * gain + max(a, b)))
            highs.append(size * u - den * (i * gain + min(a, b)))
        width = min(highs) - max(lows)
        assert width >= 0
        numerator += size * tick + width
    return numerator // tick


def main():
    caps = []
    for task in (0, 1):
        geometry = public_geometry(task)
        _, z0, z1, h0, h1, k, _ = geometry
        low, high = k + z0 + h0, k + z1 + h1
        loss_unit = 1 << 88
        spread = h1 - h0
        if task == 0:
            assert low > 37 * spread and low > 80192465 * loss_unit
        else:
            assert high < -80192465 * loss_unit
        assert spread < 1277318 * loss_unit
        print("Task, tile lower floor, tile upper ceiling, spread ceiling", task + 1,
              low // loss_unit, -(-high // loss_unit), -(-spread // loss_unit))
        caps.append(aggregate_cap(task, geometry))
    total = caps[0] * caps[1]
    assert total <= 1 << 15928
    ppm = -((-total * 10 ** 6) // (1 << 15928))
    assert ppm == 957120
    # Compare the complete integers only after performing the independent calculation.
    sys.path.insert(0, str(PRICE))
    import packet
    for task, cap in enumerate(caps):
        data = packet.geometry(task, G)
        assert data == public_geometry(task)
        choices = [(i, j) for i in range(9, 23) for j in range(11, 18)]
        if task == 1:
            choices = [(32-i, 32-j) for i, j in choices]
        assert cap == packet.conditional_capacity(data, G, 32, choices, 24)
    print("Upper count relative to 2^15928, millionths rounded up", ppm)


if __name__ == "__main__":
    main()
