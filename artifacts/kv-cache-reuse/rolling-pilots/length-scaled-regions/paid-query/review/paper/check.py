"""Independent integer checks for the two native tables in the halfspace paper.
Run from the repository root. The only reader arithmetic reused to reconstruct
outputs is the published downward coefficient, checked first against an enclosure.
"""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct
import sys

import numpy as np

if not __debug__:
    raise RuntimeError("run the checks with assertions enabled")
SCALED = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions")
sys.path.insert(0, str((SCALED / "dyadic").resolve()))
from terminal import _slow_coefficient, fp32_word

PRINTED = {127: (65216, 33583232, 33390592, 1255),
           255: (65344, 33649152, 33456128, 1217)}


def encloser(bits, steps, scale, precision):
    """Enclose exp(-delta / (2^scale sqrt(128))) in units of 2^-precision.

    For m = 2^steps and 0 <= a <= m, (1-a/m)^m <= exp(-a) <= (1+a/m)^(-m).
    Bound sqrt(128) by consecutive grid points and round every square outwards.
    """
    unit = 1 << bits
    r = isqrt(128 * unit * unit)
    low_den = r << (scale + steps)
    high_den = (r + 1) << (scale + steps)
    shift = bits - precision

    def bounds(delta):
        t = int(delta) << bits
        lo = ((low_den - t) << bits) // low_den
        hi = -(-(high_den << bits) // (high_den + t))
        assert 0 <= lo <= hi <= unit
        for _ in range(steps):
            lo = (lo * lo) >> bits
            hi = (hi * hi + unit - 1) >> bits
        return lo >> shift, -(-hi >> shift)

    return bounds


def coefficients():
    checks = 0
    for p in (25, 31, 32, 40, 63, 64, 127, 128):
        bound = encloser(2*p + 100, p + 32, 266, p)
        cutoff = (12*p) << 266
        step = 1 << 263
        cases = {0, 1, step-1, step, step+1, cutoff-1, cutoff, cutoff+1, 2*cutoff, cutoff//2}
        if p == 40:
            cases.update(j * step for j in range(1, 96*p + 1))
        for a in sorted(cases):
            c = _slow_coefficient(-a, p)
            lo, hi = bound(a)
            assert 0 <= c <= lo <= hi <= c + 2, (p, a, c, lo, hi)
            checks += 1
    # At both native positions p=40. Add a final zero for the omitted tail.
    print("coefficients", checks, flush=True)
    return np.asarray([_slow_coefficient(-(j << 263), 40) for j in range(1, 3841)] + [0],
                      dtype=np.int64)


def nearest(a, b):
    """Round by integer division in the appropriate binade, canonicalizing zero."""
    assert b > 0
    if not a:
        return 0
    t = abs(a)
    e = t.bit_length() - b.bit_length()
    if (t << max(0, -e)) < (b << max(0, e)):
        e -= 1
    e = max(-126, e)
    den = b << max(0, e - 23)
    u, r = divmod(t << max(0, 23 - e), den)
    u += int(2*r > den or (2*r == den and u % 2))
    return (int(a < 0 and u > 0) << 31) + ((e + 126) << 23) + u


def rounding():
    def magnitude(word):
        return Fraction.from_float(struct.unpack("<f", struct.pack("<I", word))[0])

    def check(target, expected):
        for sign in (-1, 1):
            signed = expected | (1 << 31) if expected and sign < 0 else expected
            for convert in (nearest, fp32_word):
                assert convert(sign * target.numerator, target.denominator) == signed

    last = 0x7F7F0000
    lows = [0, 1, last-1] + [(e << 23) + j for e in range(1, 255) for j in (-1, 0)]
    for left in lows:
        a, b = magnitude(left), magnitude(left + 1)
        check((3*a+b)/4, left)
        check((a+b)/2, left + (left & 1))
        check((a+3*b)/4, left + 1)
    check(magnitude(last), last)
    print("rounding", 6*len(lows)+2, flush=True)


def integer(words, scale):
    """Use smaller exact units for these authenticated words only."""
    assert words.dtype == np.dtype("<u2")
    data = (words.astype("<u4") << 16).view("<f4").astype("f8") * (1 << scale)
    assert np.isfinite(data).all() and np.max(abs(data)) < 2**34
    result = data.astype(np.int64)
    assert np.array_equal(data, result)
    return result


def squared_norms(v):
    # Split before squaring to keep partial sums within signed int64.
    a, b = v >> 16, v & 65535
    aa, ab, bb = (np.sum(x, axis=1) for x in (a*a, a*b, b*b))
    return [(int(x) << 32) + (int(y) << 17) + int(z) for x, y, z in zip(aa, ab, bb)]


def weighted(c, v):
    # Each 12-bit slice times at most 2^16 rows of magnitude < 2^34 fits int64.
    assert len(v) <= 2**16 and 0 <= c.min() <= c.max() < 2**52
    out = [0]*128
    for j in range(0, 52, 12):
        piece = ((c >> j) & 4095) @ v
        out = [x + (int(y) << j) for x, y in zip(out, piece)]
    return out


def check(raw, evidence):
    saved = json.loads(evidence.read_text())
    assert saved["case"] == "pg19-65536"
    file = raw / saved["case"] / "layer_17.npz"
    assert sha256(file.read_bytes()).hexdigest() == saved["source_sha256"]
    with np.load(file, allow_pickle=False) as f:
        q = integer(f["q"][[127, 255], :4], 18)
        k = integer(f["k"][:, 0], 23)
        v = integer(f["v"][:, 0], 32)
        positions = f["query_positions"]
    assert k.shape == v.shape and v.shape[1] == 128
    assert int(abs(q).max()) * int(abs(k).max()) * 128 < 1 << 62
    peak = int(abs(v).max())
    energy = squared_norms(v)
    rounding()
    table = coefficients()
    bounds = encloser(140, 56, 41, 51)

    def lower(delta):
        lo, hi = bounds(delta)
        assert 0 <= lo <= hi <= lo + 2
        return lo

    for which, (offset, record) in enumerate(zip(PRINTED, saved["results"], strict=True)):
        visible, paid, dense, limit = PRINTED[offset]
        n = int(positions[offset]) + 1
        assert offset == record["offset"] and n.bit_length() + 24 == 40
        assert n == visible == record["visible"] and n*512 == dense == record["dense_B"]
        bill = record["query"]
        assert bill["native_B"] == dense
        assert dense + bill["directory_B"] + bill["index_B"] == paid == bill["paid_B"]
        assert max(record["realized_rms_upper"]) <= limit / 1_000_000
        native = bytearray()
        worst = Fraction(0)
        for head in range(4):
            dots = k[:n] @ q[which, head]
            delta = dots.max() - dots
            # Integer dot units are 2^-41. A bin spans 1/8 in unscaled dot units.
            w = table[np.minimum(delta >> 38, 3840)]
            den = sum(map(int, w)) << 32
            emitted = struct.pack("<128I", *(nearest(m, den) for m in weighted(w, v[:n])))
            native.extend(emitted)
            x = [Fraction(y) * (1 << 32) for y in struct.unpack("<128f", emitted)]

            # True weights are in [c, c+2] in units of 2^-51. The unknown
            # residual per coordinate is bounded by 2*n*(peak+abs(x_j)).
            c = np.fromiter(map(lower, delta), dtype=np.int64, count=n)
            normsum = sum(int(y)*z for y, z in zip(c, energy[:n], strict=True))
            sums = weighted(c, v[:n])
            mass = sum(map(int, c))
            residual2 = sum((abs(m-mass*t) + 2*n*(peak+abs(t)))**2 for m, t in zip(sums, x))
            ratio2 = residual2 / (mass * normsum)
            assert ratio2 <= Fraction(limit, 1_000_000)**2
            worst = max(worst, ratio2)
        digest = sha256(native).hexdigest()
        assert digest == record["fp32_sha256"]
        print(offset, "ceil(1e18 * squared ratio bound)",
              -((-10**18 * worst.numerator) // worst.denominator), digest, flush=True)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path, help="authenticated smollm3 directory")
    ap.add_argument("--evidence", type=Path,
                    default=Path(__file__).resolve().parents[2] / "evidence/native-tree.json")
    args = ap.parse_args()
    check(args.raw, args.evidence)
