"""Independent numerical audit from repository root. Tiny exact cumulative replies only."""
from decimal import Decimal, Context, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from pathlib import Path
from unittest.mock import patch
import json
import sys

import numpy as np

D = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic").resolve()
sys.path.insert(0, str(D.parent / "paid-query"))
import bucket
import terminal as t

assert Path(t.__file__).resolve() == D / "terminal.py"
if (D.parent / "paid-query" / "bucket.py").is_file():
    assert Path(bucket.__file__).resolve() == D.parent / "paid-query" / "bucket.py"
H = 1 << 263
W = 128
ONE = 0x3F80
BIG = 0x7F7F
NEG = 0x8000
TINY = 1
rho, eps = F(1, 64), F(1, 1 << 23)
kappa_up, sqrt_eps_up = F(276214, 10**8), F(34527, 10**8)
assert kappa_up**2 >= F(1, 1 << 17) and sqrt_eps_up**2 >= eps
bound = kappa_up + 2 * (rho + sqrt_eps_up) / (1 - rho - eps)
assert bound < F(36, 1000)


def expand(b):
    """Signed BF16 integer in units of 2^-133."""
    exp, m = divmod(b & 0x7FFF, 128)
    assert 0 <= b < 65536 and exp < 255
    units = ((128 + m) << (exp - 1)) if exp else m
    return -units if b & NEG else units


def f32(u):
    """Exact emitted coordinate, also in units of 2^-133."""
    exp, m = divmod(u & 0x7FFFFFFF, 1 << 23)
    assert exp < 255
    mag = (((1 << 23) + m) << (exp - 1)) if exp else m
    return F(-mag if u >> 31 else mag, 1 << 16)


def check_nearest(word, x):
    rank = word & 0x7FFFFFFF
    assert word == (rank | (1 << 31) if x < 0 and rank else rank)
    distance = abs(f32(rank) - abs(x))
    for neighbor in (rank - 1, rank + 1):
        if neighbor >= 0:
            alt = abs(f32(neighbor) - abs(x))
            assert distance < alt or distance == alt and rank % 2 == 0


def weights(d, digits=110):
    """Outward decimal endpoints with exact conversion to rationals."""
    if d == 0:
        return F(1), F(1)
    assert d > 0
    c = Context(prec=digits)
    down, up = Context(prec=digits, rounding=ROUND_FLOOR), Context(prec=digits, rounding=ROUND_CEILING)
    root = c.sqrt(Decimal(W))
    a, b = Decimal(-d), Decimal(1 << 266)
    lo = down.divide(down.divide(a, b), c.next_minus(root))
    hi = up.divide(up.divide(a, b), c.next_plus(root))
    return F(c.next_minus(c.exp(lo))), F(c.next_plus(c.exp(hi)))


def fixture(name, q, rows, expected_bins, expected_words=None):
    data = []
    for freq, k, v in rows:
        assert len(q) == len(k) <= W and len(v) <= W and freq > 0
        dot = sum(expand(a) * expand(b) for a, b in zip(q, k))
        data.append((freq, dot, tuple(map(expand, v))))
    width = len(data[0][-1])
    assert all(len(v) == width for freq, dot, v in data)
    n = sum(freq for freq, dot, v in data)
    p = n.bit_length() + 24
    J = 96 * p
    live = np.zeros(W, dtype="<u2")
    live[:len(q)] = q
    expected_q = tuple(map(expand, q)) + (0,) * (W - len(q))
    thresholds = []

    def ge(decoded, threshold):
        assert decoded == expected_q and type(threshold) is int
        thresholds.append(threshold)
        total = 0
        sums = [0] * W
        for freq, dot, units in data:
            if dot >= threshold:
                total += freq
                for i, x in enumerate(units):
                    sums[i] += freq * x
        return total, tuple(sums)

    result, receipt = bucket.head(n, live, ge)
    assert result.dtype == "<f4" and result.shape == (W,)
    out = list(map(int, result.view("<u4")))
    assert not any(out[width:])
    a = max(dot for freq, dot, units in data)
    assert int(receipt["maximum"]) == a and receipt["precision"] == p
    calls = len(thresholds)
    last = min(J, 1 + max((a - dot) // H for freq, dot, v in data))
    assert calls == receipt["calls"] == 530 + last
    assert thresholds[530:] == [a - (j + 1) * H + 1 for j in range(last)]
    # Independent per-row assignment, including the exact boundary d = J*H.
    counts = {}
    for freq, dot, v in data:
        j = (a - dot) // H
        if j < J:
            counts[j] = counts.get(j, 0) + freq
    assert counts == expected_bins and receipt["tail"] == n - sum(counts.values())
    assert [(j, m) for j, m, c in receipt["bins"]] == sorted(counts.items())
    coeff = {j: c for j, m, c in receipt["bins"]}
    for j, c in coeff.items():
        lower = F(c, 1 << p)
        wl, wh = weights((j + 1) * H)
        assert 0 <= lower <= wl <= wh <= lower + F(2, 1 << p)
    num, norm = [0] * width, 0
    for freq, dot, v in data:
        c = coeff.get((a - dot) // H, 0)
        norm += freq * c
        for i, x in enumerate(v):
            num[i] += freq * c * x
    assert 0 < coeff[0] < 1 << p and norm > 0
    assert receipt["weighted_count"] == hex(norm)
    if expected_words is not None:
        assert out[:width] == expected_words
    for i in range(width):
        check_nearest(out[i], F(num[i], norm))
    # Bound the original weighted residual at the emitted word. The numerator
    # contains a lower-endpoint sum and a separate absolute interval width.
    true_lo, true_hi, energy_lo = F(0), F(0), F(0)
    residual, slack = [F(0)] * width, [F(0)] * width
    for freq, dot, v in data:
        d = a - dot
        j = d // H
        wl, wh = weights(d)
        c = F(coeff.get(j, 0), 1 << p)
        assert c <= wl and wh - c <= rho * wl + F(2, 1 << p)
        true_lo += freq * wl
        true_hi += freq * wh
        energy_lo += freq * wl * sum(x * x for x in v)
        for r, x in enumerate(v):
            diff = x - f32(out[r])
            residual[r] += freq * wl * diff
            slack[r] += freq * (wh - wl) * abs(diff)
    assert F(norm, 1 << p) >= (1 - rho - eps) * true_hi
    sq = sum((abs(a) + b)**2 for a, b in zip(residual, slack))
    assert sq <= F(36, 1000)**2 * true_lo * energy_lo
    if name == "tiny_midpoint":
        assert sq / (true_lo * energy_lo) == F(1, 1 << 17)
    if name == "underflow_only":
        assert energy_lo > 0 and weights(16384 << 266)[1] < F(1, 1 << 1075)
    return dict(case=name, rows=n, calls=calls, bins=counts,
                words=[f"{x:08x}" for x in out[:width]], first=coeff[0])


def checks():
    q = [BIG, BIG, TINY, ONE]

    # Last coordinate deficits are 0, 1/8 and 336 (=12p). A tiny product
    # shifts the last two deficits one integer unit either side of each boundary.
    def key(u, t):
        return [BIG, BIG | NEG, u, t]

    boundary = [
        (1, key(0, 0), [ONE, BIG, 0]),
        (1, key(1, 0xbe00), [ONE | NEG, BIG | NEG, 0]),
        (1, key(0, 0xbe00), [ONE, 0, 0]),
        (1, key(0x8001, 0xbe00), [0, 0, 1]),
        (1, key(1, 0xc3a8), [0, 0, BIG]),
        (1, key(0, 0xc3a8), [0, 0, BIG]),
        (1, key(0x8001, 0xc3a8), [0, 0, BIG]),
        (1, key(0, 0xc3a8), [0, 0, BIG | NEG]),
    ]
    # The true mean is positive even though a common bin weight cancels it.
    wl, wh = weights(H - 1)
    assert F(55, 10000) < (1 - wh) / (1 + wh) <= (1 - wl) / (1 + wl) < F(56, 10000)
    yield fixture("coarse_mean", [ONE, TINY],
                  [(1, [0, 0], [ONE]), (1, [0xbe00, 1], [ONE | NEG])], {0: 2}, [0])
    yield fixture("boundary", q, boundary, {0: 2, 1: 2, 2687: 1}, [0x3e7e95f7, 0, 0x3fa5])
    reps = 1 << 17
    yield fixture("tiny_midpoint", [0], [(1, [0], [1, 0x8001]), (reps - 1, [0], [0, 0])],
                  {0: reps}, [0, 0])
    yield fixture("tiny_odd", [0], [(3, [0], [1, 0x8001]), (reps - 3, [0], [0, 0])],
                  {0: reps}, [2, 0x80000002])
    yield fixture("underflow_only", [0x4300], [(1, [0], [0]), (1, [0xc300], [BIG])], {0: 1}, [0])
    yield fixture("neg_max", [BIG] * W, [(1, [BIG | NEG] * W, [BIG, BIG | NEG])], {0: 1}, [0x7f7f0000, 0xff7f0000])
    yield fixture("pos_max", [BIG] * W, [(1, [BIG] * W, [1, 0x8001])], {0: 1}, [0x00010000, 0x80010000])
    yield fixture("zero_energy", [ONE], [(1, [ONE], [0, 0x8000]), (1, [0], [0x8000, 0])], {0: 1, 8: 1}, [0, 0])

    groups = 1 << 80
    yield fixture("large_count", [ONE | NEG], [(groups + 1, [0], [BIG]), (groups, [0], [BIG | NEG])],
                  {0: 2 * groups + 1})


def receipt_limit():
    """Isolate receipt formatting with an independently enclosed top-bin coefficient."""
    n = 1 << 7200
    p = n.bit_length() + 24
    # Compute one admissible lower coefficient directly. This avoids evaluating
    # thousands of large, exact Taylor terms just to test a conversion.
    wl, wh = weights(H, digits=2220)
    c = (wl.numerator << p) // wl.denominator
    assert (1 << (p - 1)) < c and F(c, 1 << p) <= wl <= wh <= F(c + 2, 1 << p)
    # The real helper also exceeds one half by the proved lower bound.
    assert (n << (p - 1)) > 10**4300
    total = n * c
    if getattr(sys, "get_int_max_str_digits", lambda: 0)() == 4300:
        try:
            str(total)
        except ValueError:
            pass
        else:
            raise AssertionError("expected the default decimal digit cap")
    zeros = (0,) * W
    sums = (n << 133,) + (0,) * (W - 1)

    def ge(q, threshold):
        assert q == zeros
        return (n, sums) if threshold <= 0 else (0, zeros)

    with patch.object(bucket, "_slow_coefficient", return_value=c) as substitute:
        emitted, receipt = bucket.head(n, np.zeros(W, dtype="<u2"), ge)
        substitute.assert_called_once_with(-H, p)
    assert receipt["weighted_count"] == hex(total)
    assert receipt["calls"] == 531 and receipt["bins"] == [(0, n, c)]
    assert emitted.view("<u4").tolist() == [0x3f800000] + [0] * (W - 1)
    return dict(rows_power=7200, precision=p, weighted_count_bits=total.bit_length(),
                weighted_hex_digits=len(receipt["weighted_count"]) - 2)


if __name__ == "__main__":
    print(json.dumps(dict(rational_bound=str(bound), examples=list(checks()),
                          receipt_only=receipt_limit()), indent=2))
