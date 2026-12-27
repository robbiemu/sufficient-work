"""Exact lower count for the value-only service. Run with Python 3.11 and -B."""

from fractions import Fraction as F
from math import factorial, floor
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reviews" / "price"))
import counts


G, R = 76, 52 * 76
S = 52 * 1024 * 2**83
M = counts.alphabet(F(1, 16))
D = S // 65536
L = M - 1 - 2 * D
P, Q = F(63, 64), F(127, 64)
A = [F(1, 4096), F(1, 128), 1] + [P] * 4 + [Q] * 12
B = [0] * 3 + [counts.BIAS] * 16
E = [F(256, 832)] * 2 + [F(347, 832)] * 17
V = F(7, 64)
Y = 15 + V
PEAK = 30 + 36 * F(13, 128 * 16) + V
U = PEAK - F(1, 128)
LIMIT = [PEAK, PEAK, U] + [Y] * 4 + [V] * 12
H = U + 4 * P * Y + 12 * Q * V
OFFSET = (A[0] + A[1]) * PEAK


def dot(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def interval():
    """Extend columns 4 through 12 after the four-square seed."""
    rho = F(15, 16)
    sites = 2**72
    for c in range(4, 13):
        n = 32 if c == 4 else 512
        peak = F(255, 2**21) if c <= 6 else F(1, 64 if c <= 11 else 16)
        gap = F(1, 2**14 if c <= 11 else 4096)
        initial = F(7, 2) * 255 / 2**(21 if c <= 6 else 19 if c <= 11 else 12)
        magnitude = peak * (n * rho + (0 if c <= 6 else 36 * F(13, 128)))
        jump = 2 * gap * (R * rho * (initial + magnitude) + n * peak * F(129, 128)**2)
        assert jump * 2**80 <= sites
        sites += counts.whole(R * magnitude**2 * 2**80)
    assert sites > 1199 * R * 2**80
    return sites


def bounds():
    # Two reserved private fields and the 77 low bits.
    sites = 2**77
    for slope in (F(91, 4), 8 * 91):
        step = slope * 2**71
        assert step <= sites
        sites += 512 * step
    C = counts.whole(2 * S * dot(A, E))
    assert C + sites == M and 2 * 1016 * 91 * 2**71 <= sites
    assert M == 2**77 + 2*S*F(347, 832)*sum(A)
    assert 2 * D < C < L
    assert 2600 * (L - C + 2*D) < L
    assert 19 * 150 * F(27, 64) < 1300 and 150 * F(7, 4 * 4096) < 1
    # The common displacements use one final correction in column 15.
    assert F(13, 128 * 8192) < F(D, S)
    assert F(7, 32768) < F(1, 4096)
    assert (sum(A) - 1) / 4096 + F(D, S) < PEAK - U
    error = F(1, 128) + 18 * F(1, 4096)
    assert 2 * sum(LIMIT) / 512 + 2 * error < 1
    actual = [PEAK]*3 + LIMIT[3:]
    assert max(2 * (b + l + F(27, 64)) for b, l in zip(B, actual)) < 150
    assert 2 * 150 * error < 4 and 19 * F(27, 64)**2 < 4
    assert 2 * 2 * PEAK * F(91, 832) < 14
    # Low rows and special row. The largest special prefix has weight exactly 3.
    assert (F(7, 4) + 1) / 16 + F(1, 32) < F(1, 4)
    assert F(3, 16) + V < F(3, 10)
    # Early private digits vary the repeated high rows even at zero drive.
    assert 255 * 2048 < 2**19 and 255 * 16 < 2**12
    early = 12 * F(7, 4096)**2 + F(7, 32)**2
    other = 11 * 32 * G / F(16) + 19 * 2 * (64 * F(3, 10) + F(3, 10)**2)
    assert early + other / R < 1
    # Jump on a path between endpoint choices, with arbitrary private realizations.
    residual = sum(abs(2*b - 58*a) + 2*l for a, b, l in zip(A, B, actual))
    assert residual < 630 and 58 * F(2*D + 2**77, S) < 1
    assert 150 + 2 * F(27, 64) * 630 + 1 + 4 + 1 < 700


def displacement(x, z, top):
    """Fill the three groups in opposite orders at fixed weighted sum."""
    t = [z, z] + [-u for u in LIMIT[2:]]
    amount = x - dot(A, t)
    groups = ([[3], [4], [5], [6], range(7, 19), [2]] if top
              else [[2], range(7, 19), range(3, 7)])
    for group in groups:
        weight = sum(A[i] for i in group)
        step = min(2 * LIMIT[group[0]], amount / weight)
        for i in group:
            t[i] += step
        amount -= weight * step
    assert not amount and dot(t, A) == x
    assert all(abs(v) <= limit for v, limit in zip(t, LIMIT))
    return t


def average(left, right, z, top):
    """Mean quadratic and a lower bound for the mean signed linear advantage."""
    n = counts.whole((right - left) * S)
    start, end = [displacement(x, z, top) for x in (left, right)]
    delta = [b - a for a, b in zip(start, end)]
    mean = [a + d * F(n-1, 2*n) for a, d in zip(start, delta)]
    common = dot(mean, mean) + 2 * dot(B, mean) + dot(delta, delta) * F(n*n-1, 12*n*n)
    c = [2 * (b + x) for b, x in zip(B, mean)]
    greedy = sum(E[i]*E[j]*abs(c[i]*A[j] - c[j]*A[i])
                 for i in range(19) for j in range(i)) / dot(A, E)
    return common, ((G - 1) * greedy + (1 if top else -1) * dot(c, E)) / G


def main():
    bounds()
    print("Private sites, shift denominator, trim per end", M, S, D)
    print("Early loss sites", interval())
    cuts = {-H, H, H - OFFSET, -H + 2*U, -H + 2*U + 24*Q*V}
    for sign in (-1, 1):
        origin = -H + sign*OFFSET
        cuts.update(origin + 2*j*P*Y for j in range(5))
        cuts.add(origin + 8*P*Y + 24*Q*V)
    cuts = sorted(t for t in cuts if -H <= t <= H)
    common = private = F(0)
    for left, right in zip(cuts, cuts[1:]):
        z = -PEAK if left < H - OFFSET else PEAK
        lower, gain_lo = average(left, right, 0, False)
        upper, gain_hi = average(left, right, z, True)
        weight = (right - left) / (2 * H)
        common += weight * (upper - lower)
        private += weight * (gain_hi + gain_lo)
    print("Pieces, common and private in thousandths down", len(cuts)-1,
          floor(1000*common), floor(1000*private))
    width = 1199 + floor(common + private) - (4 + 4 + 1 + 14 + 4)
    shifts = counts.whole(2 * H * S)
    vectors = shifts * G * L**(G-1)
    tables = vectors * width * R * 2**80
    threshold = factorial(G) << 15558
    print("Shifts and certified mean width per high row", shifts, width)
    print("Squared table count / (76! * 2^15558), millionths down", tables**2 * 10**6 // threshold)
    assert tables**2 * 10**6 > 1_005_351 * threshold
    assert threshold < tables**2 < 2 * threshold
    print("Value-only lower width", counts.bits((tables**2 + factorial(G)-1) // factorial(G)))


if __name__ == "__main__":
    main()
