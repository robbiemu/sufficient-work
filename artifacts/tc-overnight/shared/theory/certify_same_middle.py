"""Exact rational certificate and example for same-middle.md."""

from fractions import Fraction as F
from math import isqrt

from check_weighted_planes import circle, replay

GRID = 10**10


def lower(x):
    return F(isqrt(x.numerator * GRID * GRID // x.denominator), GRID)


def upper(x):
    return lower(x) + F(1, GRID)


def test(box, small):
    """Return 0 for a split, 1 for the bound or 2 for an empty feasible set."""
    (s, S), (n, N), (r, R), (l, L) = box
    if (1-s*s) * (1-n*n) < (F(3, 4) if small else F(16, 25)):
        return 2
    h = l*n*n
    if 2*h*h > 1:
        return 2

    ml = lower(1 - (1-r*r)*N*N)
    mh = min(F(1), upper(1 - (1-R*R)*n*n))
    assert isinstance(mh, F)
    c = lower(1 - S*S)
    ghmin = h + lower(1 - h*h)
    if not small and ml * (c*ghmin + s) + r * (1/mh - 1) >= F(7, 5):
        return 2

    H = min(F(708, 1000), L*N*N)
    g = lower(1 - H*H)
    gh = upper(F(2)) if 2*H*H >= 1 else H + upper(1 - H*H)
    v = 2*g * (c - S*gh) / (1 + gh)
    if v < 0:
        return 0
    goal = (1-r*r) / (1+ml) * (upper(1-S*S) + S - r/mh)
    if ml*v*l >= goal:
        return 1

    pl = (1-R*R)*lower(1-N*N)/mh
    pu = min(F(1), (1-r*r)*upper(1-n*n)/ml)
    diff = max(F(0), g*pl - R/ml*L*N)
    den = upper(S*S*mh*mh + N*N*pu*pu) + S*mh
    return int(ml*v*l + (1-H)*diff*diff/den >= goal)


def certificate(small):
    cap = F(1, 2) if small else F(3, 5)
    stack = [((F(0), cap),)*2 + ((F(0), F(1, 2)), (F(0), F(32)))]
    counts = [0, 0, 0]
    factors = (2, 2, 2, F(1, 4))
    while stack:
        b = stack.pop()
        result = test(b, small)
        counts[result] += 1
        if result == 0:
            k = max(range(4), key=lambda i: factors[i]*(b[i][1]-b[i][0]))
            lo, hi = b[k]
            assert hi - lo >= F(1, 10000) and counts[0] < 30000
            mid = (lo + hi) / 2
            for z in ((lo, mid), (mid, hi)):
                stack.append(b[:k] + (z,) + b[k+1:])
    assert counts[0] + 1 == counts[1] + counts[2]
    print("bisections, proved, excluded", *counts)


def examples():
    assert 8/lower(F(10)) - F(12, 5) < F(13, 100)
    assert 4/(85*upper(F(17))) > F(1, 100)
    assert F(13, 100) - F(1, 100) == F(3, 25)
    zero = circle(1, 0, 1)
    p = circle(4, 3, 5)
    x = circle(84, 13, 85)
    y = circle(15, 8, 17)
    scales = (F(1), F(1, 2))
    costs = replay("first", (p, p), scales, scales, (x, p))
    assert costs == (F(6, 17), F(29, 85))
    swapped = replay("second", (p, p), scales, scales, (y, zero))
    assert swapped == costs[::-1]


if __name__ == "__main__":
    certificate(True)
    certificate(False)
    examples()
