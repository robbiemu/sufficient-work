"""Exact complementary-sample bounds for the 57-inversion question."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def moments(n, m, spread, fourth, cross, weighted):
    """Return E[Y^2], E[Y^4], E[Q^2], E[Q Y^2] in that order."""
    b = n // 2
    p2, p3, p4 = (F(comb(b, r), comb(n, r)) for r in (2, 3, 4))
    rho = F(-1, n - 1)
    theta = F(3, (n - 1) * (n - 3))
    var_y = (1 - rho) * spread / 16
    m4 = ((3 - 6 * rho + 3 * theta) * spread**2
          + (-2 + 8 * rho - 6 * theta) * fourth) / 256
    wedges = spread + F(4 * m**2, n) - 2 * m
    var_q = (m * p2 + m * (m - 1) * p4 + wedges * (p3 - p4)
             - (m * p2)**2 - var_y)
    mixed = ((1 - 2 * rho + theta) * cross + (theta - rho) * weighted
             - m * (theta - rho**2) * spread / 2) / 32
    return var_y, m4, var_q, mixed


def small_graphs():
    """Direct balanced draws on every simple graph on six vertices."""
    n = 6
    b = n // 2
    pairs = list(combinations(range(n), 2))
    samples = [set(s) for s in combinations(range(n), b)]
    for mask in range(1 << len(pairs)):
        edges = [(i, j) for k, (i, j) in enumerate(pairs) if mask >> k & 1]
        m = len(edges)
        d = [0] * n
        for i, j in edges:
            d[i] += 1
            d[j] += 1
        z = [n * x - 2 * m for x in d]
        spread = F(sum(x**2 for x in z), n**2)
        fourth = F(sum(x**4 for x in z), n**4)
        cross = F(sum(z[i] * z[j] for i, j in edges), n**2)
        weighted = F(sum(a * x**2 for a, x in zip(d, z)), n**2)
        a = b4 = c = h = 0
        for s in samples:
            x = sum(i in s and j in s for i, j in edges)
            y = sum(d[i] for i in s) - m   # 2Y
            q = 10 * x - 2 * m - 5 * y    # 10Q for n=6
            a += y**2
            b4 += y**4
            c += q**2
            h += q * y**2
        count = len(samples)
        direct = F(a, 4 * count), F(b4, 16 * count), F(c, 100 * count), F(h, 40 * count)
        assert direct == moments(n, m, spread, fourth, cross, weighted)
    print("six-vertex graphs", 1 << len(pairs), "subsets per graph", len(samples))


N = 64
M = 505
DELTA = F(M * comb(32, 2), comb(N, 2)) - 57
# V range, s, t, 10^4 b, 10^6 c, 10^10 a
ROWS = (
    (0, 9000, 300, 0, 0, 1103, 451),
    (9000, 13000, 400, 700, 59, 672, 102),
    (13000, 16500, 500, 920, 59, 945, 49),
    (16500, 24000, 500, 1050, 31, 3143, 142),
)


def bounded(spread):
    r = 38 - F(2 * M, N)
    return moments(N, M, spread, F(spread**2, N),
                   r * spread - M * r**2, F(spread**2, 2 * M))


def verify():
    assert bounded(24000)[2] < 0 < bounded(0)[2]
    last = 0
    for lo, hi, s, t, bb, cc, aa in ROWS:
        a, b, c = F(aa, 10**10), F(bb, 10**4), F(cc, 10**6)
        assert lo == last and hi > lo and a > 0 and c > 0 and b >= 0
        assert b == 0 or lo >= 9000
        last = hi
        least = 1
        for k in range(M + 1):
            y = F(k, 2)
            for sign, target in ((-1, F(1, 2)), (1, 1)):
                deficit = DELTA + sign * y + b * (y**2 - t)
                slack = a * (y**2 - s)**2 + c * max(0, deficit)**2 - target
                assert slack >= 0
                least = min(least, slack)

        def upper(v):
            var, fourth, residual, mixed = bounded(v)
            return (a * (fourth - 2 * s * var + s**2)
                    + c * (residual - 2 * b * mixed + b**2 * (fourth - 2 * t * var + t**2)))

        left, right = upper(lo), upper(hi)
        assert left + right >= 2 * upper(F(lo + hi, 2))
        assert max(left, right) < F(49, 1000)
        print(lo, hi, "least slack", least, "endpoint bounds", left, right,
              f"{float(left):.8f}", f"{float(right):.8f}")
    assert last == 24000


def examples():
    # A 32-clique plus nine disjoint adjacent swaps.
    # The remaining 14 rows are isolated. The 32-clique forces at least
    # 66 edges if 12 of its vertices appear, while 11 give 55.
    n = 64
    order = list(reversed(range(32)))
    for i in range(32, 50, 2):
        order.extend((i + 1, i))
    order.extend(range(50, 64))
    d = [0] * n
    for i, j in combinations(order, 2):
        if i > j:
            d[i] += 1
            d[j] += 1
    assert d == [31] * 32 + [1] * 18 + [0] * 14
    assert sum(d) == 2 * M
    v = sum((x - F(2 * M, N))**2 for x in d)
    assert v > 9000
    print("clique and swaps, spread", v)

    # Eight universal vertices and a star with 29 leaves on the rest.
    d = [63] * 8 + [37] + [9] * 29 + [8] * 26
    assert sum(d) == 2 * M
    v = sum((x - F(2 * M, N))**2 for x in d)
    h = (comb(8, 2) * (38 - 63)**2
         + 8 * (38 - 63) * sum(38 - x for x in d[8:])
         + 29 * (38 - 37) * (38 - 9))
    assert h < 0 and v > 9000
    print("eight universal vertices and star, spread", v, "edge sum", h)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    small_graphs()
    verify()
    examples()
