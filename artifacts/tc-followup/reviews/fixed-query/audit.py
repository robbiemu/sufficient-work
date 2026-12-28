"""Independent finite witnesses, adaptive decision trees and interval bounds."""
import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "query-price"))
from quotient import certificates, odds


def zero_tail():
    example = [(1, -1, 3), (-1, 1, -7)]
    menu, order, _ = certificates((1, 1, 0), example, 1, [0, 1, 4])
    assert menu == [5, 5, 2] and order == [0, 1]
    rows = [(1, -1, 0, 0), (1, -1, 0, 1), (-1, 1, 0, 1),
            (1, 1, -1, 0), (-1, -1, 1, 0), (1, 0, -1, 1), (-1, 0, 1, 0)]
    grid = (-64, -3, -2, -1, 0, 1, 2, 3, 64)
    prices = [[0, 1, 2, 5], [0, 3, 3, 3], [0, 0, 0, 1], [0, 0, 1, 4]]
    tests = strict = tied = 0
    for q in [(1, 0, 0, 0), (0, -1, 0, 0), (1, 1, 0, 0),
              (0, 1, -1, 0), (1, 0, 1, 0), (0, 0, 1, 0)]:
        @cache
        def interval(prefix):
            values = []
            for suffix in product(grid, repeat=4-len(prefix)):
                r = prefix + suffix
                dot = sum(x*y for x, y in zip(q, r))
                values.append(F(dot*abs(dot), sum(x*x for x in r)))
            return min(values), max(values)

        for panel in product(rows, repeat=3):
            ranges = [[tuple((s, -i) for s in interval(r[:d+1]))
                       for d in range(4)] for i, r in enumerate(panel)]
            full = [row[-1][0] for row in ranges]
            order = sorted(range(3), key=full.__getitem__, reverse=True)
            for k in (1, 2):
                valid = [h for h in product(range(4), repeat=3)
                         if min(ranges[i][h[i]][0] for i in order[:k]) >
                         max(ranges[i][h[i]][1] for i in order[k:])]
                tied += full[order[k-1]][0] == full[order[k]][0] == 0
                for c in prices:
                    bound = min(sum(c[d] for d in h) for h in valid)
                    menu, ids, _ = certificates(q, panel, k, c)
                    assert order == ids and bound == min(menu)
                    strict += bound < min(menu[:2])
                    tests += 1
    assert strict and tied
    print("zero-tail prices", tests, "strict", strict, "zero ties before prices", tied)


def adaptive():
    # Stage one costs f, stage two costs D-f. Count rows at or past each stage.
    a, b, D = 16, 48, 3
    base, each = 136, 32
    q, row = (0, 1, 0, 1), (1, 1, 0, 1)
    for f in (0, 1, 3):
        @cache
        def solve(h, i, g, j):
            # Each coordinate of the result has its own minimizing reader.
            small, large = f*h+(D-f)*i, f*g+(D-f)*j
            if i == a or j == b:
                delta = small+large-a*D
                return delta, base*delta + each*(a-i)*(small+large-b*D)
            choices = []
            if h < a:
                choices.append(solve(h+1, i, g, j))
            if g < b:
                choices.append(solve(h, i, g+1, j))
            if i < h:
                det, mix = solve(h, i+1, g, j)
                defect = small+D-f
                choices.append((max(det, defect), mix+each*defect))
            if j < g:
                det, mix = solve(h, i, g, j+1)
                choices.append((max(det, large+D-f), mix))
            return tuple(map(min, zip(*choices)))

        det, mix = solve(0, 0, 0, 0)
        states = solve.cache_info().currsize
        solve.cache_clear()
        assert det == a*D and mix == base*(b-a)*D
        assert F(mix, D*(base+each*a)) == F(544, 81)
        for defect in range(-1, a+b):
            rows = [row]*a+[tuple(-v for v in row)]*b
            if defect >= 0:
                r = rows[defect]
                rows[defect] = r[:-1]+(-r[-1],)
            costs, ids, _ = certificates(q, rows, a, [0, 2, 2+f, 2+D])
            assert set(ids[:a]) == set(range(a))
            assert min(costs) == 128 + (b if 0 <= defect < a else a)*D
        for charge in (0, 7, 10**6):
            ca, cb = (128+charge+t*D for t in (a, b))
            rd, rr, p = odds(2, 2+D, charge)
            assert rd == 1+F(det, cb)
            assert rr == 1+F(mix, base*ca+each*a*cb)
            assert rr == 1+(1-p)*F((b-a)*D, ca) == 1+p*F((a+1)*D, 2*cb)
        print("stage costs", f, D-f, "states", states, "det", det, "weighted", mix)


def minimum(fn, knots):
    # On each interval interpolate the exact quadratic in local coordinates.
    values = [fn(x) for x in knots]
    for l, r in zip(knots, knots[1:]):
        c, m, e = fn(l), fn((l+r)/2), fn(r)
        a = 2*(e+c-2*m)
        b = e-c-a
        if a > 0 and -2*a < b < 0:
            values.append(fn(l-(r-l)*b/(2*a)))
    return min(values)


def thresholds():
    a, b = 16, 48
    C, K = F(17, 2), F(32)
    intervals = {a: (F(11, 2), F(15, 2)), b: (F(6), F(16))}
    included = sum(i <= 8 and i < t for i, t in product(range(1, a+1), repeat=2))
    assert F(included, a*(a-1)) == F(23, 60)

    def survival(s, z):
        l, r = intervals[s]
        return max(F(0), min(F(1), (r-z)/(r-l)))

    for s, cap in [(a, C), (b, K)]:
        def margin(z):
            gap = max(F(0), s-z)
            gain = sum(max(F(0), gap-i) for i in range(1, s+1))/s
            return cap-gap+survival(s, z)*gain

        knots = sorted(set(map(F, range(65-s))) | set(intervals[s]))
        assert minimum(margin, knots) == 0

    for side in (a, b):
        def excess(z):
            if side == a:
                return C-(a-z)/4, (z+1)*survival(b, z)/2
            return z*survival(a, z), min(z, K)

        def margin(z):
            u, v = excess(z)
            return 64-z-b*u/C-a*v/K if ratio else 1-u/C-v/K

        knots = sorted(set(map(F, range(side+1))) | set(intervals[64-side]))
        for ratio in (True, False):
            assert minimum(margin, knots) == 0
    print("minimum starting, zero-charge and additive margins 0 on both sides")


if __name__ == "__main__":
    assert __debug__
    zero_tail()
    adaptive()
    thresholds()
