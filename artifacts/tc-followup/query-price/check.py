"""Exact controls, including finite completion witnesses independent of up()."""
from fractions import Fraction as F
from itertools import product

from quotient import certificates, odds


def finite(q, row, i):
    # A finite menu supplies a lower bound on the universal cost.
    def key(x):
        a = sum(z*t for z, t in zip(q, x))
        return F(a*abs(a), sum(z*z for z in x)), -i
    result = []
    for j in range(1, len(q)):
        p, tail = row[:j], q[j:]
        a = sum(x*y for x, y in zip(q, p))
        norm = sum(x*x for x in p)
        weights = [0, 10**8, -10**8]
        if a:
            weights.append(F(norm, a))
        ts = [tuple(w*x for x in tail) for w in weights]
        ts.append((10**8,) + (0,)*(len(tail)-1))
        allkeys = [key(p+t) for t in ts]+[key(row)]
        result.append((min(allkeys), max(allkeys)))
    result.append((key(row), key(row)))
    return result


def panels():
    seen = extra = 0
    for q in [(0, 1, 0), (1, 0, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 1),
              (1, 1, -1), (1, -1, 0, 0)]:
        rows = [(h, b)+(c,)*(len(q)-2) for h, b, c in product((-1, 1), (-1, 0, 1), (1,))]
        grid = range(len(q))
        bounds = {(i, r): finite(q, r, i) for i in range(3) for r in rows}
        schedules = [list(grid), [0]+[1]*(len(q)-1), [0]*(len(q)-1)+[1]]
        for group in product(rows, repeat=3):
            cols = [bounds[i, r] for i, r in enumerate(group)]
            actual = sorted(range(3), key=lambda i: cols[i][-1][0], reverse=True)
            for k in (1, 2):
                valid = [d for d in product(grid, repeat=3)
                         if min(cols[i][d[i]][0] for i in actual[:k]) >
                         max(cols[i][d[i]][1] for i in actual[k:])]
                for prices in schedules:
                    menu, order, _ = certificates(q, group, k, prices)
                    lower = min(sum(prices[h] for h in d) for d in valid)
                    assert actual == order and lower == min(menu)
                    extra += min(menu[:2]) > lower
                    seen += 1
    print("finite witnesses", seen, "strict improvements from sign test", extra)
    assert extra > 0


def choices():
    assert odds(0, 1, 0) == (F(4, 3), F(243, 209), F(192, 209))
    assert odds(1, 1, 0) == (1, 1, None)
    for q, prices, common in [((1, 2, 4), [0, 3, 9], 0),
                              ((0, 1, 1), [0, 1, 4], 0),
                              ((0, 0, 2, 1), [0, 0, 2, 5], 7),
                              ((1, 0, 1), [0, 1, 1], 1)]:
        j = next(i for i, u in enumerate(q) if u)
        top = q if not j else (F(1, 8),)+q[1:]
        low = tuple(-t for t in top)
        rows = [top]*16+[low]*48
        base, _, _ = certificates(q, rows, 16, prices)
        f, total = prices[j], prices[-1]
        assert min(base) == 16*total+48*f
        a = sum(z*z for z in q[:-1])
        rows[0] = top[:-1]+(-F(a, q[-1]),)
        changed, order, _ = certificates(q, rows, 16, prices)
        assert set(order[:16]) == set(range(16))
        assert min(changed) == 48*total+16*f
        det, rand, p = odds(f, total, common)
        assert det == F(64*total+common, min(changed)+common)
        assert rand == 1+(1-p)*32*(total-f)/(min(base)+common)
        assert rand == 1+p*F(17, 2)*(total-f)/(min(changed)+common)
        print("first", f, "total", total, "common", common,
              "deterministic", det, "random", rand, "small-first", p)
    m, _, _ = certificates((1, 1, 0), [(1, 1, 1), (-1, -1, -1)], 1, [0, 1, 4])
    assert m == [4, 4, 2]
    print("two-row menu", *m)


def constants():
    # Linear bounds for the two additional inequalities.
    ca, cb = F(17, 2), F(32)
    assert F(17, 640) < 1/(4*ca)
    assert F(15, 2)/cb + F(11, 2)/ca < 1
    assert 1/((1/ca)+(1/cb)) == F(544, 81)
    print("limiting excess", F(544, 81))


if __name__ == "__main__":
    assert __debug__
    panels()
    choices()
    constants()
