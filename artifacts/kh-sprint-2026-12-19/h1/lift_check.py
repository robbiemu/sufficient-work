"""Exact checks for the order-three and order-four symmetric lifts."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multisets
from itertools import product
from random import Random


def run(p, q, order):
    rows, cols = range(p), range(q)
    cells = list(product(rows, cols))
    rng = Random(1300 + order)
    target = {t: F(rng.randrange(-99, 100)) for t in multisets(cells, order)}
    rec = {t: v for t, v in target.items() if len(set(t)) < order}
    counts = Counter()

    def residual(*cells_):
        t = tuple(sorted(cells_))
        return target[t] - rec.get(t, 0)

    for tr in [False, True]:
        row_ids, col_ids = (cols, rows) if tr else (rows, cols)
        m, n = len(row_ids), len(col_ids)

        def cell(i, j):
            return (j, i) if tr else (i, j)

        def place(tag, x, *cells_):
            t = tuple(sorted(cell(*f) for f in cells_))
            assert t not in rec and len(set(t)) == order
            rec[t] = x
            counts[tag] += 1

        def A(i, u, *cs):
            return sum(
                residual(cell(i, j), cell(u, j), *(cell(*c) for c in cs))
                for j in col_ids
            )

        def B(j, v, *cs):
            return sum(
                residual(cell(i, j), cell(i, v), *(cell(*c) for c in cs))
                for i in row_ids
            )

        def transport(r, b):
            # Result indexed by (k,v), with r[v] summed over k and b[k] over v.
            s, t = len(b), len(r)
            S = sum(r.values())
            assert S == sum(b.values())
            for k, v in product(b, r):
                yield k, v, r[v] / s + b[k] / t - S / (s * t)

        def nodiag(r, b):
            S = sum(r.values())
            assert S == sum(b.values())
            for k, v in product(col_ids, col_ids):
                if k != v:
                    x = (n - 1) * (r[v] + b[k]) + r[k] + b[v] - n * S / (n - 1)
                    yield k, v, x / (n * (n - 2))

        if order == 3:
            for i, u in combinations(row_ids, 2):
                for z, v in product(row_ids, col_ids):
                    if z in (i, u):
                        continue
                    a = A(i, u, (z, v)) / (n - 1)
                    for j in col_ids:
                        if j != v:
                            place("outside", a, (i, j), (u, j), (z, v))
            if not tr:
                for u, v in product(row_ids, col_ids):
                    r = {i: A(i, u, (i, v)) for i in row_ids if i != u}
                    b = {j: B(j, v, (u, j)) for j in col_ids if j != v}
                    for j, i, a in transport(r, b):
                        place("corners", a, (i, j), (u, j), (i, v))
            continue

        pairs = list(combinations(row_ids, 2))
        for (a, b), (r, s) in product(pairs, pairs):
            if len({a, b, r, s}) < 4:
                continue
            for x, y in product(col_ids, col_ids):
                if x == y:
                    continue
                u = A(a, b, (r, x), (s, y)) / (n - 2)
                for k in col_ids:
                    if k not in (x, y):
                        place("4,2", u, (a, k), (b, k), (r, x), (s, y))
            if a < r:
                rr = {v: A(a, b, (r, v), (s, v)) for v in col_ids}
                bb = {k: A(r, s, (a, k), (b, k)) for k in col_ids}
                for k, v, u in nodiag(rr, bb):
                    place("4,0", u, (a, k), (b, k), (r, v), (s, v))

        for a, b in pairs:
            for r in row_ids:
                if r in (a, b):
                    continue
                rr = {v: A(a, r, (r, v), (b, v)) for v in col_ids}
                bb = {k: A(b, r, (r, k), (a, k)) for k in col_ids}
                for k, v, u in nodiag(rr, bb):
                    place("2,0", u, (a, k), (r, k), (r, v), (b, v))
            for k, v in product(col_ids, col_ids):
                if k == v:
                    continue
                u = B(k, v, (a, k), (b, v)) / (m - 2)
                for r in row_ids:
                    if r not in (a, b):
                        t = tuple(
                            sorted(cell(*f) for f in [(a, k), (r, k), (r, v), (b, v)])
                        )
                        rec[t] += u

        for a, b in product(row_ids, row_ids):
            if a == b:
                continue
            for x, y in combinations(col_ids, 2):
                u = A(a, b, (a, x), (a, y)) / (n - 2)
                for k in col_ids:
                    if k not in (x, y):
                        place("star", u, (a, k), (b, k), (a, x), (a, y))
        if tr:
            # Both families of stars now filled.
            for (a, b), (x, y) in product(pairs, combinations(col_ids, 2)):
                rr = {r: A(a, b, (r, x), (r, y)) for r in row_ids if r not in (a, b)}
                bb = {k: B(x, y, (a, k), (b, k)) for k in col_ids if k not in (x, y)}
                for k, r, u in transport(rr, bb):
                    place("angles", u, (a, k), (b, k), (r, x), (r, y))
                for c, f in [(a, b), (b, a)]:
                    for z, v in [(x, y), (y, x)]:
                        rr = {
                            r: A(c, r, (r, z), (f, v))
                            for r in row_ids
                            if r not in (a, b)
                        }
                        bb = {
                            k: B(k, z, (c, k), (f, v))
                            for k in col_ids
                            if k not in (x, y)
                        }
                        for k, r, u in transport(rr, bb):
                            place("path", u, (c, k), (r, k), (r, z), (f, v))
        for a, b in pairs:
            rr = {x: A(a, b, (a, x), (b, x)) for x in col_ids}
            S = sum(rr.values())
            for x, y in combinations(col_ids, 2):
                u = (rr[x] + rr[y] - S / (n - 1)) / (n - 2)
                sq = [(a, x), (b, x), (a, y), (b, y)]
                if not tr:
                    place("rectangle", u, *sq)
                else:
                    rec[tuple(sorted(cell(*f) for f in sq))] += u

    checked = 0
    for cs in multisets(cells, order - 2):
        for f in cells:
            assert not residual(f, f, *cs)
            checked += 1
        for i, u in multisets(rows, 2):
            assert sum(residual((i, j), (u, j), *cs) for j in cols) == 0
            checked += 1
        for j, v in multisets(cols, 2):
            assert sum(residual((i, j), (i, v), *cs) for i in rows) == 0
            checked += 1
    changed = sum(target[t] != rec[t] for t in rec)
    assert changed
    print(
        p,
        q,
        "order",
        order,
        "checked",
        checked,
        "changed",
        changed,
        "assigned",
        sorted(counts.items()),
    )


if __name__ == "__main__":
    for k in [3, 4]:
        run(4, 5, k)
