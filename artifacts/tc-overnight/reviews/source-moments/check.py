"""Independent rational checks for source-moments.md with no target imports."""
from fractions import Fraction as Q
from itertools import combinations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def events(atoms, counts, rule):
    # The local rule gives the probability of index zero at each atom.
    return [(x, i, Q(n, sum(counts))*q)
            for x, n, p in zip(atoms, counts, rule, strict=True)
            for i, q in enumerate((p, 1-p)) if q]


def moments(events, book):
    data = [(x, book[i], w) for x, i, w in events]
    return tuple(tuple(sum(r[2]*r[a][i]*r[b][j] for r in data)
                       for i, j in product(range(2), repeat=2))
                 for a, b in ((0, 0), (1, 1), (0, 1)))


def check_faces(table):
    # Find each negative-slope lower edge by supporting price. Check that
    # one-observation changes cover its entire interval of second losses.
    slopes = {(a-c)/(d-b) for (a, b), (c, d) in combinations(table.values(), 2)
              if (a-c)*(d-b) > 0}
    faces = widest = 0
    for slope in slopes:
        best = min(a+slope*b for a, b in table.values())
        tied = {k:b for k, (a, b) in table.items() if a+slope*b == best}
        lo, hi = min(tied.values()), max(tied.values())
        if lo == hi:
            continue
        spans = sorted((tied[u], tied[v]) for u, v in product(tied, repeat=2)
                       if tied[u] < tied[v] and sum(a != b for a, b in zip(u, v)) == 1)
        for begin, end in spans:
            assert begin <= lo
            lo = max(lo, end)
        assert lo == hi
        faces += 1
        widest = max(widest, len(tied))
    return faces, widest


def hidden():
    unit = [(1, 0), (0, 1)]
    x = [(1, 1), (2, 2), (3, 3), (3, 2)]
    ix = list(product((0, 1), (Q(1, 4), Q(3, 4)), (0, 1), (Q(1, 3), Q(2, 3))))
    iy = list(product((0, 1), (Q(1, 4), Q(3, 4))))
    classes = [(Q(2, 5), [2, 3, 1, 2], [3, 1]), (Q(3, 5), [3, 2, 2, 1], [1, 2])]
    loss = {}
    for t, u, v in product(range(2), ix, iy):
        # Requests use the same atom number within a class.
        shifted = [(1, Q(1, 4)), (Q(1, 4), 1)]
        y = [unit[t], shifted[t]]
        book = [unit[t], (Q(1, 5),)*2]
        value = 0
        for pi, dx, dy in classes:
            xx, yy = events(x, dx, u), events(y, dy, v)
            raw = sum(p*q*(dot(a, b)-dot(unit[i], book[j]))**2
                      for (a, i, p), (b, j, q) in product(xx, yy))
            norm, gram, cross = moments(xx, unit)
            base, cov, mixed = moments(yy, book)
            assert raw == dot(norm, base)+dot(gram, cov)-2*dot(cross, mixed)
            value += pi*raw
        loss[t, u, v] = value
    results = [check_faces({u:(loss[0, u, v], loss[1, u, w]) for u in ix})
               for v, w in product(iy, repeat=2)]
    assert max(k for _, k in results) >= 8
    print("hidden laws", len(loss), "request pairs", len(results),
          "efficient segments", sum(n for n, _ in results), "max ties", max(k for _, k in results))


def means(events):
    out = {}
    for i in (0, 1):
        mass = sum(p for _, j, p in events if i == j)
        if mass:
            out[i] = tuple(sum(p*x[d] for x, j, p in events if i == j)/mass
                           for d in range(2))
    return out


def posterior():
    # All three messages are visible when computing the direct product mean.
    inputs = [([(3, 1), (-1, 2), (1, -1)], [1, 3, 2]),
              ([(2, -1), (-2, 3)], [3, 5]), ([(1, 1), (0, -2)], [1, 2])]
    choices = []
    for xs, counts in inputs:
        n = len(xs)
        rules = ([0]*n, [0]+[1]*(n-1), [Q(i+1, n+1) for i in range(n)])
        choices.append([events(xs, counts, r) for r in rules])
    checked = codes = 0
    for xx, yy, zz in product(*choices):
        codes += 1
        books = [means(e) for e in (xx, yy, zz)]
        cells = {}
        for (x, i, p), (y, j, q), (z, k, r) in product(xx, yy, zz):
            w, s, t = cells.get((i, j, k), (0, 0, 0))
            cells[i, j, k] = (w+p*q*r, s+p*q*r*dot(x, y), t+p*q*r*dot(x, z))
        assert sum(w for w, _, _ in cells.values()) == 1
        for (i, j, k), (w, s, t) in cells.items():
            assert s/w == dot(books[0][i], books[1][j])
            assert t/w == dot(books[0][i], books[2][k])
            checked += 1
    print("independent triples", codes, "occupied message cells", checked)

    # Pairwise independent signs. A last message reveals the first product.
    rows = [(s, t, s*t) for s, t in product((-1, 1), repeat=2)]
    assert all(len({(x[i], x[j]) for x in rows}) == 4 for i, j in combinations(range(3), 2))
    via_last = Q(sum((s*t-y2)**2 for s, t, y2 in rows), len(rows))
    separate = Q(sum((s*t)**2 for s, t, _ in rows), len(rows))
    assert (via_last, separate) == (0, 1)
    print("pairwise only, first loss using last index", via_last, "vs separate means", separate)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    hidden()
    posterior()
