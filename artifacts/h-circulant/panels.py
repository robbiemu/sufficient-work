"""Exact small checks for permuted-core.md. No asymptotic cost measurement."""

from collections import Counter
from itertools import combinations


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def walsh_panel():
    table = [[(i & j).bit_count() % 2 for j in range(8)] for i in range(8)]
    signatures = [0]*8
    panel = []
    for expected in (12, 4, 0):
        blocks = [[i for i, v in enumerate(signatures) if v == s] for s in set(signatures)]

        def survivors(row):
            z = sum(len(b)**2-2*len(b)+sum(1-2*row[i] for i in b)**2 for b in blocks)
            direct = sum(row[i] == row[j] for b in blocks for i, j in combinations(b, 2))
            check(z == 4*direct, "split score")
            return direct

        count, p = min((survivors(row), p) for p, row in enumerate(table))
        check(count == expected, "survivors")
        signatures = [2*s+b for s, b in zip(signatures, table[p])]
        panel.append(p)
    check(panel == [1, 2, 4] and len(set(signatures)) == 8, "one known order")
    print("Walsh rows", panel, "pairs 28 12 4 0")


def hidden_orders():
    n = 31
    support = {i*i % n for i in range(1, n)}
    rows = [{(x+r) % n for x in support} for r in range(n)]
    check(len(support) == 15 and all(len(a & b) == 7 for a, b in combinations(rows, 2)),
          "bordered Gram")

    def extensions(panel):
        parts = [set() for _ in range(8)]
        for j in range(n):
            parts[sum(1 << i for i, r in enumerate(panel) if j in rows[r])].add(j)
        check(list(map(len, parts)) == [3, 5, 5, 3, 5, 3, 3, 4], "histogram")
        return {r: tuple(len(b & row) for b in parts) for r, row in enumerate(rows)
                if r not in panel}

    a = extensions([0, 1, 3])
    b = extensions([0, 1, 4])
    check(a[5] == (2, 2, 2, 2, 3, 1, 1, 2) and a[5] not in b.values(), "extension")
    counts = len(set(a.values())), len(set(b.values()))
    check(counts == (22, 19), "distinct types")
    print("Paley extensions", counts, "distinguishing row", a[5])

    # Keep first the separate marginal histograms, then the entire joint one.
    common = Counter(a.values()) & Counter(b.values())
    check((len(common), sum(common.values())) == (14, 16), "marginal overlap")
    pairs = [(i, j) for i in a for j in b if a[i] == b[j]]
    witnesses = Counter()

    def histogram(panel):
        return Counter(tuple(j in rows[r] for r in panel) for j in range(n))

    def extend(left, right):
        witnesses[len(left)-3] += 1
        for i, j in pairs:
            if (len(left) == 3 or i > left[-1]) and j not in right:
                if histogram(left+(i,)) == histogram(right+(j,)):
                    extend(left+(i,), right+(j,))

    extend((0, 1, 3), (0, 1, 4))
    check(witnesses == Counter({0: 1, 1: 30, 2: 23, 3: 5, 4: 1}), "joint overlap")
    check(histogram((0, 1, 3, 6, 16, 19, 23)) == histogram((0, 1, 4, 6, 21, 13, 23)),
          "four extra rows")
    print("common marginal rows", sum(common.values()), "joint extensions", dict(witnesses))


def all_triples():
    """Compare every pair of standardized triples by exact matching of refinements."""
    n = 31
    squares = {i*i % n for i in range(1, n)}
    check(squares.isdisjoint({-x % n for x in squares}), "two multiplier cosets")
    rows = [sum(1 << ((j+i) % n) for j in squares) for i in range(n)]

    def children(parts, i):
        return tuple(t for v in parts for t in (v & rows[i], v & ~rows[i]))

    def counts(parts, i):
        return tuple((v & rows[i]).bit_count() for v in parts)

    def profile(t):
        parts = ((1 << n)-1,)
        for i in t:
            parts = children(parts, i)
        return tuple(v.bit_count() for v in parts), tuple(filter(None, parts))

    def depth(a, b, left, right):
        best = 0
        allowed = {}
        for j in right:
            allowed.setdefault(counts(b, j), []).append(j)
        for k, i in enumerate(left):
            for j in allowed.get(counts(a, i), ()):
                u = tuple(filter(None, children(a, i)))
                v = tuple(filter(None, children(b, j)))
                best = max(best, 1+depth(u, v, left[k+1:], right-{j}))
        return best

    data = {(0, u, v): profile((0, u, v))
            for u in (1, 30) for v in range(n) if v not in (0, u)}
    stats = Counter()
    for p, q in combinations(data, 2):
        h, a = data[p]
        g, b = data[q]
        if h == g:
            left = [i for i in range(n) if i not in p]
            stats[depth(a, b, left, set(range(n))-set(q))] += 1
    check(stats == Counter({2: 357, 3: 138, 4: 86}), "all panel depths")
    print("maximum extra rows for equal-histogram pairs", dict(stats))


if __name__ == "__main__":
    walsh_panel()
    hidden_orders()
    all_triples()
