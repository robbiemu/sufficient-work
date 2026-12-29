"""Exact Paley panel search for rigidity.md. Python 3.10+, no input files."""

from collections import Counter, defaultdict
from itertools import combinations, permutations


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def paley_rows(n):
    """Integer masks for the core, bit j of row r set iff j-r is a nonzero square."""
    squares = {x*x % n for x in range(1, n)}
    return tuple(sum(1 << ((r+x) % n) for x in squares) for r in range(n))


def triple_counts(rows):
    """Given integer plus masks, return common-plus counts indexed by [i][j][k]."""
    return tuple(tuple(tuple((x & y & z).bit_count() for z in rows) for y in rows)
                 for x in rows)


def split(parts, row):
    return tuple(t for p in parts for t in (p & row, p & ~row))


def profile(labels, rows):
    """Column classes, then the multiset of single-row extensions of a triple."""
    parts = ((1 << len(rows))-1,)
    for i in labels:
        parts = split(parts, rows[i])
    counts = Counter(tuple((p & row).bit_count() for p in parts)
                     for i, row in enumerate(rows) if i not in labels)
    return parts, counts


def candidates(labels, triples):
    """Group unused labels by their three new triple counts."""
    groups = defaultdict(list)
    for i in range(len(triples)):
        if i not in labels:
            key = tuple(triples[x][y][i] for x, y in combinations(labels, 2))
            groups[key].append(i)
    return groups


def match(rows, triples, left, right, p, q, edges, trials, witnesses):
    """Enumerate every triple-compatible extension. Track full compatibility too."""
    by_triples = Counter({0: 1})
    joint = Counter({0: 1})

    def visit(a, b, parts, other, edges):
        depth = len(a)-2  # depth after adding one edge
        by_triples[depth] += len(edges)
        for k, (i, j) in enumerate(edges):
            # Empty parts mark a prior joint failure, which no extension can repair.
            full = parts and all((x & rows[i]).bit_count() == (y & rows[j]).bit_count()
                                 for x, y in zip(parts, other))
            if full:
                joint[depth] += 1
                if depth == 4:
                    witnesses.add((a+(i,), b+(j,)))

            # Edges are sorted. Both (i,j) and (s,t) already match every pair
            # of prefix positions. Only triples involving both new rows remain.
            tail = [(s, t) for s, t in edges[k+1:] if s != i and t != j]
            trials[depth+1] += len(tail)
            for x, y in zip(a, b):
                if not tail:
                    break
                u, v = triples[x][i], triples[y][j]
                tail = [(s, t) for s, t in tail if u[s] == v[t]]
            if tail:
                visit(a+(i,), b+(j,), split(parts, rows[i]) if full else (),
                      split(other, rows[j]) if full else (), tail)

    if edges:
        visit(left, right, p, q, edges)
    return by_triples, joint


def orbit(n, squares, left, right):
    """All representations in the search of a single matching of seven rows."""
    def standardize(panel, order):
        x, y = panel[order[0]], panel[order[1]]
        m = pow(y-x, -1, n)
        if m not in squares:
            m = -m
        return tuple((panel[i]-x)*m % n for i in order)

    matches = set()
    for root in permutations(range(7), 3):
        order = root + tuple(i for i in range(7) if i not in root)
        a, b = sorted(standardize(panel, order) for panel in (left, right))
        if a[:3] != b[:3]:
            u, v = zip(*sorted(zip(a[3:], b[3:])))
            matches.add((a[:3]+u, b[:3]+v))
    return matches


def fixtures(n, squares):
    """Check seven-row seeds by direct column enumeration, without bit masks."""
    def histogram(panel):
        return Counter(tuple((j-r) % n in squares for r in panel) for j in range(n))

    if n == 31:
        seeds = [((0, 1, 3, 6, 16, 19, 23), (0, 1, 4, 6, 21, 13, 23)),
                 ((0, 1, 5, 12, 21, 25, 29), (0, 1, 25, 29, 21, 5, 12))]
    else:
        a = (0, 1, 8, 19, 107, 25, 94)
        b = (0, 1, 8, 107, 19, 94, 25)
        seeds = [(a, b), (tuple(-i % n for i in a), tuple(-i % n for i in b))]
        # Triple counts can agree without a compatible column permutation.
        def intersections(panel, indices):
            return sum(all((j-panel[i]) % n in squares for i in indices) for j in range(n))

        x = (0, 1, 2, 47, 77, 108, 119)
        y = (0, 1, 64, 87, 102, 54, 123)
        check(all(intersections(x, s) == intersections(y, s)
                  for s in combinations(range(7), 3)), "triple-only match")
        check([intersections(z, (0, 1, 3, 5)) for z in (x, y)] == [8, 7], "four-way split")

    cases = set()
    for a, b in seeds:
        check(a[:2] == b[:2] and a != b and len(set(a)) == len(set(b)) == 7,
              "distinct labels, no common affine change")
        check(histogram(a) == histogram(b), "seven-row witness")
        forms = orbit(n, squares, a, b)
        check(cases.isdisjoint(forms), "overlapping witness classes")
        cases.update(forms)
        print("seed", a, b, "standardized matches", len(forms))
    return cases


def replay(n):
    print("core", n)
    squares = {x*x % n for x in range(1, n)}
    check(squares | {-x % n for x in squares} == set(range(1, n)), "cosets")
    expected = fixtures(n, squares)
    rows = paley_rows(n)
    check(all(r.bit_count() == n//2 for r in rows) and
          all((x & y).bit_count() == n//4 for x, y in combinations(rows, 2)), "Gram")
    triples = triple_counts(rows)
    roots = [(0, u, v) for u in (1, n-1) for v in range(n) if v not in (0, u)]
    profiles = {a: profile(a, rows) for a in roots}
    groups = {a: candidates(a, triples) for a in roots}
    trials, witnesses, overlaps = Counter(), set(), []
    counts, maxima = [Counter(), Counter()], [Counter(), Counter()]
    for a, b in combinations(roots, 2):
        if triples[0][a[1]][a[2]] != triples[0][b[1]][b[2]]:
            continue
        p, c = profiles[a]
        q, d = profiles[b]
        check(list(map(int.bit_count, p)) == list(map(int.bit_count, q)), "root classes")
        common = c & d
        edges = sorted((i, j) for key, labels in groups[a].items()
                       for i in labels for j in groups[b].get(key, ()))
        results = match(rows, triples, a, b, p, q, edges, trials, witnesses)
        for total, distribution, result in zip(counts, maxima, results):
            total.update(result)
            distribution[max(result)] += 1
        overlaps.append((sum(common.values()), len(common), a, b, results[1]))
        if (n, a, b) == (31, (0, 1, 3), (0, 1, 4)):
            check((len(common), sum(common.values())) == (14, 16) and
                  results[1] == Counter(dict(enumerate([1, 30, 23, 5, 1]))), "panels.py")

    worst = max(x[0] for x in overlaps)
    print("standardized triples", len(roots), "equal pairs", len(overlaps))
    for size, types, a, b, joint in overlaps:
        if size == worst:
            print("maximum overlap", size, "types", types, a, b, "joint", dict(joint))
    print("trials after first extension", dict(sorted(trials.items())))
    for label, total, distribution in zip(("triples", "joint"), counts, maxima):
        print(label, "by depth", [total[k] for k in range(6)],
              "maxima", dict(sorted(distribution.items())))
    check(worst == (28 if n == 31 else 85), "single-row overlap")
    check(max(counts[0]) == 4, "triple threshold")
    check(witnesses == expected and len(witnesses) == counts[1][4], "all seven-row matches")
    check(maxima[1] == ({2: 357, 3: 138, 4: 86} if n == 31 else
                        {1: 426, 2: 5421, 3: 90, 4: 56}), "joint depths")


if __name__ == "__main__":
    replay(31)
    replay(127)
