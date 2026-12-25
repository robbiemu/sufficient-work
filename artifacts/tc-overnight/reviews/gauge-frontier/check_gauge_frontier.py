"""Small exact cross-checks for gauge-frontier.md, using Python's standard library."""

from fractions import Fraction as F
from itertools import combinations, product


def transports(rows, cols):
    """Enumerate integer matrices with the two margins, retaining zero margins."""
    if len(rows) == 1:
        assert rows[0] == sum(cols)
        yield (cols,)
        return
    for first in product(*(range(c + 1) for c in cols)):
        if sum(first) == rows[0]:
            rest = tuple(c - a for a, c in zip(first, cols))
            for tail in transports(rows[1:], rest):
                yield (first,) + tail


def pairing(table, costs):
    return sum(a * c for row, cost in zip(table, costs) for a, c in zip(row, cost))


def trees(r):
    """Orient every connected set of r-1 distinct edges away from vertex zero."""
    for edges in combinations(combinations(range(r), 2), r - 1):
        seen, rooted = {0}, []
        while len(seen) < r:
            for i, j in edges:
                if (i in seen) != (j in seen):
                    rooted.append((i, j) if i in seen else (j, i))
                    seen.update((i, j))
                    break
            else:
                break
        if len(seen) == r:
            yield rooted


def tree_value(p, g, costs):
    """Use integer masses and costs. Return total cost before dividing by mass."""
    candidates = []
    r = len(g)
    for edges in trees(r):
        for labels in product(range(len(p)), repeat=r - 1):
            s = [0] * r
            for (i, j), u in zip(edges, labels):
                s[j] = s[i] + costs[u][j] - costs[u][i]
            f = [min(x - y for x, y in zip(row, s)) for row in costs]
            candidates.append(sum(x * y for x, y in zip(g + p, s + f)))
    count = 1 if r == 1 else r ** (r - 2) * len(p) ** (r - 1)
    assert len(candidates) == count
    return max(candidates)


def check_trees():
    cases = [
        ((3, 1), (4,), ((2,), (7,))),
        ((3, 0, 1), (2, 2), ((0, 4), (1, 3), (7, 2))),
        ((1, 4, 1), (0, 3, 3), ((8, 5, 4), (9, 8, 3), (6, 1, 3))),
        ((2, 1, 1), (1, 0, 2, 1), ((8, 3, 1, 7), (0, 2, 6, 7), (5, 3, 9, 2))),
        ((1, 0, 3), (0, 2, 2, 0), ((1, 1, 1, 1),) * 3),
    ]
    for p, g, costs in cases:
        exact = min(pairing(t, costs) for t in transports(p, g))
        assert tree_value(p, g, costs) == exact
    print(f"{len(cases)} transport cases matched, including empty margins and ties")


# Independent full-law calculation for the g=l=n1=n2=1 case of many-columns.md.
# The four bits are U1,U2,V1,V2, with means (3,1,1,3)/4.
MARGINS = (3, 1, 1, 3)
ATOMS = tuple(product(range(2), repeat=4))
Z = tuple(product(range(2), repeat=2))


def cost(i, u, t, v):
    # Error in units of 1/256, with A=(3,1)/4 and inputs (1,3)/4.
    return (16 * u * v - MARGINS[i] * MARGINS[2 + t]) ** 2


def losses(law):
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    for j in range(4):
        assert sum(p * a[j] for a, p in law.items()) == F(MARGINS[j], 4)
    return tuple(sum(p * cost(i, a[i], t, a[2 + t])
                     for a, p in law.items() for i in range(2)) for t in range(2))


def solve_support(support):
    """Solve five full-law marginal equations on five atoms by integer elimination."""
    mat = [list(row) + [rhs] for row, rhs in zip(
        zip(*((1,) + atom for atom in support)), (4,) + MARGINS)]
    for j in range(5):
        pivot = next((i for i in range(j, 5) if mat[i][j]), None)
        if pivot is None:
            return None
        mat[j], mat[pivot] = mat[pivot], mat[j]
        for i in range(5):
            if i != j and mat[i][j]:
                mat[i] = [mat[j][j] * a - mat[i][j] * b for a, b in zip(mat[i], mat[j])]
    weights = tuple(F(row[-1], 4 * row[j]) for j, row in enumerate(mat))
    return weights if min(weights) >= 0 else None


def check_frontier():
    vertices = set()
    for count, support in enumerate(combinations(ATOMS, 5), start=1):
        weights = solve_support(support)
        if weights:
            vertices.add(tuple((a, p) for a, p in zip(support, weights) if p))
    direct = {losses(dict(v)) for v in vertices}
    assert (count, len(vertices), len(direct)) == (4368, 42, 30)
    assert {(10, 74), (50, 66)} <= direct
    assert all(x >= 10 and b >= 66 and x + 5 * b >= 380 for x, b in direct)
    print(f"{count} supports, {len(vertices)} vertices, {len(direct)} vertex loss pairs")
    print("lower edge (10,74)/256 to (50,66)/256, supporting multiplier 5")

    # Three exact couplings of V1,V2. Sampled couplings are not a general grid rule.
    slopes = (F(0), F(1, 3), F(2), F(5), F(17, 2), F(100))
    merged, pairs, checks = set(), 0, 0
    for h in (0, 1, 2):
        g = (h, 6 - h, 2 - h, h)
        rows = ((2, 6), (6, 2))
        tables = [list(transports(p, g)) for p in rows]
        costs = [[tuple(tuple(cost(i, u, t, z[t]) for z in Z) for u in range(2))
                  for t in range(2)] for i in range(2)]
        projected = set()
        for a, b in product(*tables):
            law = {(x, y, *z): F(a[x][j] * b[y][j], 8 * g[j])
                   for j, z in enumerate(Z) if g[j] for x, y in Z}
            for j, z in enumerate(Z):
                for u in (0, 1):
                    assert sum(law.get((u, v, *z), 0) for v in (0, 1)) == F(a[u][j], 8)
                    assert sum(law.get((v, u, *z), 0) for v in (0, 1)) == F(b[u][j], 8)
            point = losses(law)
            assert point == tuple(F(pairing(a, costs[0][t]) + pairing(b, costs[1][t]), 8)
                                  for t in range(2))
            projected.add(point)
            pairs += 1
        merged.update(projected)
        for slope in slopes:
            n, d = slope.numerator, slope.denominator
            value = 0
            for i, p in enumerate(rows):
                c = tuple(tuple(d * x + n * y for x, y in zip(a, b))
                          for a, b in zip(*costs[i]))
                best = tree_value(p, g, c)
                assert best == min(pairing(t, c) for t in tables[i])
                value += best
                checks += 1
            assert F(value, 8 * d) == min(x + slope * b for x, b in projected)
        if h == 2:
            # Check both tied extremes, the slack-budget case and vertical separation.
            assert min(projected) == (10, 74)
            edge = sorted((x, b) for x, b in projected if x + 5 * b == 380)
            assert edge[0] == (10, 74) and edge[-1] == (50, 66)
            assert (30, 70) in edge
            assert min(x + 100 * b for x, b in projected) > 100 + 100 * 65
    assert {(10, 74), (30, 70), (50, 66)} <= merged
    for slope in slopes:
        assert min(x + slope * b for x, b in merged) == min(x + slope * b for x, b in direct)
    assert (checks, pairs) == (36, 94)
    print(f"{checks} block/slope tree checks, {pairs} conditional laws, midpoint (30,70)/256")


def sqdist(a, b):
    assert len(a) == len(b)
    return sum((x - y) ** 2 for x, y in zip(a, b))


def book(center, direction, delta, t):
    return [center] + [
        tuple(x + s * t * (y + h * z) for x, y, z in zip(center, direction, delta))
        for s, h in product((-1, 1), repeat=2)]


def nearest(words, source, selector):
    distances = [sqdist(w, source) for w in words]
    return {sqdist(w[selector], words[0][selector])
            for w, d in zip(words, distances) if d == min(distances)}


def check_books():
    image = book((1, 0, 0, 1, 0, 0), (0, 0, 0, 1, 0, -1), (1, 0, 0, 0, 0, 0), F(1, 2))
    k1 = book((1, 0, 0, 1), (0, 0, 1, 1), (1, 0, 0, 0), F(1, 4))
    k2 = book((1, 0), (0, 1), (1, 0), F(1, 4))
    for words, selector in ((image, slice(None, None, 2)), (k1, slice(2)), (k2, slice(1))):
        assert nearest(words, words[0], selector) == {0}
    probes = [m for m in product((-1, 0, 1), repeat=4) if m[0] * m[3] != m[1] * m[2]]
    probes += [(1, 0, 0, F(11, 8)), (1, 0, 0, F(1, 4))]
    kernel, ties = set(), 0
    for a, b, c, d in probes:
        assert nearest(image, (a, b, c, d, c, d), slice(None, None, 2)) == {F(1, 4)}
        x = nearest(k1, (a, b, c, d), slice(2))
        y = nearest(k2, (a + b, c + d), slice(1))
        kernel.update(product(x, y))
        ties += len(x) > 1 or len(y) > 1
    h = F(1, 16)
    assert kernel == {(0, h), (h, 0), (h, h)} and ties == 2
    assert not any(x <= h / 2 and b <= h / 2 for x, b in kernel)
    print(f"{len(probes)} invertible probes, {ties} base ties, image 1/4, joint step 1/16")


def check_scalar():
    total = 0
    for g in (F(1, 100), F(1, 3), F(1, 2), F(2, 3), F(1), F(4, 3), F(17), F(10**6)):
        a, b, c = min(g, 1), min(1 / (3 * g), 1), min(1 / (2 * g), 1)
        for overlap in {a + b - 1, min(a, b)}:
            xy = (1 - a - b + overlap, b - overlap, a - overlap, overlap)
            assert min(xy) >= 0 and sum(xy) == 1 and overlap > 0
            law = {(u, v, w): m * q for (u, v), m in zip(Z, xy)
                   for w, q in enumerate((1 - c, c))}
            d1 = sum(m * (u * v - F(1, 3)) ** 2 for (u, v, w), m in law.items())
            d2 = sum(m * (u * w - F(1, 2)) ** 2 for (u, v, w), m in law.items())
            assert d1 > F(1, 9) and d2 == F(1, 4)
            if g >= 1:
                assert d1 == F(1, 9) + 1 / (9 * g)
            total += 1
    print(f"{total} scalar extremal couplings, D2=1/4 and D1>1/9")


if __name__ == "__main__":
    check_trees()
    check_frontier()
    check_books()
    check_scalar()
