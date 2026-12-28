"""Exact small checks for multi-cut.md. Run with python3.11 -B multi_cut.py."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial


def trit(value):
    return (value > 0) - (value < 0)


def word_bound(v, d):
    """Normalize at the first nonzero endpoint of the public simplex."""
    assert v >= d + 1
    return 1 + 2 * sum(2**j * comb(v - i - 1, j)
                       for i in range(d + 1) for j in range(d - i + 1))


def certificates(n, d):
    """Search the finite two-round inequality by integer comparisons."""
    support = d * (d + 3) // 2
    best = None
    for m in range(support + 1, n):
        for a in range(support, m):
            triangles = 1 + a * (a + 1) if d == 2 else 2**d * factorial(d) * comb(a + d + 1, d)
            factor = triangles * comb(m, support)
            denom = comb(a, support) * comb(n - a, m - a)
            lo, hi = -1, n - m
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if factor * comb(n - a - mid - 1, m - a) < denom:
                    hi = mid
                else:
                    lo = mid
            u = hi
            ratio = Q(factor * comb(n - a - u - 1, m - a), denom)
            assert ratio < 1
            candidate = (m + u, m, u, a, ratio)
            if best is None or candidate < best:
                best = candidate
    cap, m, u, a, ratio = best
    vertices = comb(m + d + 1, d)
    patterns = word_bound(vertices, d)
    bits = (comb(n, m) * patterns**(n - m) - 1).bit_length()
    direct = n + (n - m) * 2 * vertices
    print(f"n={n} d={d} m={m} a={a} u={u} ratio={ratio} cap={cap} "
          f"vertices<={vertices} indexed_bits={bits} direct_bits={direct}")
    return cap, bits


def star(n, colors):
    """Follow one branch for an illustrative finite coloring of nested copies."""
    point = (Q(1, 4), Q(1, 4))
    scale = Q(1, 16 * (n + 1)**2)
    ids = range(1, n + 1)
    prior = [[] for _ in range(colors)]
    for depth in range(n * colors + 1):
        color = sum(x.numerator + x.denominator for x in (*point, scale)) % colors
        nodes = prior[color]
        if len(nodes) == n:
            break
        nodes.append((point, scale))
        j = len(nodes)
        point = point[0] + j * scale, point[1] + (j * j - 1) * scale
        scale /= 4 * (2 * n + 1) * (n * n + 1)
    assert len(nodes) == n and min(point) > 0 and sum(point) < 1
    for j, (center, size) in enumerate([(point, scale)] + nodes):
        x, y = ((a - b) / size for a, b in zip(point, center))
        margins = [2 * i * x - y - i * i - Q(1, 2) for i in ids]
        assert all(margins) and [i for i, v in zip(ids, margins) if v > 0] == ([j] if j else [])
    print(f"star n={n} colors={colors} depth={depth} common_packet={color} patterns={n + 1}")


# Planar clipping, including a duplicate, a constant, ties and the edge x=0.
ROWS = ((4, 0, -1), (0, 4, -1), (4, 4, -3), (1, -1, 0),
        (2, 0, -1), (0, -2, 1), (8, 0, -2), (0, 0, 0), (-1, 0, 0))
DOMAIN = ((Q(0), Q(0)), (Q(1), Q(0)), (Q(0), Q(1)))


def score(row, p):
    return row[0] * p[0] + row[1] * p[1] + row[2]


def through(p, q):
    return p[1] - q[1], q[0] - p[0], p[0] * q[1] - q[0] * p[1]


def sides(poly):
    return zip(poly, poly[1:] + poly[:1])


def chambers(rows):
    """Full-dimensional closed cells, with counterclockwise vertices."""
    cells = [DOMAIN]
    for row in rows:
        new = []
        for poly in cells:
            values = [score(row, p) for p in poly]
            if min(values) < 0 < max(values):
                pieces = [[], []]
                for p, q in sides(poly):
                    x, y = score(row, p), score(row, q)
                    for j, s in enumerate((-1, 1)):
                        if s * x >= 0:
                            pieces[j].append(p)
                        if x * y < 0:
                            pieces[j].append(tuple((x * v - y * u) / (x - y) for u, v in zip(p, q)))
                new.extend(tuple(part) for part in pieces)
            else:
                new.append(poly)
        cells = new
    return cells


def fans(rows):
    result = []
    for poly in chambers(rows):
        j = poly.index(min(poly))
        p = poly[j:] + poly[:j]
        for i in range(1, len(p) - 1):
            triangle = p[0], p[i], p[i + 1]
            assert score(through(*triangle[:2]), triangle[2]) > 0
            result.append(triangle)
    assert len(result) <= 1 + len(rows) * (len(rows) + 1)
    return tuple(sorted(result))


def ids(mask):
    return [i for i in range(len(ROWS)) if mask & (1 << i)]


def rows_at(mask):
    return [ROWS[i] for i in ids(mask)]


def submasks(mask):
    x = mask
    while True:
        yield x
        if not x:
            return
        x = (x - 1) & mask


def check_support(catalog, bound, label):
    """Try every intermediate deletion, including simultaneous deletions."""
    count = 0
    for mask, simplices in catalog.items():
        if mask.bit_count() > bound:
            for simplex in simplices:
                assert any(all(simplex in catalog[base | tail] for tail in submasks(mask ^ base))
                           for base in submasks(mask) if base.bit_count() == bound)
                count += 1
    print(f"{label} subsets={len(catalog)} support_bound={bound} larger_sample_simplices={count}")


def dictionary(vertices):
    """All planar affine trit vectors via the order of normal projections."""
    rays = {(1, 0), (-1, 0), (0, 1), (0, -1)}
    for p, q in combinations(vertices, 2):
        a, b, _ = through(p, q)
        rays.update(((a, b), (-a, -b)))
    # Axes keep successive rays less than a half turn apart.
    # All pair sums include at least one interior normal for each open arc.
    normals = rays | {(a + c, b + d) for (a, b), (c, d) in combinations(rays, 2)}
    words = {(0,) * len(vertices)}
    for a, b in normals:
        values = [a * x + b * y for x, y in vertices]
        levels = sorted(set(values))
        thresholds = levels + [levels[0] - 1, levels[-1] + 1]
        thresholds += [(x + y) / 2 for x, y in zip(levels, levels[1:])]
        words.update(tuple(trit(x - t) for x in values) for t in thresholds)
    assert len(words) <= word_bound(len(vertices), 2)
    return sorted(words)


def conflict(values):
    return min(values) < 0 < max(values)


def worst(triangles):
    return max(sum(conflict([score(row, p) for p in t]) for row in ROWS) for t in triangles)


def centroid(poly):
    return tuple(sum(coords) / len(poly) for coords in zip(*poly))


def planar():
    n = len(ROWS)
    catalog = {m: fans(rows_at(m)) for m in range(1 << n)}
    check_support(catalog, 5, "planar")
    m = 2
    limit, mask = min((worst(ts), s) for s, ts in catalog.items() if s.bit_count() == m)
    cap = m + limit
    assert cap < n
    triangles = catalog[mask]
    vertices = sorted({p for t in triangles for p in t})
    codes = dictionary(vertices)
    choices = list(combinations(range(n), m))
    base = word_bound(comb(m + 3, 2), 2)
    bits = (len(choices) * base**(n - m) - 1).bit_length()
    packet = choices.index(tuple(ids(mask)))
    for i in range(n):
        if not mask & (1 << i):
            word = tuple(trit(score(ROWS[i], p)) for p in vertices)
            packet = packet * base + codes.index(word)
    assert packet.bit_length() <= bits

    # Decode the sample, then rebuild geometry and dictionary from its rows.
    address, digits = divmod(packet, base**(n - m))
    opened = choices[address]
    rest = sorted(set(range(n)) - set(opened))
    triangles = fans([ROWS[i] for i in opened])
    verts = sorted({p for t in triangles for p in t})
    codes = dictionary(verts)
    stored = {}
    for i in reversed(rest):
        digits, rank = divmod(digits, base)
        stored[i] = dict(zip(verts, codes[rank]))
    assert digits == 0

    # Full-array reads here construct validation inputs and ground truth.
    lines = [through(p, q) for t in triangles for p, q in sides(t)]
    queries = set()
    for poly in chambers(list(ROWS) + lines):
        queries.add(centroid(poly))
        queries.update(poly)
        queries.update(centroid(edge) for edge in sides(poly))
    observed = 0
    for t in queries:
        for triangle in triangles:
            weights = [score(through(p, q), t) for p, q in sides(triangle)]
            if min(weights) >= 0:
                active = [triangle[(j + 2) % 3] for j, w in enumerate(weights) if w > 0]
                break
        else:
            raise AssertionError("triangle cover failed")
        answer = {i: score(ROWS[i], t) > 0 for i in opened}
        second = []
        for i in rest:
            signs = [stored[i][p] for p in active]
            if conflict(signs):
                second.append(i)
            else:
                answer[i] = max(signs) > 0
        assert len(second) <= limit
        observed = max(observed, m + len(second))
        answer.update({i: score(ROWS[i], t) > 0 for i in second})
        assert all(answer[i] == (score(row, t) > 0) for i, row in enumerate(ROWS))
    print(f"planar n={n} sample_ids={list(opened)} triangles={len(triangles)} bits={bits} "
          f"vertex_words={len(codes)} overlay_queries={len(queries)} cap={cap} observed={observed}")


def det(a, b, c):
    return (a[0] * (b[1] * c[2] - c[1] * b[2]) - a[1] * (b[0] * c[2] - c[0] * b[2])
            + a[2] * (b[0] * c[1] - c[0] * b[1]))


def spatial(rows, label):
    """Build 3D chambers from exact vertices and enumerate face flags."""
    n = len(rows)
    public = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (-1, -1, -1, 1)]
    walls = rows + public
    fixed = 15 << n

    def value(row, p):
        return sum(a * x for a, x in zip(row, p)) + row[-1]

    # A vertex survives if any defining triple is present.
    triples = defaultdict(set)
    for indices in combinations(range(n + 4), 3):
        a, b, c = (walls[i] for i in indices)
        denom = det(a, b, c)
        if denom:
            x, y, z, w = zip(a, b, c)
            p = Q(-det(w, y, z), denom), Q(-det(x, w, z), denom), Q(-det(x, y, w), denom)
            if all(value(row, p) >= 0 for row in public):
                triples[p].add(sum(1 << i for i in indices if i < n))
    points = sorted(triples)
    positive = [sum(1 << i for i, row in enumerate(walls) if value(row, p) > 0) for p in points]
    tight = [sum(1 << i for i, row in enumerate(walls) if value(row, p) == 0) for p in points]

    def triangulate(mask):
        cells = defaultdict(set)
        for j, p in enumerate(points):
            if any(not triple & ~mask for triple in triples[p]):
                for signs in submasks(tight[j] & mask):
                    cells[(positive[j] & mask) | signs].add(j)

        def sections(vertices):
            return {frozenset(j for j in vertices if tight[j] & (1 << i))
                    for i in range(n + 4) if (fixed | mask) & (1 << i)}

        result = set()
        for vertices in cells.values():
            faces = sections(vertices)
            if frozenset(vertices) in faces:  # A wall contains the entire cell.
                continue
            first = min(vertices)
            for face in faces:
                if first in face or len(face) < 3:
                    continue
                second = min(face)
                for edge in sections(face):
                    if second not in edge and len(edge) == 2:
                        tetra = tuple(sorted((first, second, *edge)))
                        assert tetra not in result
                        result.add(tetra)
        assert 0 < len(result) <= 48 * comb(mask.bit_count() + 4, 3)
        return result

    catalog = {s: triangulate(s) for s in submasks((1 << n) - 1) if s.bit_count() >= 9}
    check_support(catalog, 9, label)


if __name__ == "__main__":
    assert certificates(64, 2) == (47, 839)
    assert certificates(64, 3) == (59, 1499)
    star(6, 4)
    planar()
    spatial([(4, 0, 0, -1), (0, 4, 0, -1), (0, 0, 4, -1), (4, 4, 4, -3),
             (1, -1, 0, 0), (0, 1, -1, 0), (1, 0, -1, 0), (8, 0, 0, -2),
             (0, 0, -1, 0), (3, 4, 1, -1), (2, 4, 1, -2)], "3D-A")
    spatial([(7, 1, 3, -2), (1, 8, 1, -3), (4, 6, 3, -5), (4, 5, 6, -4),
             (3, 4, 7, -3), (5, 2, -7, -1), (2, 9, 3, -3), (9, 4, -7, -5),
             (4, 1, 3, -2), (5, -1, 8, -2), (1, 1, -3, 0)], "3D-B")
