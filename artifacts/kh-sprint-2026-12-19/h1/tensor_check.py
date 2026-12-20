"""Exact finite replay of hidden tensor recovery. Run python3 -B tensor_check.py (3.11+).

Bit one means a minus sign. Only the root read callback accesses raw entries.
Dictionaries and sets stand in for tries. Dense fixture checks are separate.
The switch and one-sided quotients reduce to small Walsh matrices.
Quadratics define all factors here and interpolate the period-free Paley
factor. For a general promise use the factor bound as the degree.
No timing or sign selection claim is tested here.
"""

from collections import Counter
from itertools import combinations
from math import prod
from random import Random


def dot(x, y):
    return (x & y).bit_count() & 1


def basis(values):
    """Indices of a greedy binary basis and reduction in that basis."""
    pivots, chosen = {}, []

    def reduce(x):
        mask = 0
        while x.bit_length() in pivots:
            p, c = pivots[x.bit_length()]
            x ^= p
            mask ^= c
        return x, mask

    for i, value in enumerate(values):
        p, c = reduce(value)
        if p:
            pivots[p.bit_length()] = p, c ^ (1 << len(chosen))
            chosen.append(i)
    return chosen, reduce


def features(points, rank, degree):
    masks = [
        sum(1 << j for j in a)
        for k in range(min(rank, degree) + 1)
        for a in combinations(range(rank), k)
    ]
    return (sum(1 << j for j, m in enumerate(masks) if x & m == m) for x in points)


def sample(points, rank, degree):
    return basis(features(points, rank, degree))[0]


def labels(n, bit, degree, stats):
    """Cache M[:,J] and M[rows_used,:]. A mismatch adds a nonsingular border."""
    rows_used, projected, Y = [], [0] * n, [0] * n
    while True:
        r = len(rows_used)
        pivots, reduce = basis(projected[i] for i in rows_used)
        assert len(pivots) == r
        X = [reduce(x)[1] for x in projected]
        seen = {}
        for i, x in enumerate(X):
            if x in seen:
                test = [seen[x], i]
                break
            seen[x] = i
        else:
            test = sample(X, r, degree)
        for i in test:
            row = [bit(i, j) for j in range(n)]
            j = next((j for j, y in enumerate(Y) if row[j] != dot(X[i], y)), None)
            if j is not None:
                stats["residual" if len(seen) == n else "collision"] += 1
                projected = [x | (bit(a, j) << r) for a, x in enumerate(projected)]
                Y = [y | (b << r) for y, b in zip(Y, row)]
                rows_used.append(i)
                break
        else:
            assert len(seen) == n
            return X, Y, r


def misses(X, r, degree):
    points = set(X)
    T = [X[i] for i in sample(X, r, degree)]
    return {v: sum(x ^ v not in points for x in T) for v in X}


def merge(parts, mask):
    joined = sum(p for p in parts if p & mask)
    parts[:] = [p for p in parts if not p & mask] + [joined]


def split(X, r, bound, degree):
    """Choose pure basis vectors, then join dependent coordinates."""
    X_by_score = sorted(X, key=misses(X, r, 2 * degree).get)
    chosen, reduce = basis(X_by_score)
    coords = [reduce(x)[1] for x in X]
    return [X_by_score[i] for i in chosen], coords, dependencies(coords, r, bound)


def dependencies(coords, r, bound):
    parts = [1 << j for j in range(r)]
    n = len(coords)
    for k in range(2, min(bound, r) + 1):
        if prod(len({x & p for x in coords}) for p in parts) == n:
            break
        for indices in combinations(range(r), k):
            mask = sum(1 << j for j in indices)
            cells = [p & mask for p in parts if p & mask]
            if len(cells) < 2:
                continue
            margins = [Counter(x & c for x in coords) for c in cells]
            counts = Counter(x & mask for x in coords)
            if any(
                count * n ** (len(cells) - 1)
                != prod(m[x & c] for m, c in zip(margins, cells))
                for x, count in counts.items()
            ):
                merge(parts, mask)
    return parts


def layout(base, coords, masks):
    """Mixed radix index in the product, and supports in original coordinates."""
    stride, order, supports = 1, [0] * len(coords), []
    for mask in masks:
        points = sorted({x & mask for x in coords})
        index = {x: i for i, x in enumerate(points)}
        order = [a + stride * index[x & mask] for a, x in zip(order, coords)]
        stride *= len(points)
        vectors = []
        for x in points:
            v = 0
            for j, b in enumerate(base):
                if x >> j & 1:
                    v ^= b
            vectors.append(v)
        supports.append(vectors)
    assert stride == len(coords) and sorted(order) == list(range(stride))
    return order, supports


def tensor(X, Y, r, bound, degree, stats):
    U, A, P = split(X, r, bound, degree)
    V, B, Q = split(Y, r, bound, degree)
    parts = P + [q << r for q in Q]
    for i, u in enumerate(U):
        for j, v in enumerate(V):
            if dot(u, v):
                merge(parts, (1 << i) | (1 << (r + j)))
    rows, left = layout(U, A, [p & ((1 << r) - 1) for p in parts])
    cols, right = layout(V, B, [p >> r for p in parts])
    tables = []
    for L, R in zip(left, right):
        assert 1 < len(L) == len(R) <= bound
        tables.append([[1 - 2 * dot(x, y) for y in R] for x in L])
        stats["dense", len(L)] += 1

    def apply(v, transpose):
        src, dst = (rows, cols) if transpose else (cols, rows)
        w = [0] * len(v)
        for i, j in enumerate(src):
            w[j] = v[i]
        step = 1
        for table in tables:
            mat = list(zip(*table)) if transpose else table
            width = step * len(mat)
            for start in range(0, len(v), width):
                for a in range(start, start + step):
                    block = w[a : a + width : step]
                    w[a : a + width : step] = [
                        sum(x * y for x, y in zip(row, block)) for row in mat
                    ]
            step = width
        return [w[j] for j in dst]

    return apply


def walsh(v):
    w = list(v)
    h = 1
    while h < len(w):
        for j in range(len(w)):
            if not j & h:
                x, y = w[j], w[j + h]
                w[j], w[j + h] = x + y, x - y
        h *= 2
    return w


def period_node(X, Y, K, bound, degree, stats):
    generators = [K[i] for i in basis(K)[0]]
    span = [0]
    for g in generators:
        span += [k ^ g for k in span]
    assert len(span) == len(K)
    lookup = {x: i for i, x in enumerate(X)}
    seen, rows = set(), []
    for x in X:
        if x not in seen:
            orbit = [x ^ k for k in span]
            seen.update(orbit)
            rows.append([lookup[z] for z in orbit])
    cols = [[] for _ in span]
    for j, y in enumerate(Y):
        eta = sum(dot(g, y) << i for i, g in enumerate(generators))
        cols[eta].append(j)
    children = []
    for group in cols:
        assert len(group) == len(rows)

        def child(i, j, group=group):
            return dot(X[rows[i][0]], Y[group[j]])

        children.append(recover(len(group), child, bound, degree, stats))

    def apply(v, transpose):
        src, dst = (rows, cols) if transpose else (cols, rows)
        grid = [[v[j] for j in group] for group in src]
        if transpose:
            grid = zip(*map(walsh, grid))
        grid = [f(block, transpose) for f, block in zip(children, grid)]
        if not transpose:
            grid = map(walsh, zip(*grid))
        out = [0] * len(v)
        for group, block in zip(dst, grid):
            for j, value in zip(group, block):
                out[j] = value
        return out

    return apply


def recover(n, read, bound, degree, stats):
    if n == 1:
        sign = 1 - 2 * read(0, 0)
        return lambda v, transpose=False: [sign * v[0]]
    left = [read(i, 0) for i in range(n)]
    top = [read(0, j) ^ left[0] for j in range(n)]

    def bit(i, j):
        return read(i, j) ^ left[i] ^ top[j]

    X, Y, r = labels(n, bit, degree, stats)
    stats["rank", n, r] += 1
    for flip, A, B in [(False, X, Y), (True, Y, X)]:
        K = [v for v, bad in misses(A, r, degree).items() if not bad]
        if len(K) > 1:
            stats["column" if flip else "row", n, len(K)] += 1
            transform = period_node(A, B, K, bound, degree, stats)
            break
    else:
        flip = False
        transform = tensor(X, Y, r, bound, degree, stats)

    def apply(v, transpose=False):
        src, dst = (left, top) if transpose else (top, left)
        w = transform([x * (1 - 2 * b) for x, b in zip(v, src)], transpose ^ flip)
        return [x * (1 - 2 * b) for x, b in zip(w, dst)]

    return apply


# Dense fixtures and independent validation only.
def product(A, B):
    return [[a ^ b for a in x for b in y] for x in A for y in B]


def verify_factor(A, period_sizes, interpolate=False):
    """Exhaust the factor ambient spaces, never the tensor ambient space."""
    n = len(A)
    for M, periods in zip([A, list(zip(*A))], period_sizes):
        lines = [
            sum(
                (b ^ row[0] ^ c ^ M[0][0]) << j
                for j, (b, c) in enumerate(zip(row, M[0]))
            )
            for row in M
        ]
        assert all(2 * (x ^ y).bit_count() == n for x, y in combinations(lines, 2))
        chosen, reduce = basis(lines)
        r = len(chosen)
        X = {reduce(x)[1] for x in lines}
        assert sum(all(x ^ v in X for x in X) for v in X) == periods
        rows, project = basis(features(X, r, 2))
        if interpolate:
            assert len(rows) == n
        # Exactly the factor points survive all vanishing quadratics.
        for x, feat in enumerate(features(range(1 << r), r, 2)):
            assert (project(feat)[0] == 0) == (x in X)


def check(name, M, bound, seed):
    n = len(M)
    rng = Random(seed)
    rows, cols = rng.sample(range(n), n), rng.sample(range(n), n)
    left = [rng.randrange(2) for _ in rows]
    top = [rng.randrange(2) for _ in cols]
    A = [[M[i][j] ^ left[i] ^ top[j] for j in cols] for i in rows]
    stats = Counter()

    def read(i, j):
        stats["reads"] += 1
        return A[i][j]

    op = recover(n, read, bound, 2, stats)
    reads = stats["reads"]
    for transpose, columns in [(False, zip(*A)), (True, A)]:
        for j, column in enumerate(columns):
            e = [0] * n
            e[j] = 1
            assert op(e, transpose) == [1 - 2 * b for b in column]
    v = [rng.randrange(-100, 101) for _ in rows]
    w = op(v)
    assert w == [sum(x * (1 - 2 * b) for x, b in zip(v, row)) for row in A]
    assert op(w, True) == [n * x for x in v]
    assert stats["reads"] == reads
    print(f"{name} (n={n}) used {reads} raw reads, checked {n * n} entries each way")
    return stats


def main():
    S = [
        [dot(i, j) ^ ((i & 3) == 1 and (j >> 2) == 2) for j in range(16)]
        for i in range(16)
    ]
    residues = {x * x % 11 for x in range(1, 11)}
    P = [
        [int(i * j != 0 and (j - i) % 11 not in residues) for j in range(12)]
        for i in range(12)
    ]
    D = [row.copy() for row in S]
    for rows, cols in [((0, 1, 4, 5), (0, 2, 9, 11)), ((0, 1, 8, 9), (4, 6, 9, 11))]:
        for i in rows:
            for j in cols:
                D[i][j] ^= 1
    verify_factor(S, (4, 4))
    verify_factor(D, (1, 2))
    verify_factor(P, (1, 1), interpolate=True)
    assert check("switch", S, 16, 0)["row", 16, 4] == 1
    assert check("switch squared", product(S, S), 16, 1)["row", 256, 16] == 1
    assert check("Paley squared", product(P, P), 12, 2)["dense", 12] == 2
    assert check("mixed", product(S, P), 16, 3)["dense", 12] == 16
    assert check("one-sided", D, 16, 4)["column", 16, 2] == 1

    # Mis-specifying the degree can lose an entire switched rectangle.
    perm = list(range(16))
    perm[8], perm[12] = 12, 8
    for degree in (1, 2):
        X, Y, r = labels(16, lambda i, j: S[i][perm[j]], degree, Counter())
        errors = {
            (i, perm[j])
            for i, x in enumerate(X)
            for j, y in enumerate(Y)
            if dot(x, y) != S[i][perm[j]]
        }
        rectangle = {(i, j) for i in range(3, 16, 4) for j in range(8, 12)}
        assert (r, errors) == ((4, rectangle) if degree == 1 else (5, set()))

    # A synthetic product for which the score sample is a strict subset.
    # Apply an invertible binary coordinate change and shuffle the points.
    factor = [0, 1, 2, 4, 7]
    original = [x | (y << 3) | (z << 6) for x in factor for y in factor for z in factor]
    points = [x ^ (x >> 1) for x in original]
    Random(5).shuffle(points)
    pure = {x << k for x in factor for k in (0, 3, 6)}
    assert len(sample(points, 9, 4)) == 115 < len(points)
    chosen, _, parts = split(points, 9, 5, 2)
    assert set(chosen) <= {x ^ (x >> 1) for x in pure}
    assert [p.bit_count() for p in parts] == [3, 3, 3]

    # A nonlinear graph with independent pairs requires higher-order merges.
    graph = [x | ((((x & 3) == 3) ^ dot(x, 12)) << 4) for x in range(16)]
    assert len(dependencies(graph, 5, 2)) == 5
    assert dependencies(graph, 5, 5) == [31]
    print("degree regression, 115/125 score sample and dependency checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks")
    main()
