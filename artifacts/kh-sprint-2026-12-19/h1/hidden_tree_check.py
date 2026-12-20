"""Bitstream replay of hidden-tree.md, using only the Python standard library."""

from collections import Counter
from itertools import combinations, permutations, product
from random import Random


def times(x, y):
    return tuple(a * b for a, b in zip(x, y))


def scale(e, x):
    return tuple(e * a for a in x)


def tr(A):
    return tuple(zip(*A))


def dist(x, y):
    return sum(a != b for a, b in zip(x, y))


def distance(A, B):
    return sum(dist(x, y) for x, y in zip(A, B))


def sub(A, row_ids, J):
    return tuple(tuple(A[i][j] for j in J) for i in row_ids)


def had(A):
    n = len(A)
    return all(2 * dist(A[i], A[j]) == n for i in range(n) for j in range(i))


def negate(x, J):
    return tuple(-a if j in J else a for j, a in enumerate(x))


def nearest(C):
    # Uniqueness follows from minimum distance. Search every possible error
    # pattern row by row, ruling out nonorthogonal partial prefixes early.
    n = len(C)

    def search(rows, left):
        i = len(rows)
        if i == n:
            return rows
        for cost in range(left + 1):
            for J in combinations(range(n), cost):
                x = negate(C[i], J)
                if all(2 * dist(x, y) == n for y in rows):
                    ok = search(rows + (x,), left - cost)
                    if ok is not None:
                        return ok

    B = search((), (n - 1) // 2)
    assert B is not None and 2 * distance(B, C) < n
    return B


def matches(B, b):
    lookup = {scale(e, x): (i, e) for i, x in enumerate(B) for e in (1, -1)}
    pairs = []
    for i, x in enumerate(B):
        info = lookup.get(times(x, b))
        if info is None:
            return None
        j, e = info
        if i < j:
            pairs.append((i, j, e))
    return pairs


def halves(b):
    return [[j for j, e in enumerate(b) if e == v] for v in (1, -1)]


def encode(B, C):
    n = len(B)
    D = distance(B, C)
    if 2 * D < n:
        return "0"
    if n == 1:
        return "1" + str(int(B[0][0] < 0))
    h = n.bit_length() - 1

    def field(x):
        return format(x, "0%db" % h)

    # The encoder finds a witness by finite search, without generator metadata.
    for flip in (0, 1):
        X, Y = (tr(B), tr(C)) if flip else (B, C)
        bad = [dist(x, y) for x, y in zip(X, Y)]
        for p in range(1, n):
            b = times(X[0], X[p])
            pairs = matches(X, b)
            if pairs is None:
                continue
            i, j, e = min(pairs, key=lambda t: bad[t[0]] + bad[t[1]])
            assert n * (bad[i] + bad[j]) <= 2 * D
            b = scale(e, b)
            pairs = matches(X, b)
            message = "1" + str(flip) + field(i) + field(j)
            for pos, idx in enumerate((i, j)):
                for k in range(n):
                    if X[idx][k] != Y[idx][k]:
                        message += "1" + str(pos) + field(k)
            message += "0"
            marked = 0
            for a, c, eps in pairs:
                if 8 * max(bad[a], bad[c]) >= n:
                    marked += 1
                    message += "1" + field(a) + field(c) + str(int(eps < 0))
            assert marked * n <= 8 * D
            select = int(2 * sum(bad[a] for a, _, _ in pairs) > D)
            message += "0" + str(select)
            row_ids = [t[select] for t in pairs]
            assert 2 * sum(bad[i] for i in row_ids) <= D
            children = [encode(sub(X, row_ids, J), sub(Y, row_ids, J)) for J in halves(b)]
            if all(child is not None for child in children):
                return message + "".join(children)


def decode(C, bits, stats):
    n = len(C)
    h = n.bit_length() - 1

    def bit():
        return int(next(bits))

    def field():
        return int("".join(next(bits) for _ in range(h)), 2)

    if not bit():
        stats["stops"] += 1
        return nearest(C)
    if n == 1:
        return ((1 - 2 * bit(),),)
    flip = bit()
    stats["transposed" if flip else "ordinary"] += 1
    Y = tr(C) if flip else C
    i, j = field(), field()
    anchor = [list(Y[i]), list(Y[j])]
    while bit():
        a, idx = bit(), field()
        anchor[a][idx] *= -1
    b = times(*anchor)
    pairs = []
    avail = set(range(n))
    while bit():
        u, v, eps = field(), field(), 1 - 2 * bit()
        pairs.append((u, v, eps))
        avail.remove(u)
        avail.remove(v)
        stats["marked"] += 1
    while avail:
        u = min(avail)
        avail.remove(u)
        options = [
            (v, e) for v in avail for e in (-1, 1) if 4 * dist(times(Y[u], b), scale(e, Y[v])) < n
        ]
        assert len(options) == 1
        v, eps = options[0]
        avail.remove(v)
        pairs.append((u, v, eps))
        stats["inferred"] += 1
    pairs.sort()
    select = bit()
    row_ids = [t[select] for t in pairs]
    X = [[0] * n for _ in range(n)]
    D = 0
    for J in halves(b):
        center = sub(Y, row_ids, J)
        child = decode(center, bits, stats)
        D += distance(child, center)
        for a, i in enumerate(row_ids):
            for idx, j in enumerate(J):
                X[i][j] = child[a][idx]
    for pair in pairs:
        i, j, e = pair[select], pair[1 - select], pair[2]
        X[j] = scale(e, times(X[i], b))
    X = tuple(map(tuple, X))
    assert had(X) and 2 * D <= distance(X, Y)
    return tr(X) if flip else X


def walsh(n):
    return tuple(tuple((-1) ** ((i & j).bit_count() % 2) for j in range(n)) for i in range(n))


def generate(n, rng):
    if n == 1:
        return ((rng.choice((-1, 1)),),)
    X, Y = generate(n // 2, rng), generate(n // 2, rng)
    B = tuple(x + scale(e, y) for x, y in zip(X, Y) for e in (1, -1))
    row_ids, J = rng.sample(range(n), n), rng.sample(range(n), n)
    u, v = rng.choices((-1, 1), k=n), rng.choices((-1, 1), k=n)
    A = tuple(tuple(B[i][j] * u[i] * v[j] for j in J) for i in row_ids)
    return tr(A) if rng.randrange(2) else A


def check(B, C, stats):
    assert had(B)
    message = encode(B, C)
    assert message is not None
    bits = iter(message)
    assert decode(C, bits, stats) == B
    assert next(bits, None) is None
    stats["cases"] += 1


def main():
    rng = Random(791)
    stats = Counter()
    A = walsh(4)
    P = list(permutations(range(4)))
    E = list(product((-1, 1), repeat=4))
    orbit = {
        tuple(tuple(r[i] * c[j] * A[row_ids[i]][J[j]] for j in range(4)) for i in range(4))
        for r, c, row_ids, J in product(E, E, P, P)
    }
    assert len(orbit) == 768
    for B in sorted(orbit):
        check(B, A, stats)
    W = walsh(8)
    C = tuple(negate(x, [0]) if i < 4 else x for i, x in enumerate(W))
    Wprime = tuple(negate(x, [0]) for x in W)
    assert had(Wprime) and distance(W, C) == distance(Wprime, C) == 4
    assert distance(W[:4], C[:4]) == 4 and distance(W[4:], C[4:]) == 0
    check(W, C, stats)
    check(Wprime, C, stats)
    for n, count in ((8, 50), (16, 24), (32, 12), (64, 6)):
        for it in range(count):
            B = generate(n, rng)
            rate = (0.04, 0.12, 0.31, 0.49)[it % 4] if n <= 8 else (0.14, 0.42)[it % 2]
            C = tuple(tuple(a if rng.random() > rate else -a for a in x) for x in B)
            check(B, C, stats)
    print(dict(sorted(stats.items())))


if __name__ == "__main__":
    main()
