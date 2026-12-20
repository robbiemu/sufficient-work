"""Small deterministic common-list replay for crt.md."""

from math import prod
from random import Random


def primes(a):
    limit = 2
    while True:
        marked = [False] * (limit + 1)
        found = []
        for p in range(2, limit + 1):
            if not marked[p]:
                found.append(p)
                if len(found) == a:
                    return found
                for i in range(2 * p, limit + 1, p):
                    marked[i] = True
        limit *= 2


def divide(x, y):
    assert x >= 0 and y > 0
    steps = []
    unit = 1
    while y <= x:
        steps.append((y, unit))
        y *= 2
        unit *= 2
    q = 0
    for value, step in reversed(steps):
        if value <= x:
            x -= value
            q += step
    return q, x


def residue(x, q):
    r = divide(abs(x), q)[1]
    return q - r if x < 0 and r else r


def inverse(w, q):
    r, s, u, v = q, w, 0, 1
    while s:
        quotient, rem = divide(r, s)
        r, s, u, v = s, rem, v, u - quotient * v
        assert r * abs(v) + s * abs(u) == q
    assert r == 1
    return residue(u, q)


def setup(a, bound):
    moduli = []
    for p in primes(a):
        q = p
        while q <= 2 * bound:
            q *= p
        moduli.append(q)

    nodes = [(q, ()) for q in moduli]
    while len(nodes) > 1:
        parents = []
        for i in range(0, len(nodes), 2):
            if i + 1 == len(nodes):
                parents.append(nodes[i])
            else:
                left, right = nodes[i : i + 2]
                parents.append((left[0] * right[0], (left, right)))
        nodes = parents
    root = nodes[0]
    basis = []

    def prepare(node, c, w):
        N, children = node
        if not children:
            basis.append(c * inverse(w, N))
            return
        left, right = children
        prepare(left, c * right[0], residue(w * right[0], left[0]))
        prepare(right, c * left[0], residue(w * left[0], right[0]))

    def decode(value):
        out = []

        def visit(node, r):
            q, children = node
            if not children:
                out.append(r if 2 * r <= q else r - q)
            for child in children:
                visit(child, residue(r, child[0]))

        visit(root, residue(value, root[0]))
        return out

    prepare(root, 1, 1)
    return moduli, basis, decode


def evaluate(terms, lists):
    return sum(prod(sum(terms[j] * e for j, e in sub) for sub in row) for row in lists)


def trial(X, P, J, lists):
    d, n, k = len(P[0]), len(lists), len(lists[0])
    bound = n * (2 * d * J) ** k
    for C, D in ((X, P), (P, X)):
        a, b = len(C[0]), len(D[0])
        moduli, basis, decode = setup(a, bound)
        Q = prod(moduli)
        assert all(0 < x < Q for x in basis)
        for i, x in enumerate(basis):
            # Independent reference check only.
            assert all(x % q == int(i == j) for j, q in enumerate(moduli))
        codes = [[sum(e * row[j] for e, row in zip(basis, M)) for j in range(d)] for M in C]
        if C is P:
            # Dense reference for a single real transpose product.
            transposed = [sum(x * e for x, e in zip(col, basis)) for col in zip(*P[1])]
            assert codes == [[sum(basis)] * d, transposed]
        for u in range(b):
            terms = [sum(codes[i][j] * D[i][u][j] for i in (0, 1)) for j in range(d)]
            value = evaluate(terms, lists)
            assert abs(value) <= bound * (a * Q) ** k
            answers = decode(value)
            for t, answer in enumerate(answers):
                direct = [sum(C[i][t][j] * D[i][u][j] for i in (0, 1)) for j in range(d)]
                assert answer == evaluate(direct, lists)
    return len(X[0]) * d


def main():
    moduli, basis, decode = setup(2, 16)
    assert moduli == [64, 81] and basis == [3969, 1216]
    assert decode(5185 * 2753) == [1, -1]
    assert decode(-5185 * 2753) == [-1, 1]
    X = [[[0, 0], [0, 0]], [[1, 1], [-1, 1]]]
    P = [[[1, 1], [1, 1]], [[1, 1], [1, -1]]]
    cells = trial(X, P, 1, [[[(0, 1)], [(1, 1)]]])
    X, P = [[[1], [-1]]] * 2, [[[1]]] * 2
    pos, neg = [(0, 1)], [(0, -1)]
    cells += trial(X, P, 1, [[pos]])
    cells += trial(X, P, 1, [[pos] * 5])
    cells += trial(X, P, 1, [[pos] * 3, [pos, neg, pos]])
    assert setup(1, 2)[0] == [8]
    rng = Random(91201)
    cases = [(1, 5, 2), (2, 3, 4), (3, 5, 3), (3, 1, 2), (1, 3, 1)]
    for m, d, k in cases:
        X = [[[rng.randint(-3, 3) for _ in range(d)] for _ in range(2 * m)] for _ in (0, 1)]
        P = [
            [[1] * d for _ in range(d)],
            [[rng.choice((-1, 1)) for _ in range(d)] for _ in range(d)],
        ]
        lists = [
            [[(j, rng.choice((-1, 1))) for j in range(d) if rng.randrange(3)] for _ in range(k)]
            for _ in range(2 * d)
        ]
        cells += trial(X, P, 3, lists)
    print("cases", 4 + len(cases), "output cells", cells, "both axis orders")


if __name__ == "__main__":
    main()
