"""Exact cubic residuals, PSD envelopes and least squares on irregular Walsh erasures."""

from fractions import Fraction as Q

d = 512
E = [(1, 1), (1, 6), (3, 1), (4, 5), (11, 5), (11, 9), (2, 3)]
n = len(E)
N = range(n)
B = [[1 - 2 * ((i & j).bit_count() % 2) for j in range(d)] for i in range(d)]
A = [row[:] for row in B]
y = [B[i][j] for i, j in E]
for i, j in E:
    A[i][j] = 0
miss = {ij: k for k, ij in enumerate(E)}


def v(x, i, j):
    return x[miss[i, j]] if (i, j) in miss else 0


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sq(a):
    return dot(a, a)


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def mv(M, a):
    return [dot(row, a) for row in M]


def av(M, a):
    return [dot(map(abs, row), a) for row in M]


def clip(x):
    return [max(-1, min(1, v)) for v in x]


def f(x):
    return [
        sum(
            x[h] * (A[p][q] + v(x, p, q)) * x[idx] * Q(1, d)
            for h, (u, q) in enumerate(E)
            if i == u
            for idx, (p, z) in enumerate(E)
            if j == z
        )
        for i, j in E
    ]


def gauss(m, b):
    a = [list(r) + [v] for r, v in zip(m, b)]
    for k in N:
        pivot = a[k][k]
        assert pivot > 0
        a[k] = [x / pivot for x in a[k]]
        for i in N:
            if i != k:
                a[i] = sub(a[i], [a[i][k] * v for v in a[k]])
    return [r[-1] for r in a]


b = [Q(-sum(dot(A[i], A[p]) * A[p][j] for p in range(d)), d) for i, j in E]
phi = [[Q(-A[i][q] * A[p][j], d) for p, q in E] for i, j in E]
g = [[(k == idx) - phi[k][idx] for idx in N] for k in N]
assert sub(mv(g, y), b) == f(y)
L = [[Q(0) for idx in N] for k in N]
for k, (i, j) in enumerate(E):
    for h, (u, q) in enumerate(E):
        if u != i:
            continue
        for idx, (p, z) in enumerate(E):
            if z != j:
                continue
            L[k][h] += Q(1, d)
            L[k][idx] += Q(1, d)
            if (p, q) in miss:
                L[k][miss[p, q]] += Q(1, d)
t = (2 * n - 1).bit_length()
delta = Q(3, 100)
j, h = delta / (1 - delta), delta ** (t + 1)
assert max(map(sum, L)) <= delta and max(map(sum, zip(*L))) <= delta
trace = sum(map(sq, phi))
assert trace < Q(1, 100) and 2 * j * j * trace + 2 * h * h < Q(1, 100)
# For each block the full quadratics have norm <= 1/100. As |w-1|<=1,
# the signed difference is bounded above and below by the full form.
count = 0
for x in [[Q(0)] * n, [Q(2 * k - n, n) for k in N], [-s for s in y], y]:
    D = sub(y, x)
    u = x
    z = mv(phi, D)
    tot = [0] * n
    r = [v * v for v in D]
    for _ in range(t):
        u = clip(add(add(b, mv(phi, x)), f(u)))
        tot = mv(L, add(tot, [v * v for v in z]))
        r = mv(L, r)
    r = mv(L, r)
    a = add(b, f(u))
    e = sub(mv(g, y), a)
    assert e == sub(f(y), f(u))
    assert all(v * v <= 2 * j * s + 2 * h * idx for v, s, idx in zip(e, tot, r))
    for w in [[0] * n, [2 * (i % 2) for i in N], [2 * (1 - i % 2) for i in N], [1] * n]:
        matrix = [
            [sum(g[k][i] * g[k][idx] + w[k] * phi[k][i] * phi[k][idx] for k in N) for idx in N]
            for i in N
        ]
        rhs = [sum(g[k][i] * a[k] + w[k] * phi[k][i] * (y[k] - a[k]) for k in N) for i in N]
        V = gauss(matrix, rhs)
        assert 49 * sq(sub(y, V)) <= 3 * sq(D)
        assert all((u > 0) == (b > 0) and u != 0 for u, b in zip(V, y))
        count += 1
print("d", d, "E", E, "phi squared trace", trace, "tests", count, "ok")
