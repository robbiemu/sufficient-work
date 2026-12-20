"""Exact checks for the shared 64 by 64 degree-three example."""

from fractions import Fraction as F
from itertools import combinations

from joint_gram_check import finite_moments, walsh


def shapes(prefix=(0,)):
    if len(prefix) == 5:
        yield prefix
        return
    for i in range(max(prefix) + 2):
        yield from shapes((*prefix, i))


def positivity():
    maximum = checked = 0
    for rows in shapes():
        for cols in shapes():
            edges = set(zip(rows, cols))
            if len(edges) < 5:
                continue
            checked += 1
            corners = sum(
                len({i for i, j in triple}) == len({j for i, j in triple}) == 2
                for triple in combinations(edges, 3)
            )
            maximum = max(maximum, corners)
    assert maximum == 6
    loss = F(20, 124) + 4 * maximum * F(31, 1000) + F(80, 124 * 61)
    assert loss < 1
    print("patterns", checked, "corner triples", maximum, "density at least", 1 - loss)


def demands():
    # m = 2M. Scale W by C, and the demands by 2C.
    ids = range(64)
    c = 4 * 61 * 62
    s = [walsh(j >> 3, j & 7) for j in ids]
    m = [
        [2 * walsh(i, j) if i == j else s[j] if not i else 0 for j in ids] for i in ids
    ]
    rows = [[j for j in ids if m[i][j]] for i in ids]
    cols = [[i for i in ids if m[i][j]] for j in ids]
    wc = [[-61 * sum(m[a][k] * m[b][k] for k in ids) for b in ids] for a in ids]
    wr = [
        [
            -(61 if 0 in (a, b) else 62) * sum(m[k][a] * m[k][b] for k in ids)
            for b in ids
        ]
        for a in ids
    ]
    assert (
        max(abs(w[a][b]) for w in (wc, wr) for a in ids for b in ids if a != b)
        == c // 124
    )

    def column(a, b, j):
        return 0 if j in (a, b) else wc[a][b]

    def row(a, b, i):
        return 0 if i in (0, a, b) else wr[a][b]

    worst = checked = 0
    delta = F(1, 4) + F(3, 124)
    for u in ids:
        for v in ids:
            free = [i for i in ids if i not in (u, v)]
            n = len(free)
            r = [
                -m[u][v] * (4 - m[i][v] ** 2) * (c // 4)
                + m[i][v] * column(u, i, v)
                - sum(m[u][j] * row(j, v, i) for j in rows[u] if j != v)
                for i in free
            ]
            b = [
                -m[u][v] * (4 - m[u][j] ** 2) * (c // 4)
                + m[u][j] * row(j, v, u)
                - sum(m[i][v] * column(i, u, j) for i in cols[v] if i != u)
                for j in free
            ]
            total = sum(r)
            assert sum(b) == total
            checked += 1
            worst = max(worst, max(abs(x + m[u][v] * c) for x in r + b))
            # x_ij = (alpha_i + beta_j) / [n(n-1)(n-2)], still scaled by 2C.
            alpha = [(n - 1) * ((n - 1) * x + y) - n * total for x, y in zip(r, b)]
            beta = [(n - 1) * ((n - 1) * y + x) for x, y in zip(r, b)]
            sa, sb = sum(alpha), sum(beta)
            den = n * (n - 1) * (n - 2)
            for a, z, x, y in zip(alpha, beta, r, b):
                assert (n - 1) * a + sb - z == x * den
                assert (n - 1) * z + sa - a == y * den
    assert F(worst, 2 * c) <= delta
    for n in (62, 63):
        cap = F(1, n - 1) + delta * (2 + F(n, n - 1)) / (n - 2)
        assert cap < F(31, 1000)
    print("balanced transports", checked, "worst departure", F(worst, 2 * c))


if __name__ == "__main__":
    finite_moments()
    demands()
    positivity()
