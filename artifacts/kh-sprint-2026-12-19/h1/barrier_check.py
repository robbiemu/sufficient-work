"""Small noncommuting barrier updates with singular sum. All arithmetic is rational."""

from fractions import Fraction as F
from math import ceil

r = range(3)


def mat(fn):
    return [[F(fn(i, j)) for j in r] for i in r]


IDENTITY = mat(lambda i, j: i == j)
ZERO = mat(lambda i, j: 0)


def mul(a, b, *c):
    ab = mat(lambda i, j: sum(a[i][k] * b[k][j] for k in r))
    return mul(ab, *c) if c else ab


def scale(t, a):
    return mat(lambda i, j: t * a[i][j])


def add(a, b):
    return mat(lambda i, j: a[i][j] + b[i][j])


def sub(a, b):
    return add(a, scale(-1, b))


def tr(a):
    return sum(a[i][i] for i in r)


def invpd(a):
    assert a == mat(lambda i, j: a[j][i])
    m = [x + y for x, y in zip(a, IDENTITY)]
    for k in r:
        p = m[k][k]
        assert p > 0
        m[k] = [v / p for v in m[k]]
        for i in r:
            if i != k:
                m[i] = [v - m[i][k] * w for v, w in zip(m[i], m[k])]
    out = [row[3:] for row in m]
    assert mul(a, out) == IDENTITY
    return out


Q = sub(IDENTITY, mat(lambda i, j: F(2, 3)))
assert mul(Q, Q) == IDENTITY


def check(scale0):
    M = [
        scale(scale0, mul(Q, m, Q))
        for m in ([[2, 0, 0], [0, 1, 0], [0, 0, 0]], [[2, 1, 0], [1, 1, 0], [0, 0, 0]])
    ]
    H = add(*M)
    assert mul(*M) != mul(*M[::-1])
    assert all(sum(H[i][k] * Q[k][2] for k in r) == 0 for i in r)
    eps = F(1, 100)
    eta = eps / 32
    c = eta / 4
    W = tr(H)
    T = ceil(2 * W / (c * eps))
    assert T == ceil(256 * W / (eps * eps))
    invpd(sub(scale(16, IDENTITY), H))
    U = scale(W / c, IDENTITY)
    L = scale(-W / c, IDENTITY)
    A = ZERO

    def pot(G):
        return tr(mul(H, G))

    def num(G, m):
        return tr(mul(H, G, m, G))

    def gap():
        return pot(invpd(sub(U, A))), pot(invpd(sub(A, L)))

    assert gap() == (c, c)
    chosen = []
    for k in range(min(T, 3)):
        pu, pl = gap()
        if k > 0:
            assert mul(H, A) != mul(A, H)
        U = add(U, scale(1 + eta, H))
        L = add(L, scale(1 - eta, H))
        Gu = invpd(sub(U, A))
        Gl = invpd(sub(A, L))
        du = pu - pot(Gu)
        dl = pot(Gl) - pl
        assert du > 0 and dl > 0
        u = [tr(mul(m, Gu)) + num(Gu, m) / du for m in M]
        lower = [num(Gl, m) / dl - tr(mul(m, Gl)) for m in M]
        assert sum(u) <= c + 1 / (1 + eta) < 1 / (1 - eta) - c / (1 - (1 - eta) * c) <= sum(lower)
        i = next(i for i in (0, 1) if u[i] < lower[i])
        chosen.append(i + 1)
        w = 2 / (u[i] + lower[i])
        m = M[i]
        A = add(A, scale(w, m))
        pu1, pl1 = gap()
        assert 0 < pu1 <= pu <= c and 0 < pl1 <= pl <= c
        assert 0 < pu1 - pot(Gu) <= num(Gu, m) / (1 / w - tr(mul(m, Gu))) <= du
        assert pot(Gl) - pl1 >= num(Gl, m) / (1 / w + tr(mul(m, Gl))) >= dl > 0
    if T <= 3:
        err = sub(scale(F(1, T), A), H)
        for s in (-1, 1):
            invpd(add(scale(eps, IDENTITY), scale(s, err)))
    print("scale", scale0, "W", W, "T", T, "chosen", chosen, "full", T <= 3, "ok")


if __name__ == "__main__":
    check(F(1))
    check(F(1, 5120000))
