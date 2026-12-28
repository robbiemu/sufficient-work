"""Rational checks for the simplex length bound and both ternary prices."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def gram(rows):
    return [[dot(x, y) for y in rows] for x in rows]


def cost(x):
    return sum(abs(a - b) for a, b in combinations(x, 2))


def steps(n):
    return [[int(i < j) - j * (i == j) for i in range(n)] for j in range(1, n)]


I = range(5)
P = [[Q(5 * (i == j) - 1, 5) for j in I] for i in I]
EDGES = [[(k == i) - (k == j) for k in I] for i, j in combinations(I, 2)]


def cutoff():
    h = steps(4)
    assert all(sum(r) == 0 for r in h)
    assert all(dot(x, y) == 0 for x, y in combinations(h, 2))
    squares = [Q(cost(r)**2, dot(r, r)) for r in h]
    assert squares == [18, Q(50, 3), 12]
    caps = [Q(17, 4), Q(41, 10), Q(7, 2)]
    assert sum(caps) < 12 and all(s < a*a for s, a in zip(squares, caps, strict=True))
    balanced = [[Q(1 if i in (0, j) else -1, 2) for i in range(4)] for j in range(1, 4)]
    assert all(sum(r) == 0 for r in balanced)
    assert gram(balanced) == [[int(i == j) for i in range(3)] for j in range(3)]
    assert sum(map(cost, balanced)) == 12
    print("Four vertices in three coordinates. Step sum below", sum(caps), "and balanced sum 12")


def deletion():
    for n in (4, 5):
        for j in range(1, n):
            v = [int(k < j) - Q(j, n) for k in range(n)]
            assert cost(v)**2 / dot(v, v) == n*j*(n-j) >= n*(n-1)
    for p in (5, 6, 7):
        a = Q(p-2, p)
        assert 1 - a*a == Q(4*(p-1), p*p)
        assert (p-1)*(1-a) == 1+a
    assert 6 * Q(5, 9) == Q(10, 3) < 4
    # A six-row frame from a reflection of the padded inclusion.
    cases = [(Q(4, 5), [3, -3, 3, -3, 0], 10, 24),
             (Q(2, 3), [3, -3, 1, -1, 0], 6, Q(374, 15)),
             (Q(3, 5), [4, -4, 4, -4, 0], 10, Q(128, 5))]
    for a, entries, den, total in cases:
        w = [Q(t, den) for t in entries]
        u = [a] + [-t for t in w]
        rows = [w] + [[P[i][j] - w[i]*w[j]/(1+a) for j in I] for i in I]
        assert gram(list(zip(*rows))) == P and dot(u, u) == 1
        assert [int(i == 0) - dot(r, w) for i, r in enumerate(rows)] == [a*t for t in u]
        assert sum(map(cost, rows)) == total > 20
        if a < Q(2, 3):
            assert min(dot(r, r) for r in rows) > Q(5, 9)
        else:
            for x in EDGES:
                z = [dot(r, x) for r in rows]
                cut = [z[i] - z[0]*u[i]/(1+a) for i in range(1, 6)]
                assert cut == x and sum(map(abs, z)) >= 2
                if z[0] and a > Q(2, 3):
                    assert sum(map(abs, z)) > 2
    print("Six rows. First squared length below, at and above 5/9. Costs", *(c[-1] for c in cases))


def five_rows():
    b2 = Q(4, 5)
    assert Q(5, 16) > Q(11, 20)**2
    assert Q(20-11, 20+11) == Q(9, 31)
    assert 12 > Q(69, 20)**2 and Q(49, 20)**2 > Q(180, 31)
    assert Q(89, 100)**2 < b2 < Q(91, 100)**2
    assert Q(15, 32)*b2**2 == Q(3, 10) > Q(1, 4)
    assert Q(25, 2)*Q(11, 100)**2 == Q(121, 800) < Q(1, 2)
    assert 5*Q(32, 15) < 4**2 and Q(5, 2)*Q(11, 169)*4 == Q(110, 169) < 1
    assert gram(P) == P
    for i, j in product(I, repeat=2):
        assert (dot(P[i], P[j])/b2)**2 == (1 if i == j else Q(1, 16))

    # Reflect all five coordinates. Test a missing index, a bijection and equality.
    cases = [([-2, -2, 0, 1, 2], 4, Q(332, 13)),
             ([2, 2, 2, 2, 1], 5, Q(380, 17)), ([1]*5, 5, Q(20))]
    for h, distinct, total in cases:
        rows = [[P[i][j] - 2*h[i]*dot(h, P[j])/dot(h, h) for j in I] for i in I]
        assert gram(list(zip(*rows))) == P
        m = [Q(0)]*5
        for row in rows:
            norm2 = dot(row, row)
            assert Q(16, 25) < norm2 <= 1
            mags = list(map(abs, row))
            assert mags.count(max(mags)) == 1
            m[mags.index(max(mags))] += norm2
        d = [t-b2 for t in m]
        assert sum(d) == 0 and sum(t > 0 for t in m) == distinct
        error2 = sum((sum(d[k]*P[k][i]*P[k][j]/b2 for k in I))**2
                     for i, j in product(I, repeat=2))
        assert error2 == Q(15, 16)*dot(d, d)
        assert sum(map(cost, rows)) == total >= 20
    print("Five rows. Missing index, bijection and equality. Costs", *(c[-1] for c in cases))


def rigidity():
    for n in range(5, 13):
        assert 20*comb(n, 5) == n*(n-1)*comb(n-2, 3)
    # Test gluing over all six-vertex coefficient lists on three consecutive levels.
    def admissible(r):
        return len(set(r)) == 1 or (max(r)-min(r) == 1 and r.count(min(r)) in (1, len(r)-1))

    for r in product((-1, 0, 1), repeat=6):
        assert all(admissible(s) for s in combinations(r, 5)) == admissible(r)
    solutions = [k for k in product(range(3), repeat=6) if all(i+j == 2 for i, j in combinations(k, 2))]
    assert solutions == [(1,)*6]
    print("Six vertices. All 729 row patterns and 729 multiplicity lists checked")


def rounded_loss(rows):
    loss = Q(0)
    for row in rows:
        for x in row:
            p, y = abs(x), (x > 0) - (x < 0)
            assert p <= 1 and p*y == x
            loss += p*(y-x)**2 + (1-p)*x*x
    return loss


def prices():
    d = list(zip(*EDGES))
    assert gram(d) == [[5*(i == j)-1 for j in I] for i in I]
    a, b = Q(1, 2), Q(1, 128)
    assert a*a + 5*b*b < 1 and (a + 20*b)**2 < 2*a*a and a*a > 90*b*b > 25*b*b
    s = [Q(i, 16) for i in range(1, 11)]
    assert len(set(s)) == 10 and 0 < min(s) < max(s) < 1
    c2 = [[x*(i == j) for j, x in enumerate(s)] for i in range(10)]
    c1 = [[a*(i == j) for j in range(10)] for i in range(10)] + [[b*x for x in r] for r in d]
    assert rounded_loss(c2) == sum(s) - dot(s, s) == Q(495, 256)
    assert rounded_loss(c1) == 10*a + 20*b - sum(dot(r, r) for r in c1) == Q(10875, 4096)
    assert 2*15*(15+10+10) == 1050
    print("Second floor", rounded_loss(c2), "and first loss", rounded_loss(c1), "at 1050 bits")

    # Keep the narrow coordinates unnormalized until taking products.
    wide = [[Q(t, 4) for t in x] for x in EDGES]
    h = steps(5)
    assert all(sum(r) == 0 for r in h) and all(dot(x, y) == 0 for x, y in combinations(h, 2))
    narrow = [[sum(Q(dot(x, r)*dot(y, r), 16*dot(r, r)) for r in h) for y in EDGES] for x in EDGES]
    assert narrow == gram(wide) and Q(5, 16) < 1
    fro2 = sum(narrow[i][i] for i in range(10))
    lower = Q(401, 80) - fro2
    assert rounded_loss(wide) == Q(15, 4) == lower - Q(1, 80)
    assert [2*10*(10+w+10) for w in (5, 4)] == [500, 480]
    print("Equal Grams. Width five loss", rounded_loss(wide), "and width four lower bound", lower,
          "at 500 and 480 bits")


if __name__ == "__main__":
    cutoff()
    deletion()
    five_rows()
    rigidity()
    prices()
