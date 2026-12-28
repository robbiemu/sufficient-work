"""Check the two counting arguments and cap constructions over rationals."""
from fractions import Fraction as F
from itertools import product


def check(p, h, q):
    Q = 2 * q + 1
    a = [4 * Q ** i for i in range(p - 1)]
    b = [q * Q ** i for i in range(h - 1)]
    z = list(range(1, q + 1))
    c = 2 * b[-1]
    states = [(0, b[0], 0), (1, c, 0), *product(a, b, z)]
    n = len(states)
    assert n == 2 + (p-1) * (h-1) * q
    assert len({x * t for x, y, t in states[1:]}) == (p-1) * q + 1
    assert min(x * y for x, y, t in states[1:]) >= 2
    intervals = sorted((F(8 * y-1, 8 * t+1), F(8 * y+1, 8 * t-1))
                       for y, t in product(b, z))
    assert all(hi < lo for (_, hi), (lo, _) in zip(intervals, intervals[1:]))
    assert intervals[-1][1] < 2 * c - 1
    assert len(intervals) == (h-1) * q
    A0 = max(c, a[-1] * b[-1], a[-1] * q)
    if (p, h, q) == (2, 2, 2):
        A0 = 16
    for j in range(3):
        A = A0 * (2**j)
        U = {x: F(A * x, a[-1]) for x in a}
        U[0] = U[1] = F(c, A)
        V = {y: F(a[-1] * y, A) for y in b}
        V[c] = F(A)
        W = {t: F(a[-1] * t, A) for t in z}
        W[0] = W[1]
        for book, count in zip((U, V, W), (p, h, q)):
            assert len(set(book.values())) <= count and max(map(abs, book.values())) <= A
        L = (sum((U[x] * V[y]-x * y)**2 for x, y, t in states) / n,
             sum((U[x] * W[t]-x * t)**2 for x, y, t in states) / n)
        assert L == (F((c*a[-1]*b[0])**2, n*A**4), F(2*(c*a[-1])**2, n*A**4))
        if j:
            assert tuple(16*x for x in L) == prev
        if (p, h, q, j) == (2, 2, 2, 0):
            assert L == (F(1, 256), F(1, 512))
            print("one bit each", A, *L)
        prev = L
    return n


tests = [check(*args) for args in product(range(2, 7), range(2, 7), range(1, 10))]
print(len(tests), "alphabet triples,", sum(tests), "states, three cap scales each")
