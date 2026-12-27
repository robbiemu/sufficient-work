"""Decode complete pairs, independently reducing masses to square-free radicals."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, floor, gcd, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "axes/hyperplane"))
from law import rounds, states

if not __debug__:
    raise RuntimeError("assertions required")


@cache
def split(q):
    """sqrt(q) = c sqrt(d) with square-free integer d, by trial division."""
    assert q > 0
    a = q.numerator * q.denominator
    b = 1
    j = 2
    while j * j <= a:
        while a % (j * j) == 0:
            a //= j * j
            b *= j
        j += 1
    return a, F(b, q.denominator)


def scalar(v):
    return {1: F(v)} if v else {}


def add(p, q, scale=1):
    for d, c in q.items():
        p[d] = p.get(d, 0) + scale * c
        if p[d] == 0:
            del p[d]


def times(p, q):
    out = {}
    for d, a in p.items():
        for e, b in q.items():
            g = gcd(d, e)
            add(out, {d * e // (g * g): a * b * g})
    return out


def reduced(m):
    out = {}
    for q, a in m.v.items():
        d, c = split(q)
        add(out, {d: a * c})
    return out


def positive(p):
    # One-sided lower endpoint in units of 2^-256. Fail on ambiguity.
    return sum(c * (isqrt(d << 512) + int(c < 0 and d != 1))
               for d, c in p.items()) > 0


def tr(A):
    return tuple(zip(*A, strict=True))


def mul(A, B):
    cols = tr(B)
    return tuple(tuple(sum(a*b for a, b in zip(row, col, strict=True))
                       for col in cols) for row in A)


def rank(A):
    pivots = {}
    for row in A:
        v = list(map(F, row))
        for i, t in enumerate(v):
            if t and i in pivots:
                v[:] = [a - t*b for a, b in zip(v, pivots[i])]
            elif t:
                pivots[i] = [a/t for a in v]
                break
    return len(pivots)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def flat(A):
    return tuple(v for row in A for v in row)


def quantiles(A):
    cuts = sorted({abs(t) for t in flat(A)} | {0, 1})
    for a, b in zip(cuts, cuts[1:]):
        yield (tuple(tuple(int(t > a) - int(t < -a) for t in row) for row in A),
               scalar(b-a))


def verify(name, X, Y, first, atoms, excess=(0, 0), exception=None):
    T = mul(X, Y)
    m, k, n = len(X), len(Y), len(Y[0])
    if exception is not None:
        i, j = exception
        assert T[i][j] == 0
        exception = m*k + k*n + i*n + j
    targets = flat(X + Y + T)
    assert max(map(abs, targets)) <= 1
    ranges = [(floor(t), ceil(t)) for t in targets]
    means = [{} for _ in targets]
    squares = [{}, {}]
    total = {}
    count = 0
    for U, V, mass in atoms:
        count += 1
        assert positive(mass)
        add(total, mass)
        Z = mul(U, V)
        assert len(U) == m and len(V) == k and len(Z[0]) == n
        for j, (v, (lo, hi), mean) in enumerate(zip(flat(U + V + Z), ranges, means, strict=True)):
            assert type(v) is int and -1 <= v <= 1
            assert lo <= v <= hi or (j == exception and lo == hi == 0)
            if v:
                add(mean, mass, v)
        for h, cols in enumerate((tr(Z)[:first], tr(Z)[first:])):
            add(squares[h], mass, sum(v*v for v in flat(cols)))
    assert total == scalar(1) and means == [scalar(t) for t in targets]
    losses = []
    for h, cols in enumerate((tr(T)[:first], tr(T)[first:])):
        assert squares[h] == scalar(sum(map(abs, flat(cols))) + excess[h])
        losses.append(squares[h].get(1, 0) - sum(v*v for v in flat(cols)))
    print(name, "rank", rank(T), "bits", 2*k*(m+n), "atoms", count,
          "losses", *losses)
    return tuple(losses)


def core(x, Y):
    raw = rounds(x, tr(Y))
    atoms = [(u, tr(V), reduced(m)) for u, V, m in raw]
    by_state = defaultdict(dict)
    counts = defaultdict(int)
    for u, V, p in atoms:
        assert positive(p)
        counts[u] += 1
        add(by_state[u], p)
    assert max(counts.values()) <= 1 + 2 * len(x) * len(Y[0])
    for J in product((0, 1), repeat=len(x)):
        hit = {}
        for u, mass in by_state.items():
            if any(a*b for a, b in zip(J, u)):
                add(hit, mass)
        a = [F(t) for t, j in zip(x, J) if j]
        if any(abs(t) == 1 for t in a):
            assert hit == scalar(1)
        else:
            s = sum((t*t/(1-t*t) for t in a), F(0))
            assert times(hit, hit) == scalar(s/(1+s))
    return atoms


def simplex():
    edges = tuple(combinations(range(5), 2))
    D = tuple(tuple(int(i == a) - int(i == b) for a, b in edges) for i in range(5))
    assert mul(D, tr(D)) == tuple(tuple(5*v-1 for v in row) for row in eye(5))
    top = tuple(tuple(F(t, 2) for t in row) + tuple(F((i+1)*t, 16) for t in row)
                for i, row in enumerate(eye(10)))
    C = top + tuple(tuple(F(t, 128) for t in row) + (0,)*10 for row in D)
    A = eye(14) + ((0,)*10 + (-1,)*4,)
    B = C[:-1]
    assert rank(C) == 14 and mul(A, B) == C
    identity = verify("simplex", A, B, 10, ((A, V, w) for V, w in quantiles(B)))
    assert identity == (F(10875, 4096), F(495, 256))

    L = ((F(4, 5),) + (0,)*13 + (F(-3, 5),),) + eye(15)[1:14] + (
        (F(3, 5),) + (0,)*13 + (F(4, 5),),)
    assert mul(tr(L), L) == eye(15)
    T = mul(L, C)
    P = (0, 14, 10, 11, 12) + tuple(range(1, 10))
    normal = flat(mul(L, tr(((0,)*10 + (1,)*5,))))
    x = tuple(-F(normal[i], normal[13]) for i in P)
    assert x == (F(3, 5), F(-4, 5), -1, -1, -1) + (0,)*9
    X = tuple(x if i == 13 else eye(14)[P.index(i)] for i in range(15))
    Y = tuple(T[i] for i in P)
    LA = mul(L, A)
    Q = tuple(LA[i] for i in P)
    assert rank(Q) == 14 and mul(X, Q) == LA and mul(Q, B) == Y and mul(X, Y) == T
    draws = core(x[:5], Y[:5])
    assert len(draws) == 12

    def complete():
        for u, V, p in draws:
            U = X[:13] + (u + (0,)*9,) + X[14:]
            for W, q in quantiles(Y[5:]):
                yield U, V + W, times(p, q)
    price = verify("rotated simplex", X, Y, 10, complete())
    assert price == (identity[0] + F(17, 80), identity[1] + F(1, 40))


def blocks():
    # Two hyperplanes, one full coordinate, two zero rows.
    x = (F(-1, 3), F(2, 3))
    z = (F(1, 2), F(-1, 4))
    E = eye(8)
    X = (E[0], E[1], x + (0,)*6, E[2], E[3], (0, 0) + z + (0,)*4, E[4],
         (0,)*5 + (F(3, 5), 0, 0), (0,)*5 + (F(4, 5), 0, 0))
    Y = tuple(tuple(F(t+1, 16) for t in row) + (F(3, 16),) for row in eye(5))
    Y += ((0,)*6, (F(1, 3),)*5 + (F(-2, 3),), (0,)*6)
    assert mul(Y, tr((Y[6],))) == tr((E[6],))
    T = mul(X, Y)
    assert sum(t*t for t in flat(T)) < 1
    # Recover both centers simultaneously from a rectangular supplied pair.
    Q = tuple(tuple(int(i == j) + 2*int(i+1 == j) for j in range(8)) for i in range(8))
    G = tuple(tuple((-2)**(j-i) if j >= i else 0 for j in range(8)) for i in range(8))
    L = eye(9)[4:] + eye(9)[:4]
    R = ((F(3, 5), F(-4, 5)) + (0,)*4, (F(4, 5), F(3, 5)) + (0,)*4) + eye(6)[:1:-1]
    assert mul(L, tr(L)) == eye(9) and mul(R, tr(R)) == eye(6)
    A, B = mul(tr(L), mul(X, Q)), mul(mul(G, Y), R)
    assert (rank(A), rank(B), rank(T)) == (6, 6, 5)
    assert mul(mul(L, mul(A, B)), tr(R)) == T and mul(G, Q) == E
    assert mul(mul(L, A), G) == X and mul(Q, mul(B, tr(R))) == Y
    base = X[:2] + ((0,)*8,) + X[3:5] + ((0,)*8,) + X[6:] + Y[4:]

    def complete():
        for (u, V, p), (v, W, q) in product(core(x, Y[:2]), core(z, Y[2:4])):
            for R, mass in quantiles(base):
                U = R[:2] + (u + (0,)*6,) + R[3:5] + ((0, 0) + v + (0,)*4,) + R[6:9]
                yield U, V + W + R[9:], times(times(p, q), mass)
    verify("two blocks and completions", X, Y, 2, complete())


def signs():
    x = (-1, 0, F(3, 5), F(-1, 2), F(1, 4), F(-1, 3))
    X = eye(6) + (x,)
    cols = (eye(6)[1],) + tuple(tuple(F(t, 8) for t in row) for row in eye(6))
    cols += ((F(1, 8),)*6, (F(1, 16), 0, 0, F(-1, 8), 0, 0),
             (F(-1, 8), F(1, 8))*3)
    Y = tr(cols)
    assert sum(t*t for t in flat(tr(mul(X, Y))[1:])) < 1
    draws = core(x, Y)
    verify("mixed signs", X, Y, 1, ((X[:-1] + (u,), V, p) for u, V, p in draws))
    # Compare each joint projection to a fresh one-column law.
    for j, col in enumerate(cols):
        projections = defaultdict(dict)
        for u, V, p in draws:
            add(projections[(u, tr(V)[j])], p)
        for u, W, w in core(x, tr((col,))):
            add(projections[(u, tr(W)[0])], w, -1)
        assert all(not mass for mass in projections.values())
    print("joint projections matched", len(cols))


def transpose():
    x = (F(1, 4), F(1, 2))
    Y = tr(eye(2) + (x,))
    X = ((F(1, 2), F(-1, 4)), (F(-1, 4), F(1, 4)), (F(1, 8), 0), (0, F(1, 8)))
    assert sum(t*t for t in flat(mul(X, Y))) < 1
    draws = core(x, tr(X))
    verify("transpose", X, Y, 1, ((tr(V), tr(eye(2) + (u,)), p) for u, V, p in draws))
    # A row of squared length 5/4, but both tasks separately satisfy the model.
    W = ((1, F(-1, 2)),) + ((0, F(1, 4)),)*3
    T = mul(W, Y)
    assert rank(T) == 2 and T[0] == (1, F(-1, 2), 0)
    assert sum(t*t for t in flat(tr(T)[1:])) == F(31, 64)
    alone = {}
    for u, _, p in draws:
        if u == (1, 0):
            add(alone, p)
    assert alone == {1: F(-1, 2), 14: F(1, 7)} and positive(alone)

    def nested():
        for a, b, c in ((0, 0, 0), (0, 0, 1), (0, 1, 0), (1, 1, 1)):
            for v, p in ((0, F(3, 4)), (1, F(1, 4))):
                yield ((1, -c),) + ((0, v),)*3, tr(eye(2) + ((a, b),)), scalar(p/4)
    assert verify("transpose alternate law", W, Y, 1, nested()) == (0, F(73, 64))


def independence():
    x = (F(1, 7), F(7, 17))
    X = eye(2) + (x,)
    Y = ((F(49, 53), F(1, 3)), (F(-17, 53), F(2, 3)))
    atoms = core(x, Y)
    assert len(atoms) == 9
    assert sum(p[1] for u, _, p in atoms if u == (1, 1)) == F(15, 119)
    verify("dependent", X, Y, 1, ((X[:-1] + (u,), V, p) for u, V, p in atoms))

    # An exact primal table with independent active bits and an independent second column.
    a, b = x
    g = a + Y[0][0] - 1 - a*b
    assert 2*g == F(108, 6307)
    rows = {(1, 1): a*b, (1, 0): a*(1-b), (0, 1): (1-a)*b, (0, 0): (1-a)*(1-b)}
    residual = -Y[1][0] - a*b - g
    table = [((1, 1), (1, -1), a*b), ((1, 0), (1, 0), g),
             ((1, 0), (0, 0), rows[1, 0]-g), ((0, 1), (1, -1), g),
             ((0, 1), (1, 0), rows[0, 1]-g), ((0, 0), (1, -1), residual),
             ((0, 0), (1, 0), rows[0, 0]-residual)]
    for u in rows:
        assert sum(p for v, _, p in table if v == u) == rows[u]
    law = ((X[:-1] + (u,), tr((v, w)), scalar(p*q))
           for u, v, p in table for w, q in zip(eye(2), (F(1, 3), F(2, 3))))
    verify("independent", X, Y, 1, law, (2*g, 0), exception=(2, 0))


def overlapping():
    H = eye(2) + ((1, 1), (1, -1))
    Y = ((F(1, 4), F(1, 4)), (F(1, 4), F(-1, 4)))
    T = mul(H, Y)
    assert rank(Y) == 2 and rank(T) == 2
    for y, t in zip(tr(Y), tr(T)):
        assert sum(a*a for a in t) == F(3, 8)
        feasible = []
        for v in product(*[(floor(a), ceil(a)) for a in y]):
            z = flat(mul(H, tr((v,))))
            if all(floor(a) <= b <= ceil(a) for a, b in zip(t, z)):
                feasible.append(v)
        assert feasible == [(0, 0)]
    # Setting G = Y leaves the two input labels deterministic at I.
    draws = ((U, eye(2), p) for U, p in quantiles(T))
    assert verify("overlap after gauge", T, eye(2), 1, draws) == (F(5, 8),)*2


def zero():
    X = ((1, 0),)
    Y = ((0, 0), (F(1, 3), F(-2, 3)))
    verify("zero product", X, Y, 1, ((X, V, p) for V, p in quantiles(Y)))
    assert core((0,), ((0,),)) == [((0,), ((0,),), scalar(1))]
    assert states((F(0),))[0][0] == ()
    try:
        states((0,))
    except AttributeError as exc:
        assert str(exc) == "'float' object has no attribute 'numerator'"
        print("integer zero passes rounds but needs Fraction in internal states")


def radical_sign():
    # The no-hit probability equals 1 - sqrt(14)/7. Pell units force cancellation.
    empty = sum(p for u, _, p in rounds((F(1, 4), F(1, 2)), ((0, 0),)) if not any(u))
    assert reduced(empty) == {1: 1, 14: F(-1, 7)}
    u, v = 1, 0
    for _ in range(22):
        u, v = 15*u + 56*v, 4*u + 15*v
    assert u*u - 14*v*v == 1
    diff = u - (1-empty).scale(7*v)
    assert 0 < diff < F(1, u) and positive(reduced(diff))
    print("Pell comparison below 2^-", u.bit_length()-1, sep="")


if __name__ == "__main__":
    independence()
    simplex()
    signs()
    blocks()
    transpose()
    overlapping()
    zero()
    radical_sign()
