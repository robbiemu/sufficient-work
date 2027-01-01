"""Run python3 -B artifacts/hs-actions/line_check.py (Python 3.12+).

Finite checks of the five-register line. Use raw signs for K and sqrt(2n) C.
Check ranks over the rationals and a rounded power with an integer error
bound. Dense small fixtures only. No timing or asymptotic gap estimate.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, sumprod
from random import Random


def sign(i, j):
    return 1 - 2*((i & j).bit_count() % 2)


def paired(i):
    return sign(i & 0x55555555, i >> 1)


def echelon(rows):
    """Eliminate right to left so a free initial scalar stays free."""
    pivots = {}
    for row in rows:
        for i in reversed(range(len(row))):
            if not row[i]:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            other = pivots[i]
            g = gcd(other[i], row[i])
            a, b = other[i]//g, row[i]//g
            row = [a*x-b*y for x, y in zip(row, other)]
    return pivots


def mix(rows):
    """Raw outer Walsh butterflies on a list of 16 vectors."""
    for step in (1, 2, 4, 8):
        for i in range(16):
            if i & step:
                continue
            x, y = rows[i], rows[i+step]
            rows[i] = [a+b for a, b in zip(x, y)]
            rows[i+step] = [a-b for a, b in zip(x, y)]
    return rows


def anchored(E, N, u, sums):
    """Check (I-C^T C)^(2^34) e_0 at d=4 by compressed squaring."""
    # B = E^T E/N, T = P_{I^c} D'|_I, so T^T T = I-B^2. In coordinates
    # (v,Tw) a step sends (v,w) to (v+(I-B^2)w, v+w)/2.
    m = len(u)
    cols = list(zip(*E))
    gram = [[sumprod(x, y) for y in cols] for x in cols]
    scale = 1 << 128
    assert scale % (2*N*N) == 0
    half = [[(i == j)*(scale//2) for j in range(m)] for i in range(m)]
    P = [row + [v-sumprod(x, y)*(scale//(2*N*N))
                for v, y in zip(row, gram)] for row, x in zip(half, gram)]
    P += [row+row for row in half]

    # In max(||v||_2,||w||_2) each exact power is contractive. Integer
    # flooring costs at most 2m/scale in operator norm. Squaring an
    # approximation with error e <= 1 adds at most 2e+e^2 <= 3e to this.
    err = 0
    for _ in range(34):
        cols = list(zip(*P))
        P = [[sumprod(x, y)//scale for y in cols] for x in P]
        err = 3*err + 2*m
        assert err < scale >> 48

    # The projection is (u,Tu) times u[0]/(2 ||u||^2). Compare both
    # compressed components before applying the contraction T.
    norm2 = 2*sumprod(u, u)
    diff = [norm2*r[0]-scale*u[0]*v for r, v in zip(P, u+u)]
    assert sumprod(diff, diff) << 96 < (scale*norm2)**2
    d = len(sums)
    assert [round(Fraction(d*r[0], P[0][0])) for r in P[m-2*d:m-d]] == sums


def check(A):
    d = len(A)
    q, N, n = isqrt(d), 256*d, 512*d
    W = [[sign(i, j) for j in range(d)] for i in range(d)]
    F = [[paired(j)*v for j, v in enumerate(row)] for row in W]
    G = [[paired(i ^ j) for j in range(d)] for i in range(d)]
    for i, row in enumerate(F):
        assert [sumprod(row, col) for col in W] == [q*v for v in G[i]]
    for matrix in (W, F, G, A):
        assert all(len(r) == d and set(r) <= {-1, 1} for r in matrix)
        assert all(sumprod(x, y) == 0 for x, y in combinations(matrix, 2))

    def neg(matrix):
        return [[-v for v in row] for row in matrix]

    minus = neg(W)
    equations = [{0: W, 1: W}, {0: G, 2: neg(F)},
                 {2: A, 3: minus}, {3: G, 4: neg(F)}]
    blocks = [[W]*16 for _ in range(16)]
    for a in range(10):
        for i in range(5):
            pair = [minus, W] if a == i+1 else [W, minus]
            if a >= 6 and i in equations[a-6]:
                pair = [equations[a-6][i]]*2
            blocks[a][2*i:2*i+2] = pair

    def cell(i, j):
        a, l, p = i//(16*d), i//d % 16, i % d
        b, k, t = j//(16*d), j//d % 16, j % d
        return sign(l, b)*blocks[a][b][p][t]*sign(a, k)

    def apply_K(x):
        out = [[] for _ in range(16)]
        for b in range(16):
            start = 16*b*d
            group = [x[i:i+d] for i in range(start, start+16*d, d)]
            for a, v in enumerate(mix(group)):
                out[a].append([sumprod(r, v) for r in blocks[a][b]])
        return [v for group in out for row in mix(group) for v in row]

    if d == 4:
        packed = [sum((cell(i, j) < 0) << j for j in range(N)) for i in range(N)]
        assert all((x ^ y).bit_count() == N//2 for x, y in combinations(packed, 2))

    supports = [range(1), range(1, d)] + [range(d)]*3
    X = [16*b*d+t for b in range(10) for t in supports[b//2]]
    Y = [16*a*d+p for a in range(10) for p in range(d) if (a, p) != (6, 0)]
    E = [[cell(i, j) for j in X] for i in Y]
    pivots = echelon(E)
    assert len(X) == 8*d and sorted(pivots) == list(range(1, 8*d))
    # Testing the omitted DC output kills the line. Omitting one more
    # Walsh output leaves a second independent direction.
    dc = 16*6*d
    assert len(echelon(E + [[cell(dc, j) for j in X]])) == 8*d
    assert len(echelon(row for i, row in zip(Y, E) if i != dc+1)) == 8*d-2

    # Index the allowed columns by their position modulo n. The first
    # half supplies X, the second supplies its complement.
    first, tested = set(X), set(Y)

    def C(i, j):
        s = 1 if j in first and (i < N or i-N in tested) else -1
        return s*sign(i//N, j//N)*cell(i % N, j % N)

    def apply_C(x):
        v = [x[j] if j in first else 0 for j in range(N)]
        a = apply_K(v)
        b = apply_K([t-u for t, u in zip(x, v)])
        c = apply_K(x[N:])
        top = [r-s-t for r, s, t in zip(a, b, c)]
        low = [(r if i in tested else -r)-b[i]+c[i] for i, r in enumerate(a)]
        return top + low

    rng = Random(d)
    probe = [rng.randrange(-16, 17) for _ in range(n)]
    image = apply_C(probe)
    rows = Y + [dc] + [rng.randrange(N) for _ in range(16)]
    for i in rows + [N+i for i in rows]:
        assert image[i] == sumprod((C(i, j) for j in range(n)), probe)

    # Solve at t=d sqrt(d) to clear denominators. Read y and compare
    # d y / t with a separate table scan, then check every register.
    L = d*q
    u = [L]
    for i in range(1, len(X)):
        r = pivots[i]
        value, rem = divmod(-sumprod(r[:i], u), r[i])
        assert not rem
        u.append(value)
    assert all(sumprod(r, u) == 0 for r in E)
    sums = list(map(sum, A))
    assert [Fraction(d*v, u[0]) for v in u[-2*d:-d]] == sums
    data = [[L], [L]*(d-1), [d]*d, [sumprod(r, sums) for r in W],
            [q*v for v in sums]]
    assert u == [v for reg in data for _ in range(2) for v in reg]
    x = [0]*n
    for j, v in zip(X, u, strict=True):
        x[j] = x[N+j] = v
    assert max(map(abs, x)) == L and sumprod(x, x) == 4*(d+3)*L*L
    assert not any(apply_C(x))
    if d == 4:
        anchored(E, N, u, sums)
    print(d, n, len(pivots), sumprod(x, x)//(L*L), sums)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print('d n rank(E) norm^2 row_sums')
    check([[sign(i, j)*paired(j) for j in range(4)] for i in range(4)])
    A = [[(-1)**(i//3+j//5)*sign((3*i+5) % 16, (5*j+7) % 16)
          for j in range(16)] for i in range(16)]
    check(A)
    check(list(zip(*A)))
