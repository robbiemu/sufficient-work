"""Finite algebra in equations.md. Run python3 -B artifacts/hs-cube/equations_check.py.

Use raw sign matrices and clear normalizations in the two output halves.
These examples do not test spectral bin selection, precision bounds or search.
"""

from fractions import Fraction
from itertools import combinations, product


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def apply(A, x):
    return [dot(row, x) for row in A]


def transpose(A):
    return [list(row) for row in zip(*A)]


def scale(c, A):
    return [[c*x for x in row] for row in A]


def tensor(A, B):
    return [[a*b for a in u for b in v] for u in A for v in B]


def walsh(n):
    return [[(-1)**((i & j).bit_count() % 2) for j in range(n)] for i in range(n)]


def skew(n):
    if n == 1:
        return [[1]]
    S = skew(n//2)
    return [r+r for r in S] + [[-x for x in r]+r for r in transpose(S)]


def hadamard(A):
    n = len(A)
    assert all(len(row) == n and set(row) <= {-1, 1} for row in A)
    words = [sum(1 << j for j, x in enumerate(row) if x < 0) for row in A]
    assert all(2*(u ^ v).bit_count() == n for u, v in combinations(words, 2))


def arithmetic():
    for n in (1, 2, 4, 8, 16):
        S = skew(n)
        hadamard(S)
        for i, j in product(range(n), repeat=2):
            assert S[i][j]+S[j][i] == 2*(i == j)
        # A cyclic shift distinguishes the permutation from its inverse.
        P = [[int(j == (i+1) % n) for j in range(n)] for i in range(n)]
        SP = [row[-1:]+row[:-1] for row in S]
        StP = [row[-1:]+row[:-1] for row in transpose(S)]
        W = walsh(n)
        for gate, left, right in ((P, SP, StP), (W, W, W)):
            hadamard(left)
            hadamard(right)
            for x in [[int(i == j) for j in range(n)] for i in range(n)]:
                y = apply(gate, x)
                assert [a+b for a, b in zip(apply(S, y), apply(transpose(S), y))] == [
                    a+b for a, b in zip(apply(left, x), apply(right, x))]
    print("skew, permutation and Walsh identities passed through order 16")


def check_lift(values, equations, k, denominator=1):
    """Expand (5) and both doublings. Coefficients omitted from an equation cancel."""
    M, B = len(values[0]), 2*len(values)
    W = walsh(M)
    rows = []
    for reverse in range(-1, len(values)):
        rows.append([scale((-1)**(side + (i == reverse)), W)
                     for i in range(len(values)) for side in (0, 1)])
    for eq in equations:
        rows.append([eq.get(i, scale((-1)**side, W))
                     for i in range(len(values)) for side in (0, 1)])
    r, s = 1 << (len(rows)-1).bit_length(), 1 << (B-1).bit_length()
    while r*s < B*B:
        r *= 2
    R, S = walsh(r), walsh(s)
    N = M*r*s
    Y = {a*s*M+p for a in range(len(rows)) for p in range(M)}
    blocks = [row+[W]*(s-B) for row in rows] + [[W]*s]*(r-len(rows))
    K = [[S[l][b]*blocks[a][b][p][t]*R[a][j]
          for b, j, t in product(range(s), range(r), range(M))]
         for a, l, p in product(range(r), range(s), range(M))]
    hadamard(K)
    F = tensor(walsh(2), K)
    D = [1]*N + [1 if i in Y else -1 for i in range(N)]
    DF = [[d*x for x in row] for d, row in zip(D, F)]
    H = [a+b for a, b in zip(DF, F)] + [a+b for a, b in zip(DF, scale(-1, F))]
    hadamard(H)

    I = {b*r*M+t for b in range(B) for t, x in enumerate(values[b//2]) if x}
    allowed = I | {2*N+i for i in range(2*N) if i not in I}
    assert len(allowed) == 2*N
    # Flipping one slot breaks a pair. Flipping both preserves the pair
    # but violates the Walsh equality tying the first two variables.
    for flips in (0, 1, 2):
        slots = [v.copy() for v in values for _ in range(2)]
        for b in range(flips):
            slots[b][0] *= -1
        u = [0]*N
        for b, v in enumerate(slots):
            u[b*r*M:b*r*M+M] = v
        y = apply(K, u)
        for a in range(r):
            for b, v in enumerate(slots):
                recovered = [dot(S[b], y[a*s*M+p:(a+1)*s*M:M]) for p in range(M)]
                assert recovered == [s*x for x in apply(blocks[a][b], v)]
        energy = sum(y[i]**2 for i in Y)
        assert any(y[:M]) == (flips == 1)
        if flips == 2:
            start = (len(values)+1)*s*M
            assert y[start:start+M] == [-4]*M
        assert (energy > 0) == bool(flips)
        x0, w = u+[0]*N, [0]*N+u
        assert all(i in allowed for i, x in enumerate(x0+w) if x)
        assert max(map(abs, x0+w)) <= denominator
        # F and H are raw, so this product equals 2N times C x0.
        compressed = apply(transpose(F), apply(DF, x0))
        assert dot(x0, compressed) == 2*energy
        out = apply(H, x0+w)
        assert any(out[2*N:]) == bool(flips)
        if not flips:
            assert compressed == [2*N*x for x in w]
            assert max(map(abs, out)) == 2*max(map(abs, y))
            assert max(map(abs, out))**2 <= 4*B*B*k*denominator**2
    print("K order", N, "H order", 4*N, "clean and two corruptions passed")


def gates():
    W = walsh(2)
    assert apply(W, [1, 0]) == [1, 1]
    check_lift([[1, 0], [1, 0]], [{0: W, 1: scale(-1, W)}], 1)
    # Four variables x, its tied copy, y and its tied copy.
    A, S, W = transpose(skew(2)), skew(4), walsh(4)
    for table in (A, transpose(A)):
        x = [1, 0, 0, -1]
        y = apply(table, x[:2])+apply(table, x[2:])
        eq = {0: tensor(skew(2), table), 1: tensor(transpose(skew(2)), table),
              2: scale(-1, S), 3: scale(-1, transpose(S))}
        check_lift([x, x, y, y], [{0: W, 1: scale(-1, W)},
                                  {2: W, 3: scale(-1, W)}, eq], 2, denominator=2)


def affine():
    # One bank row, d=4, J={0,2}. Compare the product formulas with dense tests.
    A = skew(4)
    U, V = scale(Fraction(1, 8), [[1, 1, -2, 1], [2, -1, 1, 2]])
    v = [Fraction(1, 2), 0, Fraction(-1, 2), 0]
    offset = dot(U, v)
    peaks = apply(A, [a*b for a, b in zip(V, v)])
    T = peaks+[offset, 0, 0, 0]
    z = [Fraction(x, 32) for x in apply(walsh(8), T)]
    assert offset and apply(walsh(8), z) == [Fraction(x, 4) for x in T]
    Gv, diag = [0]*4, [0]*4
    cross = 0
    bank = scale(Fraction(1, 64), [[1, 2, 3, 4], [5, 6, 7, 36]])
    assert sum(map(sum, bank)) == 1
    for sign, weights in zip((1, -1), bank):
        tests = [[u+sign*a*b for u, a, b in zip(U, row, V)] for row in A]
        proj = [offset+sign*p for p in peaks]
        assert proj == apply(tests, v)
        cross += sum(w*t[0]*t[2] for w, t in zip(weights, tests))
        weighted = [w*p for w, p in zip(weights, proj)]
        back, mass = apply(transpose(A), weighted), apply(transpose(A), weights)
        for j, (u, b) in enumerate(zip(U, V)):
            Gv[j] += u*sum(weighted)+sign*b*back[j]
            diag[j] += (u*u+b*b)*sum(weights)+2*sign*u*b*mass[j]
    Lv = [2*(Gv[j]-diag[j]*v[j]) for j in (0, 2)]
    assert cross and Lv == [2*cross*v[2], 2*cross*v[0]]
    omega = Fraction(1, 128)
    shift = -2*cross-omega/2
    q = [(a-shift*b)/omega for a, b in zip(Lv, v[::2])]
    assert q == [Fraction(1, 4), Fraction(-1, 4)]
    # The swap matrix at shift -1 can instead have a short, bad response.
    short = [omega/2]*2
    assert [a+b for a, b in zip(short[::-1], short)] == [omega]*2
    assert dot(short, short[::-1]) == dot(short, short) == omega**2/2
    print("affine offset", offset, "score", -2*cross, "short swap quotient 1")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    arithmetic()
    gates()
    affine()
