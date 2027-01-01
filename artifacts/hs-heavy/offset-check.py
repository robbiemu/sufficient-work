"""python3 -B artifacts/hs-heavy/offset-check.py

Exact finite checks for offsets.md and realrank.md. Bit 1 is the low bit.
Use the panel itself, full spectra and exhaustive discrepancy scans in
place of compression, heavy decoding and sampling. Check a fixed shared
mask on two inputs. No sign walk or asymptotic cost is tested.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def chi(t, x):
    return 1 - 2*((t & x).bit_count() % 2)


def dot(a, b):
    return sum(u*v for u, v in zip(a, b, strict=True))


def hadamard(A):
    return (all(len(row) == len(A) and all(abs(s) == 1 for s in row) for row in A)
            and all(dot(a, b) == 0 for a, b in combinations(A, 2)))


def walsh(t, values, N):
    # Raw butterflies. Sum at repeated labels and insert zero at holes.
    w = [0]*N
    for u, a in zip(t, values, strict=True):
        w[u] += a
    h = 1
    while h < N:
        for i in range(N):
            if not i & h:
                w[i], w[i+h] = w[i]+w[i+h], w[i]-w[i+h]
        h *= 2
    return w


def coefficients(M, rows, cols):
    # Solve on the nested pivot minors with all right-hand sides.
    F = [[M[i][j] for j in cols] + M[i] for i in rows]
    for a in range(len(rows)):
        assert F[a][a]  # nonzero Schur complement
        F[a] = [Q(v, F[a][a]) for v in F[a]]
        for b in range(len(rows)):
            if a != b:
                F[b] = [u-F[b][a]*v for u, v in zip(F[b], F[a])]
    alpha = [row[len(cols):] for row in F]
    assert all(abs(v) <= 2 for row in alpha for v in row)  # no replacements here
    return alpha


def replay(A, t, x, N, rank, norm, multiplicity=1, start=0):
    n = len(A)
    I = range(n)
    assert hadamard(A) and len(set(t)) == len(t) == len(x) == n
    assert set(t) | set(x) <= set(range(N))
    M = [[chi(t[i], x[j])*A[i][j] for j in I] for i in I]
    assert max(Counter(x).values()) == multiplicity
    assert max(sum(map(abs, walsh(t, col, N))) for col in zip(*M)) == N*norm
    rows, cols = [0], [start]
    while True:
        psi = [[row[j] for row in M] for j in cols]
        alpha = coefficients(M, rows, cols)
        B = [[chi(t[i], x[j])*sum(p[i]*a[j] for p, a in zip(psi, alpha))
              for j in I] for i in I]
        if len(rows) == 1:
            first = B
        if B == A:
            break
        i, j = next((i, j) for i in I for j in I if A[i][j] != B[i][j])
        rows.append(i)
        cols.append(j)
    assert len(rows) == rank  # nonsingular minor and matching factorization

    def apply(v):
        out = [0]*n
        for p, a in zip(psi, alpha):
            w = walsh(x, [a[j]*v[j] for j in I], N)
            for i in I:
                out[i] += p[i]*w[t[i]]
        return out

    for j in I:
        assert apply([int(i == j) for i in I]) == [row[j] for row in A]
    return first, apply


def phase():
    t, x = range(4), [1, 0, 2, 3]
    A = [[chi(i, j) for j in t] for i in t]
    B, _ = replay(A, t, x, 4, rank=2, norm=1, start=2)
    assert hadamard(B) and B != A
    j, t0 = 0, 1
    Z = [i for i in t if A[i][j] != B[i][j]]
    assert Z == [1, 3]
    v = [Q(sum(A[i][j]*(A[i][k]-B[i][k]) for i in Z), 2*len(Z)) for k in t]
    c = [Q(dot(row, v), 4) for row in B]
    assert v == [1, -1, 0, 0] and c == [0, Q(-1, 2), 0, Q(-1, 2)]
    # The sole pivot column and its coefficients are all ones.
    h = walsh(t, c, 4)
    g = [Q(sum(chi(i ^ t0, u ^ x[j]) for i in Z), len(Z)) for u in t]
    old = Q(sum(g[u]*chi(t0, u)*h[u] for u in t), 4)
    new = Q(sum(g[u]*chi(t0, u ^ x[j])*h[u] for u in t), 4)
    assert new == Q(sum(c[i]*B[i][j] for i in Z), len(Z)) == Q(dot(v, v), 4)
    assert new == -old == Q(1, 2)
    print(f"phase n=4 shifted={new} unshifted={old}")


def examples():
    t = range(16)
    W = [[chi(i, j) for j in t] for i in t]
    x = list(t)
    for a, b in [(0, 1), (4, 6), (3, 7), (2, 10)]:
        x[a], x[b] = x[b], x[a]
    B, apply = replay(W, t, x, 16, rank=5, norm=1, start=5)
    assert len({tuple(chi(i, j ^ x[j]) for j in t) for i in t}) == 16
    assert hadamard(B) and B != W
    assert len({tuple(i for i in t if B[i][j] != W[i][j]) for j in t if x[j] != j}) == 4
    code = [1 << j for j in t]
    assert apply(code) == [dot(row, code) for row in W] != [dot(row, code) for row in B]
    print("swaps n=16 rank=5 distinct rows=16 false Gram pass detected")

    t = range(32)
    A = [[chi(i, j)*(-1 if i & 3 == 3 and j & 12 == 12 else 1) for j in t] for i in t]
    assert all(A[i][u] == chi(i, u) for i in t for u in (0, 1, 2, 4, 8, 16))
    x = [j ^ (2 if j & 16 else 1) if j & 12 == 12 else j for j in t]
    for j, col in enumerate(zip(*A)):
        f = walsh(t, col, 32)
        spectrum = {u ^ j: abs(f[u]) for u in t if f[u]}
        assert spectrum == (dict.fromkeys(range(4), 16) if j & 12 == 12 else {0: 32})
        assert abs(f[x[j]]) == max(map(abs, f))
    assert sum(u != j for j, u in enumerate(x)) == 8
    assert len({tuple(A[i][j]*chi(i, x[j]) for i in t) for j in t}) == 3
    replay(A, t, x, 32, rank=3, norm=2)
    print("ties n=32 eight wrong maxima rank=3")


def panel(A):
    t, J = [0]*len(A), []
    while len(set(t)) < len(A):
        a, b = next((a, b) for a, b in combinations(range(len(A)), 2) if t[a] == t[b])
        j = next(j for j in range(len(A)) if A[a][j] != A[b][j])
        J.append(j)
        t = [2*u + (row[j] < 0) for u, row in zip(t, A)]
    return t, J


def hidden(v, N, norm, peak):
    I = range(16)
    y = [(5*i+3) % 16 for i in I]
    assert sorted(v) == sorted(y) == list(I)
    A = [[chi(y[i], v[j])*(-1 if y[i] < 4 and v[j] % 4 == 3 else 1)
          *(-1 if i % 3 == 0 else 1)*(-1 if j % 5 == 0 else 1) for j in I] for i in I]
    # Three unchanged rows with labels summing to zero. A signed Walsh
    # permutation would contain their entrywise product up to sign.
    assert hadamard(A)
    triple = [a*b*c for a, b, c in zip(*(A[y.index(u)] for u in (4, 8, 12)))]
    assert all(abs(dot(row, triple)) < 16 for row in A)

    anchor = [row[0] for row in A]
    F = [[row[0]*a for a in row] for row in A]
    t, J = panel(F)
    assert 1 << len(J) == N
    # p=2, L=3/2, B=p^3 L=12. Use the first qualifying frequency.
    theta = Q(16, 12*N)
    spectra = [walsh(t, col, N) for col in zip(*F)]
    x = [next(u for u, a in enumerate(f) if abs(a) >= 3*N*theta/4) for f in spectra]
    _, apply = replay(F, t, x, N, rank=4, norm=norm, multiplicity=4)

    # Only the verifier uses planted labels to recover U^T and audit offsets.
    mt = [0]*N
    for u in range(N):
        for k, j in enumerate(reversed(J)):
            if u & (1 << k):
                mt[u] ^= v[j] ^ v[0]
    assert set(mt) == set(I)
    section = [mt.index(u) for u in I]
    assert all(section[a ^ b] == section[a] ^ section[b] for a in I for b in I)
    offsets = set()
    for flag in (True, False):
        mask = [int((u < 4) == flag) for u in y]
        f = walsh(t, mask, N)
        assert sum(map(abs, f)) <= 3*N//2
        assert sum(map(abs, walsh(y, mask, 16))) <= 24
        offsets.update(u for u, a in enumerate(f) if abs(a) >= N*theta/16)
    errors = {x[j] ^ section[v[j] ^ v[0]] for j in I}
    assert len(errors) == 4 and errors <= offsets

    # Two raw inputs. All plus gives peak 16. Since 2/3 < ln 2 < 7/10,
    # the squared cutoff 2*16*ln(4*2*16) lies strictly between 8^2 and 16^2.
    signs = [chi(j % 4, j // 4) for j in I]
    assert set(signs) == {-1, 1}
    for row in A[:2]:
        z = [a*b for a, b in zip(signs, row)]
        out = [s*b for s, b in zip(anchor, apply(z))]
        assert out == [dot(r, z) for r in A]
        assert max(map(abs, out)) == peak <= 8
    print(f"hidden n=16 N={N} offsets={len(errors)} multiplicity=4 rank=4 norm={norm} peak={peak}")


if __name__ == "__main__":
    phase()
    examples()
    hidden([u ^ 12 for u in (0, 1, 2, 4, 8, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15)], 16, 2, 8)
    hidden([(j+3) % 16 for j in range(16)], 32, Q(3, 2), 4)
