"""Run python3.15 -B artifacts/hs-transcripts/projection_check.py.

Exact d=8 enumeration for factorization.md and one step of the algebra in
projection.md. Dense rational reference calculations with illustrative
parameters only. No packed algorithm, walk guarantee or timing claim.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import sumprod as dot


def enumerate_rows():
    labels = (0, 0, 1, 1)
    choices = []
    for a, y in product(range(2), range(4)):
        # Column order (b,x). In each missing pair the sign product must
        # cancel the observed column dot product of magnitude four.
        candidates = []
        for free in product((-1, 1), repeat=2):
            signs = iter(free)
            row = []
            for b, label in enumerate(labels):
                t = next(signs) if a == label else (-1)**(y & b).bit_count()
                row.extend((t, (-1)**a * t))
            candidates.append(tuple(row))
        choices.append(candidates)

    tables = [T for T in product(*choices)
              if all(dot(u, v) == 0 for u, v in combinations(T, 2))]
    rows = {r for T in tables for r in T}
    assert len(set(tables)) == len(tables) == 64 and len(rows) == 24
    best, full = {}, []
    for s in product((-1, 0, 1), repeat=8):
        peak = max(abs(dot(r, s)) for r in rows)
        support = tuple(map(abs, s))
        best[support] = min(best.get(support, peak), peak)
        if all(support):
            full.append(peak)
    stats = min(full), Q(sum(full), len(full)), max(best.values())
    assert len(best) == len(full) == 256 and stats == (4, Q(11, 2), 5)
    print(f"completions={len(tables)} rows={len(rows)} "
          f"raw min={stats[0]} mean={stats[1]} H={stats[2]}")
    return rows


def transpose(A):
    return [list(col) for col in zip(*A, strict=True)]


def multiply(A, B):
    columns = transpose(B)
    return [[dot(row, col) for col in columns] for row in A]


def apply(A, v):
    return [dot(row, v) for row in A]


D = 16
I = [[Q(i == j) for j in range(D)] for i in range(D)]
physical = (5, 3, 10, 11, 2, 0, 6, 8)
aux = (4, 9, 1, 7)


def siblings():
    for width in (2, 4, 8, 16):
        for i in range(0, D, width):
            yield i, i + width//2, i + width


def factors(block):
    """Eliminate one rank-one outer product per nonzero pivot."""
    for i in range(len(block)):
        row = block[i]
        if any(row):
            j = next(j for j, t in enumerate(row) if t)
            u = [r[j]/row[j] for r in block]
            yield u, row
            block = [[x - t*y for x, y in zip(r, row)] for r, t in zip(block, u)]


def check_ranks(W, M):
    # Interleaving can put both orientations of W in one sibling block
    # of M. The full off-diagonal update also includes its transpose.
    ranks, updates = [], []
    for i, mid, end in siblings():
        left, right = range(i, mid), range(mid, end)
        for L, R in ((left, right), (right, left)):
            block = [[row[k] for k, a in enumerate(aux) if a in R]
                     for p, row in zip(physical, W) if p in L]
            ranks.append(len(list(factors(block))))
        update = [[M[p][q] if (p < mid) != (q < mid) else 0
                   for q in range(i, end)] for p in range(i, end)]
        updates.append(len(list(factors(update))))
        assert updates[-1] == 2*sum(ranks[-2:])
    assert (max(ranks), max(updates)) == (2, 6)
    print(f"max W rectangle rank={max(ranks)} max M update rank={max(updates)}")


def inverse(M):
    # Every leading principal block in this permuted order is nonsingular.
    rows = [u + v for u, v in zip(M, I)]
    for j in range(D):
        p = rows[j]
        rows[j] = [x / p[j] for x in p]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [x - row[j]*y for x, y in zip(row, rows[j])]
    return [row[D:] for row in rows]


def projection():
    # Rotate the four block indicators from factorization.md by I - J/2.
    W = [[(-1)**(b//2 * x) * (Q(b == i) - Q(1, 2)) for i in range(4)]
         for b, x in product(range(4), range(2))]
    assert all(dot(row, row) == 1 for row in W)
    x = [Q(j-3, 6) for j in range(8)]
    delta = [1-t*t for t in x]
    alpha = 3
    A = [[t*w/alpha for w in row] for t, row in zip(delta, W)]
    M = [row[:] for row in I]
    for i, k in enumerate(aux):
        M[k][k] = -1
        for j, p in enumerate(physical):
            M[p][k] = M[k][p] = -A[j][i]
    check_ranks(W, M)
    P = inverse(M)
    assert multiply(M, P) == I
    for k in aux:
        P[k][k] += 1
    assert transpose(P) == multiply(P, P) == P
    assert sum(P[j][j] for j in range(D)) == D - len(aux)
    for k, col in zip(aux, transpose(A)):
        z = I[k][:]
        for p, t in zip(physical, col):
            z[p] = t
        assert not any(apply(P, z))
    assert all(1 - dot(P[p], P[p]) <= Q(1, alpha**2) for p in physical)

    WT = transpose(W)
    y = [-t/alpha for t in apply(WT, x)]
    w = apply(P, [(-1)**i for i in range(D)])
    assert any(w[k] for k in aux)
    for h in (Q(1, 32), Q(-1, 32)):
        assert max(abs(h*w[p]) for p in physical) <= Q(1, 8)
        u = [t + h*d*w[p] for t, d, p in zip(x, delta, physical)]
        v = [t + h*w[k] for t, k in zip(y, aux)]
        assert all(abs(t) < 1 for t in u)
        assert apply(WT, u) == [-alpha*t for t in v]
    return P


def check_energy(P, rows):
    # g=2. Common rotation with a signed swap on the second half of each pair.
    R = [[0]*D for _ in range(D)]
    signs = [1, 1, -1, -1] * 4
    for start in range(0, D, 4):
        for j in range(2):
            i, k = start+j, start+3-j
            R[i][i] = R[k][k] = Q(3, 5)
            R[i][k] = (-1)**j * Q(4, 5)
            R[k][i] = -R[i][k]
    assert multiply(transpose(R), R) == I
    B = multiply(transpose(R), [[s*t for t in r] for s, r in zip(signs, R)])
    H = multiply(multiply(P, B), P)
    terms = []
    for i, mid, end in siblings():
        block = [r[mid:end] for r in H[i:mid]]
        for u, v in factors(block):
            terms.append((i, mid, u, v))

    tests = I[:]
    for r in rows:
        a = [0]*D
        for p, t in zip(physical, r):
            a[p] = Q(t, 4)
        tests.append(a)
    projected = multiply(R, P)
    for a in tests:
        energy = sum(s*dot(w, a)**2 for s, w in zip(signs, projected))
        diagonal = sum(H[i][i]*t*t for i, t in enumerate(a))
        cross = 0
        for i, j, u, v in terms:
            l, r = dot(a[i:j], u), dot(a[j:j+len(v)], v)
            cross += ((l+r)**2 - (l-r)**2)/4
        assert energy == dot(a, apply(H, a)) == diagonal + 2*cross
    print(f"projection and both proposals OK, energy tests={len(tests)}")


if __name__ == "__main__":
    rows = enumerate_rows()
    check_energy(projection(), rows)
