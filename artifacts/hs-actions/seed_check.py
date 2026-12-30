"""Run python3 -B artifacts/hs-actions/seed_check.py (Python 3.12+).

Dense integer checks of the seeded bounds and moment search. Panels are
explicit multisets satisfying the mean tests. No potential search, CRT,
circuit construction or work estimate is tested.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import sumprod


def hadamard(B):
    return (all(len(r) == len(B) and set(r) <= {-1, 1} for r in B)
            and all(sumprod(x, y) == 0 for x, y in combinations(B, 2)))


def panel(B, I, scale):
    # Bias uniform multiplicities, choosing the length from B alone.
    h = len(I)
    bias = [-1, -1, -1, 1, -1, 1, 1, 1] if h == 8 else [h-1]+[-1]*(h-1)
    columns = list(zip(*(B[a] for a in I)))
    worst = max(abs(sum(c*x*y for c, x, y in zip(bias, u, v)))
                for u, v in combinations(columns, 2))
    copies = scale*worst//h+1
    weights = {a: copies+c for a, c in zip(I, bias)}
    assert min(weights.values()) > 0 and sum(weights.values()) == h*copies
    return weights


def discrepancy(T, weights):
    # Return the largest column-pair mean error multiplied by |I| t.
    h, t = len(weights), sum(weights.values())
    columns = list(zip(*T))
    return max(abs(sum((h*c-t)*u[a]*v[a] for a, c in weights.items()))
               for u, v in product(columns, repeat=2))


def moments(V, q, t, h, changes):
    # Clear 4*q*h from the threshold before taking the even power.
    n = len(V)
    power = 2*(2*n-1).bit_length()
    bound = (3*t*n)**power
    level = [(i, 0, n) for i in range(n)]
    leaves = set()
    while level:
        children = []
        passed = 0
        for i, lo, hi in level:
            if sum((4*q*h*v)**power for v in V[i][lo:hi]) < bound:
                assert not any((i, j) in changes for j in range(lo, hi))
                continue
            passed += 1
            if hi-lo == 1:
                leaves.add((i, lo))
            else:
                mid = (lo+hi)//2
                children.extend([(i, lo, mid), (i, mid, hi)])
        assert passed <= 16*q*q*len(changes)
        level = children
    assert changes <= leaves
    return len(leaves - changes)


def seeded(A, B, H, X, supports, changes, p, q, counts):
    n = len(A)
    e = list(map(len, supports))
    I = [a for a in range(n) if X[p][a]]
    h = len(I)
    assert max(e)*h <= 4*q*n and sum(e[a] for a in I) >= n
    scale = 2048*q*q
    weights = panel(B, I, scale)
    t = sum(weights.values())
    db, da = (discrepancy(T, weights) for T in (B, A))
    assert scale*db < h*t and da <= 25*db
    counts['A beyond epsilon'] += scale*da > h*t
    V = []
    inexact = False
    for i in range(n):
        Y = [sum(H[i][a]*A[a][j] for a in I) for j in range(n)]
        assert sumprod(Y, Y) <= n*n*e[i]
        assert all(q*abs(Y[j]) >= n for j in supports[i])
        V.append([sum(c*H[i][a]*A[a][j] for a, c in weights.items()) for j in range(n)])
        error = max(abs(h*v-t*y) for v, y in zip(V[i], Y))
        assert error <= e[i]*da and 16*q*error <= n*t
        inexact |= error != 0
    counts['seeds'] += 1
    counts['inexact V'] += inexact
    counts['extra leaves'] += moments(V, q, t, h, changes)


def check(A, B, counts):
    n = len(A)
    assert hadamard(A) and hadamard(B)
    D = [tuple((b-a)//2 for a, b in zip(x, y)) for x, y in zip(A, B)]
    supports = [tuple(j for j, d in enumerate(row) if d) for row in D]
    changes = {(i, j) for i, S in enumerate(supports) for j in S}
    m = len(changes)
    if not 0 < m < 2*n:
        return
    q = (3*n-m-1)//(2*n-m)  # Smallest admissible integer.
    assert q >= 1 and q*m <= (2*q-1)*n
    degrees = [len(S) for S in supports if S]
    assert max(degrees)*(2*n-m) <= min(degrees)*m
    if 2*m < 3*n:
        for i, k in combinations(range(n), 2):
            if set(supports[i]).intersection(supports[k]):
                assert D[i] == D[k] or D[i] == tuple(-x for x in D[k])
        blocks = Counter(S for S in supports if S)
        assert len({len(S)*size for S, size in blocks.items()}) == 1
        assert len(blocks) == 1 or len(blocks) % 2 == 0
    X = [[sumprod(d, b) for b in B] for d in D]
    H = [[sumprod(d, a) for a in A] for d in D]
    for i, a in enumerate(A):
        assert all(2*H[r][i] == sumprod(b, a)-n*(r == i) == -2*X[i][r]
                   for r, b in enumerate(B))
    for col in zip(*A):
        assert sum(abs(sumprod(b, col)) for b in zip(*B)) <= n+2*m <= 5*n
    counts['pairs'] += 1
    for p, S in enumerate(supports):
        if S:
            seeded(A, B, H, X, supports, changes, p, q, counts)
    return X, H


def walsh(n):
    return [[1-2*((i & j).bit_count() % 2) for j in range(n)] for i in range(n)]


def boundaries():
    B = walsh(4)
    A = B[1:3]+B[:1]+B[3:]
    D = [tuple((b-a)//2 for a, b in zip(x, y)) for x, y in zip(A, B)]
    assert sum(sumprod(d, d) for d in D) == 6
    assert D[0][1] and D[1][1] and D[0][2] == 0 and D[1][2] != 0
    # At m=2n, flipping rows 0 and 1 leaves I={0} and Y[1,:]=0.
    A = [[-x for x in r] if i < 2 else r for i, r in enumerate(B)]
    assert hadamard(A) and sum(a != b for x, y in zip(A, B) for a, b in zip(x, y)) == 8
    assert [a for a, r in enumerate(B) if sumprod(B[0], r)] == [0]
    assert sumprod(B[1], A[0]) == 0


def four_blocks(counts):
    rows = '010 02f c45 c8a d33 e3c 706 b09 95e a62 9a4 a97'.split()
    B = [[1-2*int(x) for x in f'{int(r, 16):012b}'] for r in rows]
    A = [[-x if i//2 == j//2 < 4 else x for j, x in enumerate(r)]
         for i, r in enumerate(B)]
    X, H = check(A, B, counts)
    assert X[0] == [2, 2, -2, -2, -2, -2, 0, 0, 0, 0, 0, 0]
    Y6 = [sum(H[6][a]*A[a][j] for a in range(6)) for j in range(12)]
    assert Y6 == [0, 0, -4, -4, 4, 4, 8, 8, 0, 0, 0, 0]
    check(list(zip(*A)), list(zip(*B)), counts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    boundaries()
    tables = [A for A in permutations(product((-1, 1), repeat=4), 4) if hadamard(A)]
    assert len(tables) == 768
    # Common row and column signs normalize B, permute the set of targets
    # and preserve every test (V and Y acquire the same signs).
    normalized = [B for B in tables if min(B[0]) == min(r[0] for r in B) == 1]
    assert len(normalized) == 6
    counts = Counter()
    for B, A in product(normalized, tables):
        check(A, B, counts)
    assert counts['pairs'] == 1272 and counts['seeds'] == 4344
    print('order 4 up to common signs', dict(counts))
    counts = Counter()
    four_blocks(counts)
    for n in (8, 16, 32):
        B = walsh(n)
        cycle = B[1:3]+B[:1]+B[3:]
        cross = [[-x if (i == 0) != (j == 0) else x for j, x in enumerate(r)]
                 for i, r in enumerate(B)]
        for A in (cycle, cross):
            check(A, B, counts)
            check(list(zip(*A)), list(zip(*B)), counts)
        switch = [[-x if i % 4 == 0 and j < 4 else x for j, x in enumerate(r)]
                  for i, r in enumerate(B)]
        check(switch, B, counts)
    # Swapping the first two rows and the first two columns raises the
    # largest pair discrepancy above epsilon on A for the seed p=3.
    B = walsh(16)
    A = [[B[i ^ (i < 2)][j ^ (j < 2)] for j in range(16)] for i in range(16)]
    X, H = check(A, B, counts)
    I = [a for a, x in enumerate(X[3]) if x]
    assert I == list(range(1, 16, 2))
    weights = panel(B, I, 2048*8**2)
    assert sum(weights.values()) == 524296
    assert discrepancy(B, weights) == 4*8 and discrepancy(A, weights) == 6*8
    assert counts['pairs'] == 18 and counts['seeds'] == 202
    assert counts['A beyond epsilon'] == 7
    print('orders 8, 12, 16, 32', dict(counts))
