"""Exact small controls for repair.md and orthogonal.md. Python 3.12+.

Run python3 -B artifacts/hs-flags/repair_check.py. The frozen passes use
population means, dense products and literal interval moments. The sparse
action and proper subpanel are separate checks. The interrupt uses Walsh
symmetry. No packing, complexity claim or real comparison service.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import sumprod


def walsh(n):
    return [[1 - 2*((i & j).bit_count() % 2) for j in range(n)] for i in range(n)]


def norm2(v):
    return sumprod(v, v)


def gram(B):
    n = len(B)
    return [[(sumprod(x, y) - n*(i == j))//2 for j, y in enumerate(B)]
            for i, x in enumerate(B)]


def difference(B, A):
    return [[(b-a)//2 for a, b in zip(x, y)] for x, y in zip(A, B)]


def dyadic(x):
    return 1 << (int(x).bit_length()-1) if x >= 1 else Q(1, 2)


def projection(R, D, K):
    # Residual columns of R. Check each greedy decrease in Frobenius norm.
    n = len(R)
    cols = [list(map(Q, col)) for col in zip(*R)]
    energies = [0]*n
    while any(map(any, cols)):
        def ratio(v):
            return sum(sumprod(v, u)**2 for u in cols)/norm2(v) if any(v) else 0

        b = max(cols, key=ratio)
        drop = ratio(b)
        if drop * 128**4 * 16*K*K < n*n:
            assert sum(sumprod(u, v)**2 for u in cols for v in cols)*128**4 <= n**4
            break
        before = sum(map(norm2, cols))
        for i, row in enumerate(D):
            energies[i] += sumprod(row, b)**2/norm2(b)
        coeffs = [sumprod(v, b)/norm2(b) for v in cols]
        cols = [[x-c*y for x, y in zip(v, b)] for v, c in zip(cols, coeffs)]
        assert before - sum(map(norm2, cols)) == drop
    return energies


def candidates(row, cap):
    n = len(row)
    # Zero padding puts every singleton at the same depth, even at n=12.
    power = 2*(2*n - 1).bit_length()
    terms = [(8*y)**power for y in row]
    level = [(0, 1 << (n - 1).bit_length())]
    while level:
        passed = [(a, b) for a, b in level if sum(terms[a:b]) >= (3*n)**power]
        if len(passed) > cap:
            return set()
        if level[0][1]-level[0][0] == 1:
            return {a for a, b in passed}
        level = [child for a, b in passed for child in ((a, (a+b)//2), ((a+b)//2, b))]
    return set()


def repair(A, B, genuine, initial=(), compare=True):
    """Frozen passes. initial can supply an adversarial subset of correct patches."""
    n = len(A)
    ids = range(n)
    G, R = gram(B), gram(list(zip(*B)))
    assert not any(map(any, gram(A))) and (not genuine or not any(map(any, G)))
    D = difference(B, A)
    e = list(map(norm2, D))
    K = max(1, (sum(e)+n-1)//n)
    L = A if genuine else B
    F = [[sumprod(x, y) for y in L] for x in D]
    for i in ids:
        for a in ids:
            assert F[i][a] == (-sumprod(B[i], D[a]) if genuine else
                               G[i][a]-sumprod(A[i], D[a]))
    P = projection(R, D, K)
    fixed = [2**20 * (K*Q(norm2(G[i]), n) + K*K*P[i]) for i in ids]
    C = [row.copy() for row in B]
    for i, j in initial:
        assert D[i][j]
        C[i][j] = A[i][j]
    groups, charges, events = {}, [], set()

    def partial(i, I, j):
        return sum(F[i][a]*L[a][j] for a in I)

    while True:
        start = difference(B, C)
        w = [fixed[i]+norm2(start[i]) for i in ids]
        stored = {}
        for t in sorted({dyadic(x) for x in w if x >= Q(1, 2)}):
            U = [a for a in ids if w[a] < t]
            I = [a for a in ids if w[a] >= t]
            known, left = difference(B, C), difference(C, A)
            H = [[R[h][j]-sum(known[a][h]*B[a][j] for a in U)
                  for j in ids] for h in ids]
            risk = set() if genuine else {
                j for j, col in enumerate(zip(*H)) if 1024*t*norm2(col) > n*n}
            for i in I:
                if w[i] >= 2*t:
                    continue
                Y = []
                for j in ids:
                    if genuine:
                        z = -sum(sumprod(B[i], known[a])*C[a][j] for a in U)
                        residual = sum(-sumprod(B[i], left[a])*A[a][j] +
                                       2*sumprod(B[i], known[a])*left[a][j] for a in U)
                        check = n*D[i][j]-residual
                    else:
                        z = sum((G[i][a]-sumprod(B[i], known[a]))*B[a][j] for a in U)
                        check = (n*D[i][j] + 2*sum(D[i][h]*H[h][j] for h in ids)
                                 + sum(sumprod(A[i], left[a])*B[a][j] for a in U))
                    Y.append(partial(i, I, j)+z)
                    assert Y[-1] == check
                stored[i] = Y
                hits = candidates(Y, 2**15*K*K*4*t)
                for j in hits | risk:
                    if C[i][j] != A[i][j]:
                        events.add("risk only" if j not in hits else
                                   "moment only" if j not in risk else "both")
                        C[i][j] = A[i][j]

        pair = next(((i, j) for i, j in combinations(ids, 2) if sumprod(C[i], C[j])), None)
        if pair:
            events.add("bad Gram")
            p = next(i for i in pair if C[i] != A[i])
        else:
            if not compare or C == A:
                return charges, events, C
            events.add("comparison")
            p = next(i for i in ids if C[i] != A[i])

        while 2*w[p] >= e[p]:
            t = dyadic(w[p])
            U = [a for a in ids if w[a] < t]
            lower = [a for a in U if sumprod(C[a], A[p])]
            if lower:
                events.add("product")
            else:
                assert genuine
                # Check every allowed choice of j, including ties.
                for j in ids:
                    if 4*abs(stored[p][j]-n*D[p][j]) <= n:
                        continue
                    h = j
                    if any(C[a][j] != A[a][j] for a in U):
                        events.add("column")
                    else:
                        events.add("correlation")
                        corr = [sum(C[a][b]*A[a][j] for a in U)-n*(b == j)
                                + sum(A[a][b]*A[a][j] for a in ids if a not in U)
                                for b in ids]
                        assert all(corr[b] == sum((C[a][b]-A[a][b])*A[a][j] for a in U)
                                   for b in ids)
                        h = max((b for b in ids if D[p][b]), key=lambda b: abs(corr[b]))
                        assert abs(corr[h])*16*e[p] > 3*n
                    found = [a for a in U if C[a][h] != A[a][h]]
                    assert found
                    lower.extend(found)
            p = lower[0]
            assert w[p] < t and C[p] != A[p]

        d = e[p]
        scale = 16*K if genuine else 4096*K*K
        t = dyadic(max(1, d//scale))
        I = groups.setdefault(t, set())
        unseen = [j for j in ids if D[p][j] and not start[p][j]]
        assert 2*len(unseen) > d and all(2*abs(partial(p, I, j)) < n for j in unseen)
        fresh = {a for a in ids if abs(F[p][a]) >= t and
                 (genuine or 2*abs(G[p][a]) <= abs(F[p][a]))} - I
        mass = sum(e[a] for a in fresh)
        assert all(2*e[a] >= t for a in fresh)
        assert mass*(16 if genuine else 512*K) >= n
        charges.append((t, mass))
        I.update(fresh)
        E = 2*scale*t
        for i in ids:
            Y = [partial(i, I, j) for j in ids]
            assert norm2(Y) <= (15*n*K)**2*e[i]
            hits = candidates(Y, 2**15*K*K*E)
            if e[i] <= E:
                assert all(j in hits for j in ids if 2*abs(Y[j]) >= n)
            for j in hits:
                C[i][j] = A[i][j]
        C[p] = A[p].copy()


def passes():
    def run(n, changes, genuine, initial=(), compare=True):
        A = walsh(n)
        B = [row.copy() for row in A]
        for i, j in changes:
            B[i][j] *= -1
        charges, events, C = repair(A, B, genuine, initial, compare)
        assert C == A if compare else not any(map(any, gram(C)))
        return charges, events, difference(C, A)

    # Two disjoint signals on the same scale, then different scales.
    assert run(8, [(i, j) for i in (0, 1) for j in range(8)], True)[0] == [(1, 8)]*2
    mixed = [(0, j) for j in range(64)] + [(i, j) for i in range(4, 8)
                                          for j in range(0, 64, 4)]
    charges = run(64, mixed, True)[0]
    assert charges == [(2, 64), (1, 64)]
    print("genuine (scale, new degree sum)", charges)

    # At order 12 an unpadded interval tree can lose column 2 when
    # another branch first reaches a singleton. Check a full switch.
    squares = {a*a % 11 for a in range(1, 11)}
    A = [[1 if i*j == 0 or (i-j) % 11 in squares else -1
          for j in range(12)] for i in range(12)]
    B = [row[:2] + [-row[2]] + row[3:] for row in A]
    assert not any(map(any, gram(A))) and not any(map(any, gram(B)))
    for genuine in (True, False):
        assert repair(A, B, genuine)[2] == A

    # A single patch on a minimum rectangle. The first product descends.
    for genuine in (True, False):
        trade = [(i, j) for i in range(4) for j in (0, 4)]
        assert "product" in run(8, trade, genuine, [(0, 0)])[1]

    # A signed, permuted Walsh predictor. Row zero has changes at 4 and 6.
    # The first product vanishes. Column 4 works directly, 6 needs a correlation.
    A = walsh(8)
    B = [[A[i][j]*(-1 if k in (0, 1, 6, 7) else 1)
          for k, j in enumerate((6, 2, 3, 0, 1, 4, 7, 5))]
         for i in (3, 7, 4, 5, 6, 0, 2, 1)]
    initial = [(i, j) for i in (2, 3, 6, 7) for j in range(8) if A[i][j] != B[i][j]]
    _, events, C = repair(A, B, True, initial+[(0, 4)])
    assert C == A and {"bad Gram", "column", "correlation"} <= events
    print("descent via product, direct column and correlation passed")

    # A genuine residual survives Gram acceptance. Duplicate one row and
    # negate a disjoint one. Full comparison forces another low step.
    changes = [(0, j) for j in (1, 3)] + [(2, j) for j in range(4)]
    left = run(4, changes, False, compare=False)[2]
    assert list(map(norm2, left)) == [0, 0, 4, 0]
    assert run(4, changes, False)[0] == [(1, 4)]
    assert not any(map(any, run(4, [(0, 0)], False, compare=False)[2]))

    # Risk alone catches (0,0). In a different fixture a duplicated column
    # leaves a negated column outside the risky set for the moment test.
    assert "risk only" in run(4, [(0, 0), (0, 1), (1, 0), (2, 0)], False)[1]
    changes = [(i, 0) for i in (1, 3, 5, 7)] + [(i, 2) for i in range(8)]
    assert "moment only" in run(8, changes, False)[1]
    print("general risk-only and moment-only repairs, Gram residual degrees", list(map(norm2, left)))


def exhaustive():
    # Every order-four sign predictor within distance n of a fixed Walsh.
    A = walsh(4)
    count = residuals = 0
    for d in range(5):
        for flips in combinations(product(range(4), repeat=2), d):
            B = [row.copy() for row in A]
            for i, j in flips:
                B[i][j] *= -1
            _, _, C = repair(A, B, False, compare=False)
            assert not any(map(any, gram(C)))
            assert C == (B if not any(map(any, gram(B))) else A)
            count += 1
            if C != A:
                residuals += 1
                assert d == 4 and repair(A, B, False)[2] == A
    assert (count, residuals) == (2517, 52)
    print("order-four predictors, unequal Gram stops", count, residuals)


def interrupt():
    # Symbolic general-sign trace with the actual constants and rank zero.
    # Negate both row and column zero of Walsh, leaving their intersection.
    # B is genuine. D has -1 on the two arms. Distinguish zero vs nonzero
    # indices, represented by 0 and 1. Verify the compressed formulas first.
    def blocks(n):
        # Sums of B rows over each class, evaluated at columns 0 and 1.
        sums = [[1, -1], [1-n, -1]]
        # F = D B^T. The zero row sums over all nonzero columns.
        F = [[n-1, 1], [-1, 1]]
        return sums, F

    A = walsh(8)
    B = [[a*(-1)**((i == 0) + (j == 0)) for j, a in enumerate(row)]
         for i, row in enumerate(A)]
    sums, F = blocks(8)
    for i, j in product(range(8), repeat=2):
        assert sumprod(difference(B, A)[i], B[j]) == F[int(i != 0)][int(j != 0)]
        assert sum(row[j] for row in B[1:]) == sums[1][int(j != 0)]

    n, K = 2**55, 2
    sums, F = blocks(n)
    H = 128 * 2**28 * K**3
    d = [n-1, 1]
    assert d[0]+(n-1)*d[1] <= n*K

    def propose(i):
        t = dyadic(max(1, d[i]//(4096*K*K)))
        return t, 8192*K*K*t, {a for a in (0, 1) if abs(F[i][a]) >= t}

    # Full comparison may report (1,0). The proposal includes every row.
    # A valid panel can include zero: XOR-translate its first point to zero.
    # Each pair of columns multiplies to a signed Walsh character, so all
    # deviations from the full means retain their absolute values.
    t, E, first = propose(1)
    assert first == {0, 1} and d[0] > 2*H*E
    # Frozen priorities are zero. Interrupt without committing first.
    u, bound, second = propose(0)
    assert u > t and second == {0} and d[0] <= bound
    # Even allowing n/16 entry error, only row zero passes a singleton.
    assert min(abs(F[0][0]*x) for x in sums[0]) - n//16 > 3*n//8
    assert max(abs(F[1][0]*x) for x in sums[0]) + n//16 < 3*n//8
    # After patching row zero, C_0.C_1 = -2. On restarting from row one
    # the priority filter now omits zero. The other rows suffice at (1,0).
    w = [d[0], 0]
    retained = {a for a in first if w[a] <= H*E}
    assert retained == {1} and d[1] <= E
    assert abs(F[1][1]*sums[1][0]) - n//16 > 3*n//8
    print("symbolic interrupt scales, retained classes after restart", t, u, retained)


def screen(A, B, T):
    """Check (1) and the public moment screen on full support with K=1."""
    n = len(B)
    D = difference(B, A)
    e = list(map(norm2, D))
    assert sum(e) <= n
    R = gram(list(zip(*B)))
    BR = [[sumprod(x, y) for y in R] for x in B]
    for i, row in enumerate(A):
        u = [sumprod(row, y) for y in B]  # n U
        assert sum(map(abs, u)) <= 3*n
        for j, col in enumerate(zip(*B)):
            assert n*row[j] == sumprod(u, col) - 2*BR[i][j] + 4*sumprod(D[i], R[j])
    lam = []
    for col in R:
        a = 1
        while (n*a)**2 < T*norm2(col):
            a *= 2
        lam.append(a)
    q, unit = (2*n - 1).bit_length(), max(lam)
    keep = []
    for i, row in enumerate(BR):
        scaled = [abs(x)*unit//a for x, a in zip(row, lam)]
        if sum(x**(2*q) for x in scaled) <= n*(4*n*unit)**(2*q):
            keep.append(i)
            assert max(scaled) <= 8*n*unit
        if e[i] <= T:
            assert i in keep and max(scaled) <= 4*n*unit
    return R, BR, lam, keep


def sparse_action():
    # A short run of the exact conditional choices. Check (2) directly
    # because k=9 is far below the sufficient trial bound.
    n, T = 16, 4
    A = walsh(n)
    B = [r.copy() for r in A]
    for row in B:
        row[0] = row[1]
    B[1] = B[0].copy()
    R, BR, lam, keep = screen(A, B, T)
    assert lam == [2, 2]+[1]*14 and len(keep) == n
    v = [Q((-1)**(j % 3), 512) for j in range(n)]
    v[0] = Q(1)
    Z, k, eps, M = sum(lam), 9, Q(1, 8), 4
    eta = eps/16
    scalar = B + [[Q(z, n) for z in BR[i]] for i in keep]

    # K=1. Scalar tests divided by T and vector by sqrt(T).
    def tests(h):
        return ([sumprod(r, h)/T for r in scalar],
                [sumprod(r, h)/(2*n) for r in R])

    trials, xs, ys = [], [], []
    for j, a in enumerate(lam):
        trial = [Q(0)]*n
        trial[j] = Z*v[j]/a
        trials.append(trial)
        u, r = tests(trial)
        assert max(map(abs, u)) <= M and norm2(r) <= M*M
        x, y = tests([b-c for b, c in zip(trial, v)])
        xs.append(x)
        ys.append(y)
    assert all(sumprod(col, lam) == 0 for tests_ in (xs, ys) for col in zip(*tests_))
    variance = sumprod(lam, list(map(norm2, ys)))/Z
    plus = minus = [Q(1)]*len(scalar)
    s = total = [Q(0)]*n
    for _ in range(k):
        # Difference in conditional expectation, including one less future
        # vector variance, multiplied by M^2. Future scalar factors have mean one.
        weights = [a-b for a, b in zip(plus, minus)]
        scores = [eta*sumprod(weights, x)/16 + Q(n, k)*(2*sumprod(s, y)+norm2(y)-variance)
                  for x, y in zip(xs, ys)]
        assert sumprod(scores, lam) == 0
        j = scores.index(min(scores))
        plus = [a*(1+eta*x/(16*M*M)) for a, x in zip(plus, xs[j])]
        minus = [a*(1-eta*x/(16*M*M)) for a, x in zip(minus, xs[j])]
        s = [a+b for a, b in zip(s, ys[j])]
        total = [a+b for a, b in zip(total, trials[j])]

    h = [a/k-b for a, b in zip(total, v)]
    x, y = tests(h)
    assert max(map(abs, x)) <= eta and norm2(y) <= eta**2
    error = max(abs(sumprod(row, h)) for row in A)
    used = sum(bool(a) for a in total)
    assert 0 < used <= k < n and 0 < error <= eps*T < max(abs(sumprod(r, v)) for r in A)
    print("action support, sample support, peak error", n, used, error)


def panel():
    # Walsh signs of a quadratic on four bit pairs. At scale one, row zero
    # violates even the 2(K+3) uniform bound on retained entries.
    n = 256
    A = walsh(n)
    B = [row.copy() for row in A]
    for i in range(n):
        if (i & (i >> 1) & 0x55).bit_count() % 2:
            B[0][i] = B[i][0] = -1
    D = difference(B, A)
    _, BR, lam, keep = screen(A, B, 1)
    bad = Q(abs(BR[0][0]), n*lam[0])
    assert norm2(D[0]) == 120 and bad > 8 and keep == list(range(1, n))

    # I has eight rows. Deleting its first index gives accuracy 2/8,
    # which equals n/(128 E |I|) for E=1. Verify every public mean.
    I, sample = range(8), range(1, 8)
    m, k = len(I), len(sample)
    cols = list(zip(*B[:m]))
    assert all(4*abs(m*sumprod(x[1:], y[1:])-k*sumprod(x, y)) <= m*k
               for x in cols for y in cols)
    # The sampled D rows need just column 0 of A. Compute the estimated
    # columns of F from G and check against the direct population product.
    assert all(not any(D[a][1:]) for a in sample) and any(D[a][0] for a in sample)
    G = gram(B)
    errors = []
    for i in range(n):
        f = [sumprod(D[i], B[a]) for a in I]
        estimate = [G[i][a]-A[i][0]*D[a][0] for a in sample]
        assert estimate == f[1:]
        errors.append(max(abs(m*sumprod(estimate, x[1:])-k*sumprod(f, x)) for x in cols))
    peak = Q(max(errors[1:]), k)
    assert 0 < peak <= Q(n, 128) and errors[0] > k*n//16
    print("screened ratio, panel error on required rows, excluded row error",
          bad, peak, Q(errors[0], k))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert candidates([0, 0, 12] + [0]*9, 2**15) == {2}
    passes()
    exhaustive()
    interrupt()
    sparse_action()
    panel()
