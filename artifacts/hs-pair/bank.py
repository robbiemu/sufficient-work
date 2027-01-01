"""Run python3 -B artifacts/hs-pair/bank.py (Python 3.10+).

Exact packed arithmetic and score checks, floating-point moment checks.
The small bank has known blocks. Exhausting the block and free signs tests
the two moment interfaces, without running the Walsh selector or gradual walk.
"""

from fractions import Fraction
from itertools import product
from math import cosh, exp, isclose, log, prod, sqrt, tanh


def W(i, j):
    return (-1)**(i & j).bit_count()


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def floor_ratio(a, b, lo, hi):
    assert lo*b <= a < hi*b
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid*b <= a:
            lo = mid
        else:
            hi = mid
    return lo


def gram(R, weights, Z):
    h = len(R[0])
    powers = [Z**k for k in range(h*h)]
    value = sum(w*dot(row, powers[:h])*dot(row, powers[::h])
                for w, row in zip(weights, R))
    G = [[0]*h for _ in range(h)]
    for index in reversed(range(h*h)):
        p = powers[index]
        a = floor_ratio(2*value+p, 2*p, -Z//4, Z//4)
        k, j = divmod(index, h)
        assert a == sum(w*row[j]*row[k] for w, row in zip(weights, R))
        G[j][k] = a
        value -= a*p
    assert value == 0
    return G


def choose(A, free, v, d):
    """Check packed halving against direct sums over retained columns."""
    t, h, H = len(A), len(free), 32*d*d
    I, u = range(t), t-h
    v = list(map(Fraction, v))
    V = sum(v)
    squares = [[sum(A[y][j]*A[Y][j] for j in I if j not in free)**2
                for y in I] for Y in I]
    K = [dot(row, v) for row in squares]
    assert sum(K) == t*u*V
    if not V or not h:
        Y = min(I, key=v.__getitem__)
        assert K[Y] == min(K)
        return Y, K, None

    q = [floor_ratio(H*x, V, 0, H+1) for x in v]
    rounded = [dot(row, q) for row in squares]
    assert all(0 <= H*k-V*r <= t*u*u*V for k, r in zip(K, rounded))
    R = [[row[j] for j in free] for row in A]
    Z = 1 << (4*t*H).bit_length()
    P = gram(R, q, Z)

    def score(U):
        T = gram(R, [int(y in U) for y in I], Z)
        trace = sum(P[j][k]*T[k][j] for j in range(h) for k in range(h))
        result = (t*t-2*t*h)*sum(q[y] for y in U)+trace
        assert result == sum(rounded[y] for y in U)
        return result

    U = I
    while len(U) > 1:
        n = len(U)//2
        U = min((U[:n], U[n:]), key=score)
    Y = U[0]
    assert t*rounded[Y] <= sum(rounded)
    assert H*(K[Y]-u*V) <= t*u*u*V
    return Y, K, rounded


def score_checks():
    A = [[W(y, j) for j in range(4)] for y in range(4)]
    assert choose(A, [0], (2, 1, 4, 3), 4)[:2] == (1, [26, 18, 42, 34])
    Y, K, rounded = choose(A, [0, 1], (515, 509, 511, 513), 4)
    assert rounded == [1020]*4 and Y == 0 and K[Y] == 4104 > sum(K)/4 == 4096
    count = 0
    for t in (2, 4, 8):
        I = range(t)
        A = [[W(y, j)*W(1, y)*W(3, j) for j in I] for y in I]
        for mask in range((1 << t)-1):
            free = [j for j in I if mask >> j & 1]
            for v in ([0]*t, [1]+[0]*(t-1), [(y+2)**3 for y in I]):
                choose(A, free, v, t)
                count += 1
    print("row searches", count, "plus two examples, rounded tie 1020, true 4104 > 4096")


def largest(block):
    classes = {}
    for j, col in enumerate(zip(*block)):
        s = next((1 if x > 0 else -1 for x in col if x), 1)
        classes.setdefault(tuple(s*x for x in col), {})[j] = s
    return max(classes.items(), key=lambda pair: len(pair[1]))


def bank():
    B, t, m = 4, 4, 3
    d = B*t
    I, J = range(m), range(t)
    D = log(4*m*d)
    rate = sqrt(2*D)
    A = [[[W(y ^ b, j)*W(b+1, j)*W(3, y) for j in J] for y in J] for b in range(B)]
    raw = [[c*W(b+1, j) for b, c in enumerate(row) for j in J]
           for row in ((1, 1, 1, 0), (1, -1, 1, 1), (0, 0, 0, 0))]
    raw[0][0], raw[0][5] = 9, 2
    raw[1][1], raw[1][10] = -3, 3
    norms = [sqrt(dot(row, row)) or 1 for row in raw]
    x = [[a/n for a in row] for n, row in zip(norms, raw)]
    classes = [largest([row[b*t:b*t+t] for row in x]) for b in range(B)]
    free = [b*t+j for b, (_, tau) in enumerate(classes) for j in J if j not in tau]
    assert free == [0, 1, 5, 10]
    f = [sum(row[j]**2 for j in free) for row in x]
    assert all(isclose(a, b) for a, b in zip(f, (87/95, 20/32, 0)))

    # g = beta*c^2, including the zero-amplitude case.
    g = []
    for c, tau in classes:
        u = len(tau)
        g.append([(cosh(rate*u*a)-1)/u**2 for a in c])
    r = {(i, y): exp(D*f[i])*prod(1+len(tau)*g[b][i] for b, (_, tau) in enumerate(classes))
         for i in I for y in J}
    assert sum(r.values()) <= m*t*exp(D+0.2)
    Q = {key: [] for key in r}
    copy = [0]*d
    for b, (c, tau) in enumerate(classes):
        old = sum(r.values())
        for i, y in r:
            r[i, y] /= 1+len(tau)*g[b][i]
        v = [sum(r[i, y]*g[b][i] for i in I) for y in J]
        F = [j for j in J if j not in tau]
        Y, _, _ = choose(A[b], F, v, d)
        for j in tau:
            copy[b*t+j] = tau[j]*A[b][Y][j]
        for i, y in r:
            a = c[i]*(t*(Y == y)-sum(A[b][y][j]*A[b][Y][j] for j in F))
            assert isclose(a, sum(x[i][b*t+j]*copy[b*t+j]*A[b][y][j] for j in tau),
                           abs_tol=1e-12)
            Q[i, y].append(a)
            r[i, y] *= cosh(rate*a)
        assert sum(r.values()) <= old*(1+t*t/(32*d*d))

    def outer(word):
        L = [[sum(W(a, b)*word[b]*Q[i, y][b] for b in range(B))
              for a in range(B) for y in J] for i in I]
        return sum(exp(D*f[i])*cosh(rate*z) for i in I for z in L[i]), word, L

    scores = [outer(word) for word in product((-1, 1), repeat=B)]
    assert isclose(sum(s for s, _, _ in scores)/len(scores), B*sum(r.values()))
    best, signs, L = min(scores)
    scale = 2*m*d*exp(D+0.25)
    assert 2*best <= scale
    M = [[W(a, b)*A[b][y][j] for b in range(B) for j in J] for a in range(B) for y in J]
    mask = [s*signs[j//t] for j, s in enumerate(copy)]
    # Zero-pad the normalized restrictions without changing their norms.
    padded = [[a if j in free else 0 for j, a in enumerate(row)] for row in x]
    table = [[a if j in free else 1 for j, a in enumerate(row)] for row in M]
    slope = [[tanh(rate*a) if abs(rate*a) < 2 else 0 for a in row] for row in padded]
    assert slope[0][0] == 0 and slope[1][1] != 0

    def finish(word):
        s = mask[:]
        for j, a in zip(free, word):
            s[j] = a
        total = peak = 0
        for i in I:
            for p, row in enumerate(table):
                z = dot(padded[i], [a*b for a, b in zip(s, row)])
                value = dot(x[i], [a*b for a, b in zip(s, M[p])])
                assert isclose(value, L[i][p]+z, abs_tol=1e-12)
                peak = max(peak, abs(value))
                for e in (-1, 1):
                    w = exp(e*rate*L[i][p]+D*f[i])/scale
                    w *= prod(1+e*row[j]*slope[i][j]*s[j] for j in range(d))
                    assert exp(e*rate*value) <= scale*w*(1+1e-12)
                    total += w
        return total, peak

    results = [finish(word) for word in product((-1, 1), repeat=len(free))]
    assert isclose(sum(w for w, _ in results)/len(results), 2*best/scale)
    total, peak = min(results)
    assert total <= 1 and peak < rate
    print("block words", len(scores), "free words", len(results), "peak", round(peak, 6))


def boundaries():
    for t in (2, 4, 8, 16):
        for k in range(t+1):
            _, tau = largest([[1]*t, [-1]*k+[1]*(t-k)])
            assert t-len(tau) == min(k, t-k)
    rows = [(1, 1, 1, 1), (-1, -1, -1, 1)]
    assert [dot(a, (1, 1, -2, 2)) for a in rows] == [2, 2]
    assert [dot(a, (0, 0, -1, 1)) for a in rows] == [0, 2]
    print("flat releases and high-only ambiguity checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    score_checks()
    bank()
    boundaries()
