"""Finite checks for panel.md. Run python3 -B artifacts/hs-cube/panel_check.py.

Dense tables verify the witnesses and simulate products. The small Walsh
example checks the correction algebra separately, with a chosen threshold.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, count
from math import isqrt, prod


def parity(x, y):
    return (x & y).bit_count() % 2


def word(bits):
    return sum(b << k for k, b in enumerate(bits))


def eliminate(labels, pool, rhs):
    """Greedy basis and solution on it. RHS words solve several systems at once."""
    pivots = {}
    for j in pool:
        a, b = labels[j], rhs(j)
        while a:
            k = a.bit_length()-1
            if k not in pivots:
                pivots[k] = a, b, j
                break
            u, v, _ = pivots[k]
            a, b = a ^ u, b ^ v
    x = [0]*max(labels).bit_length()
    for k in sorted(pivots):
        a, b, _ = pivots[k]
        for t in range(k):
            if a >> t & 1:
                b ^= x[t]
        x[k] = b
    return [j for _, _, j in pivots.values()], x


def panel(labels, T):
    active = list(range(len(labels)))
    while True:
        pool = active
        bases = []
        for _ in range(T):
            frame, _ = eliminate(labels, pool, lambda j: 0)
            if bases and len(frame) < len(bases[0]):
                active = pool
                break
            bases.append(frame)
            pool = [j for j in pool if j not in frame]
        else:
            E = set(range(len(labels))).difference(active)
            assert len(E) <= max(labels).bit_length()**2*T
            assert len(set().union(*bases)) == T*len(bases[0])
            return bases, E


def votes(labels, frames, rhs):
    return Counter(word(eliminate(labels, f, rhs)[1]) for f in frames)


def packed(labels, masks):
    """Sum packed signs for one coefficient, then recover all one-counts."""
    primes = []
    for p in count(2*len(masks)+1):
        if all(p % q for q in range(2, isqrt(p)+1)):
            primes.append(p)
            if len(primes) == len(labels):
                break
    Q = prod(primes)
    codes = [(Q//p)*pow(Q//p, -1, p) for p in primes]
    factors = [sum(c*(-1)**parity(y, 1 << k) for c, y in zip(codes, labels))
               for k in range(max(labels).bit_length())]
    total = sum(prod(v for k, v in enumerate(factors) if a >> k & 1) for a in masks)
    residues = [total % p for p in primes]
    return [(len(masks)-(z if 2*z <= p else z-p))//2 for z, p in zip(residues, primes)]


def distance(line, labels):
    # Exhaustive only as an independent check on each small certificate.
    return min(sum(parity(c, y) != b for b, y in zip(line, labels))
               for c in range(1 << max(labels).bit_length()))


def learning():
    r, b = 3, 1
    h = (r+1)*b
    T = 8*h
    # Include a tie and split votes on both sides of the threshold.
    masks = [1]*9+[3]*7+[6]*11+[7]*5
    counts = packed(range(8), masks)
    assert counts == [sum(parity(y, a) for a in masks) for y in range(8)]
    assert min(counts) < T//2 < max(counts) and T//2 in counts
    # Seven copies of the third direction survive the novelty threshold
    # but cannot supply T bases. Both axes have one error per line.
    latent = [1, 2]+[4]*7+[1, 2, 3, 0]*80
    I = range(len(latent))
    A = [[parity(x, y) ^ (i == j) for j, y in enumerate(latent)]
         for i, x in enumerate(latent)]
    W, G = [0, 2], [0, 2]
    # Symmetry lets us check both initial lists at once.
    assert distance(A[0], [0]*len(I)) > h and distance(A[2], A[0]) > h
    for expected in ("row", "column", "done"):
        w = [word(A[i][j] for i in W) for j in I]
        g = [word(A[i][j] for j in G) for i in I]
        F, EW = panel(w, T)
        B, EG = panel(g, T)
        assert EW and EG and len(F[0]) == len(W)-1 and len(B[0]) == len(G)-1
        H, R = h+len(EW), len(EG)+4*r*h

        # Fit W-frame columns using only the cross with G-frame rows.
        fit = {}
        for j in sorted(set().union(*F)):
            c, hits = votes(g, B, lambda i: A[i][j]).most_common(1)[0]
            fit[j] = c
            if distance([row[j] for row in A], g) <= h:
                assert hits >= T-h
                assert sum(parity(g[i], c) != A[i][j] for i in I if i not in EG) <= h
        masks = [eliminate(w, f, fit.get)[1] for f in F]
        counts = [packed(g, col) for col in zip(*masks)]
        pred = [word(2*c > T for c in row) for row in zip(*counts)]
        for i in I:
            dense = votes(w, F, lambda j: parity(g[i], fit[j]))
            assert [col[i] for col in counts] == [
                sum(n for x, n in dense.items() if x >> k & 1) for k in range(len(W))]

        # Compare products on four sign inputs, including the discarded side.
        tests = [[(-1)**parity(c, y) for y in latent] for c in range(4)]
        failed = []
        for i in I:
            guess = [0 if j in EW else parity(pred[i], w[j]) for j in I]
            delta = [2*(a-b) for a, b in zip(A[i], guess)]
            if any(abs(dot(delta, test)) > 2*H for test in tests):
                assert sum(a != b for a, b in zip(A[i], guess)) > H
                failed.append(i)
                if expected == "done":
                    c, hits = votes(w, F, A[i].__getitem__).most_common(1)[0]
                    assert hits >= T-h and c != pred[i]
                    guess = [0 if j in EW else parity(c, w[j]) for j in I]
            if expected == "done":
                assert sum(a != b for a, b in zip(A[i], guess)) <= H
        if expected == "done":
            assert 0 < len(failed) <= R
            break
        assert len(failed) > R
        mismatches = Counter()
        for i in failed[:R+1]:
            c, hits = votes(w, F, A[i].__getitem__).most_common(1)[0]
            if 4*hits < 3*T or c == pred[i]:
                assert expected == "row" and distance(A[i], w) > h
                W.append(i)
                break
            if i not in EG:
                bad = [j for j in fit if A[i][j] != parity(g[i], fit[j])]
                assert 4*len(bad) >= T
                mismatches.update(bad)
        else:
            assert expected == "column" and sum(mismatches.values()) > h*len(fit)
            j, errors = mismatches.most_common(1)[0]
            assert errors > h and distance([row[j] for row in A], g) > h
            G.append(j)
    print("row and column extensions passed, discarded sizes", len(EW), len(EG),
          "row repairs", len(failed))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def correction():
    # A nonlinear half avoids parallel restricted rows. Keep just live coordinates.
    n, k = 32, 16
    A = [[(-1)**parity(i, j) for j in range(n)] for i in range(n)]
    assert all(dot(a, b) == 0 for a, b in combinations(A, 2))
    J = [j+16*((j & 3 == 3) ^ (j & 12 == 12)) for j in range(k)]
    T = [[Fraction(row[j], 4) for j in J] for row in A]
    mu = max(abs(dot(a, b)) for a, b in combinations(T, 2))
    assert mu == Fraction(1, 4) and all(dot(a, a) == 1 for a in T)
    s = [(-1)**(j & 3 == 3) for j in J]
    model = [row.copy() for row in T]
    for i, j in [(0, 0), (0, 1), (16, 0), (16, 1), (5, 1)]:
        model[i][j] *= -1
    y, p = ([dot(a, s) for a in rows] for rows in (T, model))
    w = [Fraction((i == 0)+7*(i == 1)+24*(i == 4), 32) for i in range(n)]
    a, nu = Fraction(1, 128), Fraction(1, 16)
    predicted = dot(w, [v*v for v in p])
    assert dot(y, y) == n and predicted-a*dot(p, p) <= 1-a*n

    e = Fraction(1, 2)
    residual = [u-v if abs(u-v) > e else 0 for u, v in zip(y, p)]
    F = [i for i, v in enumerate(residual) if v]
    assert F == [0, 16]
    E = sum(map(abs, residual))
    D = max(map(abs, p))
    L = len(F)*D**2+(2*e+e**2)*n  # sum |y| <= n by Cauchy-Schwarz
    assert sum(y[i]**2 for i in F) <= n-dot(p, p)+L <= (1-predicted)/a+L
    x = [v-dot(col, residual) for v, col in zip(s, zip(*T))]
    z = [dot(row, x) for row in T]
    assert max(abs(v-u) for v, u in zip(x, s)) <= E/4
    assert max(abs(v-u) for v, u in zip(z, p)) <= e+mu*E
    # Scale into both boxes and check the off-diagonal score on this face.
    move = [v/2 for v in x]
    assert max(map(abs, move)) <= 1 and max(map(abs, z)) <= 2
    length = dot(move, move)
    score = k*dot(w, [dot(row, move)**2 for row in T])-length
    assert length >= k/8 and 0 < score <= 2*nu*length
    print("Walsh half, squared length", length, "score quotient", score/length)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    learning()
    correction()
