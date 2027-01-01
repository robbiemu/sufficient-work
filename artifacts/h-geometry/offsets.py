"""Supplied class labels, representatives and block data. Free blocks are last.

Only read() counts as a probe. Dense conditional expectation illustrates sign
selection with offsets. It does not implement the fast packed scan.
"""

from collections import Counter
from decimal import Decimal, localcontext
from functools import lru_cache
from random import Random

from blocks import dot, factor


def prepare(labels, reps, beta, gamma, read):
    t, k = len(reps), len(gamma)
    fixed = [g*read(reps[j//t], j) for j, g in enumerate(gamma)]
    ratio = [read(p, b*t)*fixed[b*t]*gamma[b*t] if b*t < k else 0
             for p, b in enumerate(labels)]
    offsets = [[t*r*x[b] for r, b in zip(ratio, labels)] for x in beta]
    panels = []
    for j in range(k, t*t, t):
        strips = [[read(p, j+v) for v in range(t)] for p in reps]
        signs = [read(p, j)*strips[y][0] for p, y in enumerate(labels)]
        panels.append((j, strips, signs))

    def apply(z):
        out = [sum(z[:k])]*len(labels)
        for j, strips, signs in panels:
            inner = [dot(row, z[j:j+t]) for row in strips]
            for p, y in enumerate(labels):
                out[p] += signs[p]*inner[y]
        return out

    return fixed, offsets, apply


def greedy(bank, columns, fixed, offsets):
    d, m = len(columns), len(bank)
    lam2 = 2*Decimal(4*m*d).ln()
    scale = [(lam2/(dot(x, x) or 1)).sqrt() for x in bank]

    @lru_cache(None)
    def cosh(i, a):
        w = (scale[i]*a).exp()
        return (w+1/w)/2

    def hist(rows):
        return [Counter(map(abs, row)) for row in rows]

    def score(counts):
        return sum(weights[i]*sum(n*cosh(i, a) for a, n in h.items())
                   for i, h in enumerate(counts))

    k = len(fixed)
    weights = [(-scale[i]**2*dot(x[:k], x[:k])/2).exp() for i, x in enumerate(bank)]
    f0 = score(hist(offsets))/(m*d)
    assert f0 < Decimal("0.999")
    # E[q times the free product | prefix]. Future factors average to 1.
    # Each fixed free sign contributes exp(±scale*x)/cosh(scale*x).
    assert all(scale[i]*abs(a) < Decimal("1.99") for i, x in enumerate(bank) for a in x[k:])
    mask = fixed.copy()
    for j in range(k, d):
        for i, x in enumerate(bank):
            weights[i] /= cosh(i, x[j])
        trials = [[[a+s*x[j]*b for a, b in zip(row, columns[j])]
                   for x, row in zip(bank, offsets)] for s in (1, -1)]
        plus, minus = map(hist, trials)
        gap = score(plus)-score(minus)
        assert plus == minus or abs(gap) > Decimal("1e-30")
        take = int(plus != minus and gap > 0)
        mask.append(1-2*take)
        offsets = trials[take]
    assert score(hist(offsets)) < m*d*f0
    return mask, offsets, f0


def spread(x):
    return len(x)*max(a*a for a in x) <= 3*dot(x, x)


def replay(t, e):
    d, k = t*t, t*(t-e)
    rng = Random(20261228+t)
    P, Q = [[factor(t, rng, t == 16) for _ in range(t)] for _ in range(2)]
    order = rng.sample(range(d), d)
    table = [[P[y][a][b]*Q[b][y][v] for b in range(t) for v in range(t)]
             for y, a in (divmod(p, t) for p in order)]
    labels, reps = [p//t for p in order], [order.index(t*y) for y in range(t)]
    gamma = [rng.choice((-1, 1)) for _ in range(k)]
    base = [1, 1, 0, 0] if t == 4 else [1]*(t-e)+[0]*e
    beta = [base, [(-1)**b*a for b, a in enumerate(base)], [0]*t]
    assert all(map(spread, beta))
    other = [1, 2, -2, 3] if t == 4 else [rng.randint(-4, 4) for _ in range(d-k)]
    tails = [[3*a for a in table[0][k:]], other, [0]*(d-k)]
    bank = [[g*x[j//t] for j, g in enumerate(gamma)]+tail for x, tail in zip(beta, tails)]
    probes = []

    def read(p, j):
        probes.append((p, j))
        return table[p][j]

    fixed, offsets, apply = prepare(labels, reps, beta, gamma, read)
    columns = [apply([int(a == j) for a in range(d)]) for j in range(d)]
    mask, totals, f0 = greedy(bank, columns, fixed, offsets)
    assert len(probes) == 2*k+2*e*d and set(mask) <= {-1, 1} and len(mask) == d

    # Independent full-table checks, including artificial columns of B.
    assert all(col == ([1]*d if j < k else [row[j] for row in table])
               for j, col in enumerate(columns))

    def direct(x, signs):
        z = [a*b for a, b in zip(x, signs)]
        return [dot(row, z) for row in table]

    assert offsets == [direct(x, fixed+[0]*(d-k)) for x in bank]
    assert totals == [direct(x, mask) for x in bank]
    peaks = [max(map(abs, row)) for row in totals]
    default = max(map(abs, direct(bank[0], fixed+[1]*(d-k))))
    # 2 ln(12d) = 2 (ln(3/2) + log2(8d) ln 2).
    h = (8*d).bit_length()-1
    assert all(10000*a*a <= 2*(4054+6931*h)*dot(x, x) for a, x in zip(peaks, bank))
    if t == 16:
        assert 10000*default**2 > 2*(4055+6932*h)*dot(bank[0], bank[0])
    print("t", t, "probes", len(probes), "F0", round(f0, 8), "peaks", peaks,
          "first default", default, "free", "".join("+" if s > 0 else "-" for s in mask[k:]))


if __name__ == "__main__":
    bad = [1, 0, 0, 0]
    assert not spread(bad) and len(bad)*sum(a**4 for a in bad) > 3*dot(bad, bad)**2
    with localcontext() as ctx:
        ctx.prec = 60
        replay(4, 1)
        replay(16, 3)
