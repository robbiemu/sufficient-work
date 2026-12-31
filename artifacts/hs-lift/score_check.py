"""Exact n=16 examples for score.md, without asymptotic conclusions.

Run python3 -B artifacts/hs-lift/score_check.py from the repository root.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from bent_check import budget_squared, chi, peak, walsh


def masks():
    # The kernel H of y is uniform. For fixed H all other linear coordinates
    # have the form (Ax + By, Cy) with A,C invertible. This just reindexes
    # the permutation by A^T and C, and absorbs the By term into epsilon.
    planes = {tuple(sorted((0, a, b, a ^ b))) for a, b in combinations(range(1, 16), 2)}
    assert len(planes) == 35
    counts = Counter()
    for H in planes:
        # Any ordering of the three nonzero points is a linear labeling.
        K = next(P for P in planes if set(H).intersection(P) == {0})
        for pi in permutations(range(4)):
            for epsilon in product((-1, 1), repeat=4):
                q = [0]*16
                for x, y in product(range(4), repeat=2):
                    q[H[x] ^ K[y]] = epsilon[y]*chi(x, pi[y])
                counts[tuple(q)] += 1
    assert len(counts) == 896 and set(counts.values()) == {15}
    assert all(peak(q) == 4 for q in counts)
    print("n=16 reduced seeds", sum(counts.values()), "distinct masks", len(counts),
          "multiplicity", 15, "Walsh peak", 4)
    return list(counts)


def derivatives(words):
    # For e = 8 the quotient labels are 0,...,7. Four distinct labels
    # lift to a three-flat (augmented rank 4) exactly when their XOR is zero.
    rows = [[q[x]*q[x ^ 8] for x in range(8)] for q in words]
    assert all(sum(row) == 0 for row in rows)
    moments = Counter()
    for a, b, c, d in combinations(range(8), 4):
        rank = 4 if a ^ b ^ c ^ d == 0 else 5
        total = sum(row[a]*row[b]*row[c]*row[d] for row in rows)
        moments[rank, Fraction(total, len(rows))] += 1
    assert moments == {(4, 1): 14, (5, Fraction(-1, 7)): 56}
    mean = sum(v*count for (_, v), count in moments.items()) / 70
    assert mean == Fraction(3, (8-1)*(8-3))
    print("derivative mean over four distinct points", mean,
          "rank 4: 14 at 1, rank 5: 56 at -1/7")


def scores(words):
    # The tests are the Walsh modulations of f. For Z = ff^T every
    # nonzero displacement already has zero mean, so A = Z - I.
    n = 16
    f = [chi(t >> 2, t & 3) for t in range(n)]
    assert all(sum(f[t]*f[t ^ e] for t in range(n)) == 0 for e in range(1, n))
    hist = Counter()
    for q in words:
        responses = walsh(a*b for a, b in zip(f, q))
        hist[responses[0]**2 - n, max(map(abs, responses))] += 1
    assert hist == {(-16, 8): 360, (-16, 16): 30, (0, 4): 384,
                    (48, 8): 120, (240, 16): 2}
    print("(centered score, test peak) counts", dict(sorted(hist.items())))
    moments = [Fraction(sum(F**k*count for (F, _), count in hist.items()), len(words))
               for k in (1, 2, 4)]
    norm_sq = n*(n-1)
    assert moments == [0, Fraction(2*n, n-2)*norm_sq, Fraction(57016320, 7)]
    print("score moments of orders 1, 2, 4", *moments)

    lo, hi = budget_squared(n, n)
    assert 8**2 < lo < hi < 16**2
    linear = sum(c for (_, p), c in hist.items() if p*p <= lo)
    score = sum(c for (F, _), c in hist.items() if F <= 0)
    joint = sum(c for (F, p), c in hist.items() if F <= 0 and p*p <= lo)
    assert (linear, score, joint) == (864, 774, 744)
    print("pass counts for linear tests, score, both", linear, score, joint)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are checked.")
    words = masks()
    derivatives(words)
    scores(words)
