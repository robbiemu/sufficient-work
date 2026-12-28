#!/usr/bin/env python3
"""Exact softmax-head ties with at most C cross-sums after a multiplicity test."""
from collections import Counter
from math import gcd
from fractions import Fraction as F
from itertools import product
import json
from random import Random

if __package__:
    from .audit_tc_t2_rational_ties import exact_tie
    from .exact_tc_t2_fallback import _inputs, _rational
else:
    from audit_tc_t2_rational_ties import exact_tie
    from exact_tc_t2_fallback import _inputs, _rational


def eligible(a, b):
    """At a nontrivial tie, the product of histogram contents is divisible by C."""
    left, right = Counter(a), Counter(b)
    c = len(a)
    if len(left)*len(right) > c:
        return False
    return (gcd(*left.values()) * gcd(*right.values())) % c == 0


def sparse_tie(a, b, y, t, h, tau):
    """For rational logits, decide whether the exact real alignment equals tau."""
    a, b, h = _inputs(a, b, y, t, h)
    tau = _rational(tau)
    c = len(a)
    if not h or c == 1:
        return tau == 0
    if tau != h*(int(y == t)-F(1, c)):
        return False
    return eligible(a, b) and exact_tie(a, b, y, t, h, tau)


def checks():
    if not __debug__:
        raise RuntimeError("enable assertions")
    comparisons = ties = 0
    for c in range(1, 5):
        for y in range(min(2, c)):
            t = 0
            for entries in product((-1, 0, 1), repeat=2*c-2):
                a = [0, *entries[:c-1]]
                b = list(entries[c-1:])
                b.insert(y, 0)
                cut = -(int(y == t)-F(1, c))
                hit = sparse_tie(a, b, y, t, -1, cut)
                assert hit == exact_tie(a, b, y, t, -1, cut)
                assert not sparse_tie(a, b, y, t, -1, cut+F(1, 2**100))
                comparisons += 1
                ties += hit
    rng = Random(949)
    for _ in range(512):
        c = rng.randrange(2, 15)
        y, t = rng.randrange(c), rng.randrange(c)
        h = rng.choice([-1, 0, F(1, 3)])
        a = [F(rng.randrange(-2, 6), 7) for _ in range(c)]
        b = [F(rng.randrange(-3, 3), 7) for _ in range(c)]
        cut = h*(int(y == t)-F(1, c))
        assert sparse_tie(a, b, y, t, h, cut) == exact_tie(a, b, y, t, h, cut)
    # Nonuniform ties saturating the cardinality bound at C=4.
    a, b = [0, 0, 1, 1], [0, -1, 0, -1]
    for c in [4, 512, 151936]:
        aa, bb = a*(c//4), b*(c//4)
        assert sparse_tie(aa, bb, 0, 1, -c, 1)
        assert sparse_tie(bb, aa, 1, 0, c, -1)
        aa[-1] = 2
        assert not sparse_tie(aa, bb, 0, 1, -c, 1)
    assert not eligible(range(151936), range(151936))
    # One side has levels 0..m and the other 0,-1. Counts at level i
    # balance its independent and paired contributions on the diagonal.
    for m in range(1, 9):
        counts = [0]*m + [2]
        for i in range(m-1, 0, -1):
            counts[i] = 2*sum(counts[i+1:])
        c = 2*sum(i*n for i, n in enumerate(counts))
        counts[0] = c-sum(counts)
        aa, bb = [], []
        for i, n in enumerate(counts):
            low = n//2+sum(counts[i+1:]) if i else sum(counts[1:])//2
            aa.extend([i]*n)
            bb.extend([-1]*low+[0]*(n-low))
        assert sparse_tie(aa, bb, counts[0]-1, 0, -c, 1)
        assert sparse_tie(aa, bb[::-1], counts[0]-1, 0, -c, 1) == exact_tie(
            aa, bb[::-1], counts[0]-1, 0, -c, 1)
    # Eligible histograms can still disagree after a permutation.
    assert eligible(a, b)
    assert not sparse_tie(a, [0, 0, -1, -1], 0, 1, -4, 1)
    gap = 10**80
    assert sparse_tie([gap+z for z in a], [-gap+z for z in b], 0, 1, -4, 1)
    assert not sparse_tie([0, 0, 1, gap], b, 0, 1, 1, F(-1, 4))
    return dict(anchored=comparisons, ties=ties, random=512, seed=949, multilevel=8, wide=[4, 512, 151936])


if __name__ == "__main__":
    print(json.dumps(checks(), indent=2))
