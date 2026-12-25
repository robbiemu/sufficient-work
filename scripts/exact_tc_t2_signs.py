#!/usr/bin/env python3
"""Cold gradient-sign certificate. Exact rational controls for strict-head-signs.md."""

from collections import Counter
from fractions import Fraction as F
from heapq import nsmallest
import json
from random import Random

if __package__:
    from .exact_tc_t2_fallback import exact_decision
else:
    from exact_tc_t2_fallback import exact_decision


def rational(x):
    if type(x) not in (int, F):
        raise TypeError("use exact integers or Fraction")
    return x


def table(b, t, cap):
    """Retain cap+1 off-label logits ordered by decreasing value, then ID."""
    if type(cap) is not int or cap < 0 or type(t) is not int or not 0 <= t < len(b):
        raise ValueError("invalid cap or validation label")
    return tuple(nsmallest(cap+1, ((-rational(z), i) for i, z in enumerate(b) if i != t)))


def lower(z):
    return max(0, 1 - F(z, 16))**16


def charge(u, v):
    """Upper bound the positive part of exp(u+v)-exp(u)-exp(v), u,v>0."""
    if 3*(u+v) <= 4:
        return 0
    excess = 1 - lower(u) - lower(v)
    if excess <= 0:
        return 0
    z = F(3*(u+v), 2)
    shift = -(-z.numerator // z.denominator)
    if shift > 128:
        return None  # abstain rather than truncate an upper bound
    return (1 << shift) * excess


def sign_screen(classes, h, y, t, top, read, rule="surplus"):
    """Return a strict Boolean decision or None. 'top' must be table(b,t,cap)."""
    rational(h)
    if any(type(i) is not int or not 0 <= i < classes for i in (y, t)):
        raise ValueError("invalid label")
    if rule not in ("linear", "individual", "surplus"):
        raise ValueError("invalid rule")
    if classes == 1 or not h:
        return False
    if y == t:
        return h > 0
    neg_y = next((neg for neg, i in top if i == y), None)
    if neg_y is None:
        return None
    if top[0][0] == neg_y:
        return h < 0
    anchor = rational(read(t))
    budget = 2
    for neg, i in top:
        if neg >= neg_y:  # ties have no positive coefficient
            break
        u, v = rational(read(i)) - anchor, neg_y - neg
        if u <= 0:
            budget += 1
            continue
        if rule == "linear" and 3*(u+v) > 4:
            return None
        cost = charge(u, v)
        if cost is None or (rule == "individual" and cost):
            return None
        budget -= cost
    return (h < 0) if budget > 0 else None


def run_candidate(a, y, queries, cap, rule="surplus"):
    """Row oracle shared across queries. Audit against the full exact comparator."""
    observed, flags, truth = {}, [], []

    def read(i):
        if i not in observed:
            observed[i] = a[i]
        return observed[i]

    early = [sign_screen(len(a), h, y, t, table(b, t, cap), read, rule)
             for b, t, h in queries]
    probes = len(observed)
    for decision, (b, t, h) in zip(early, queries, strict=True):
        if decision is None:
            decision = exact_decision(tuple(read(i) for i in range(len(a))), b, y, t, h, 0)
        flags.append(decision)
        # This independent all-row call is outside the probe ledger.
        truth.append(exact_decision(a, b, y, t, h, 0))
    assert flags == truth
    repairs = early.count(None)
    assert len(observed) == (len(a) if repairs else probes)
    return Counter(candidates=1, pairs=len(early), probes=probes, exact_pairs=repairs,
                   exact_rows=int(bool(repairs)), spared_rows=int(not repairs),
                   read_with_reuse=len(observed), read_with_reread=probes + len(a)*bool(repairs),
                   full_reads=len(a), early_accept=early.count(True), early_reject=early.count(False))


def check_union():
    # Realize the rows (b_1i,...,b_Qi,a_i-sum_q b_qi) of one bias-free head.
    classes, y = 17, 0
    groups = ((1, 2, 3), (2, 4), (), (3, 12, 13))
    labels = (12, 13, 14, 15)
    b = [tuple(int(i in g) for i in range(classes)) for g in groups]
    panel = [(row, t, 1) for row, t in zip(b, labels, strict=True)]
    x = [1]*(len(groups)+1)
    weight = [(*col, -sum(col)) for col in zip(*b, strict=True)]
    a = [sum(u*v for u, v in zip(w, x, strict=True)) for w in weight]
    assert not any(a)
    expected = set().union(*(set(g) | {t} for g, t in zip(groups, labels, strict=True) if g))
    reads = set()

    def read(i):
        reads.add(i)
        return a[i]

    for row, t, h in panel:
        assert sign_screen(classes, h, y, t, table(row, t, 3), read) is False
    assert reads == expected
    cost = run_candidate(a, y, panel, 3)
    assert cost["probes"] == len(expected) and not cost["exact_pairs"]
    d = (3*classes-1).bit_length()
    flips = 0
    for g, (row, t, h) in zip(groups, panel, strict=True):
        if g:
            for i in (*g, t):
                alt = a.copy()
                alt[i] += -d if i == t else d
                assert exact_decision(alt, row, y, t, h, 0)
                flips += 1
    return dict(union=sorted(reads), one_row_flips=flips, **cost)


def check_panels():
    # Distinct candidate features with signed H on a common fixed linear head.
    c, q, cap = 65, 4, 8
    rng = Random(147)
    weights = []
    for i in range(c):
        b = [int(8+3*j <= i < 12+3*j) for j in range(q)]
        weights.append((*b, -sum(b), F(rng.randrange(-32, 33), 32)))
    validations = [(tuple(w[j] for w in weights), c-1-j) for j in range(q)]
    counts = {r: Counter() for r in ("linear", "individual", "surplus")}
    for i in range(48):
        h = (-1, 1, 1)[i % 3]
        x = [h]*q + [h+F(i%7-2, 4), F(i-24, 32)]
        a = tuple(sum(u*v for u, v in zip(x, w, strict=True)) for w in weights)
        y = (0, 1, 20, 2, c-1, 3)[i % 6]
        queries = [(b, t, h) for b, t in validations]
        for rule, counter in counts.items():
            counter.update(run_candidate(a, y, queries, cap, rule))
    return dict(seed=147, classes=c, queries=q, cap=cap, counts=counts)


def checks():
    # Near the boundary, a high validation logit can carry a positive charge.
    a, b = (0, 0, F(1, 4)), (0, 0, F(3, 2))
    assert sign_screen(3, 1, 0, 1, table(b, 1, 1), a.__getitem__, "individual") is None
    assert sign_screen(3, 1, 0, 1, table(b, 1, 1), a.__getitem__) is False
    assert not exact_decision(a, b, 0, 1, 1, 0)
    # Missing tied labels may cost a fallback. Large shifts must never be clamped.
    assert sign_screen(4, 1, 3, 0, table([0]*4, 0, 0), ([0]*4).__getitem__) is None
    assert charge(100, 100) is None
    assert sign_screen(3, 1, 0, 1, table(b, 1, 1), [0, 0, 100].__getitem__) is None
    assert exact_decision([0, 0, 100], b, 0, 1, 1, 0)
    counts = Counter()
    rng = Random(721)
    for _ in range(512):
        c = rng.randrange(1, 10)
        a = [F(rng.randrange(-8, 9), 4) for _ in range(c)]
        y = rng.randrange(c)
        queries = [([F(rng.randrange(-4, 5), 2) for _ in range(c)],
                    rng.randrange(c), rng.choice([-3, -1, 0, 1, 2])) for _ in range(3)]
        counts.update(run_candidate(a, y, queries, rng.randrange(c+1)))
    return dict(random=dict(seed=721, **counts), optimal_union=check_union(), panel=check_panels())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    print(json.dumps(checks(), indent=2))
