"""Run python3 -B artifacts/hs-safe/path.py with assertions enabled.

Two admissible single-stage paths for path.md, with its actual thresholds.
Walsh rows have weights exp(+/- q/32). Count unknown and frozen rows by q,
tracking the three exceptional rows individually as well. Each update uses
a fresh high bit. Toggling that row bit preserves past scores and removal
times and reverses the new entry. Thus every lag and hat sum vanishes in
pairs, and each unknown bin splits equally between q +/- 8 beta.
The retry uses no fresh bit and is checked separately.

This checks particular choices only. The compression relies on Walsh
structure and does not measure the cost of a general search.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import ceil, floor


D, K = 2**95, 3
L = (16*D-1).bit_length()
TAU = F(1, K*L**14)
UNIT = 2**96


@cache
def weight(q):
    """Integer bounds for UNIT * exp(q/32), rounded outwards."""
    if q < 0:
        lo, hi = weight(-q)
        return UNIT**2//hi, ceil(F(UNIT**2, lo))
    assert q < 8*32
    term = total = F(UNIT)
    for k in range(1, 61):
        term *= F(q, 32*k)
        total += term
    # After term 61 the ratio is at most 8/62 < 1/2.
    return floor(total), ceil(total + 2*term*F(q, 32*61))


def heavy(active, frozen):
    counts = active + frozen
    assert sum(counts.values()) == D
    pairs = {q: tuple(a+b for a, b in zip(weight(q), weight(-q))) for q in counts}
    # Include the dummy with weight one and all previously read rows.
    lo, hi = [UNIT+sum(n*pairs[q][k] for q, n in counts.items()) for k in (0, 1)]
    batch = Counter()
    for q, n in active.items():
        if pairs[q][0] > TAU*hi:
            batch[q] = n
        else:
            assert pairs[q][1] <= TAU*lo
    return batch, lo, hi


def retry(beta, lo, hi):
    """At t=1 test lag b=0 first within band s. Larger bands vanish."""
    s = F(1, 2**47)
    assert F(1, 128*D) <= s <= 1 and s*s <= 4*TAU
    # In units s/2 = 1/sqrt(2D), write z0 for the initial coordinate,
    # z+ for the rewarded and z- for the penalized coordinate of each row.
    assert F(1, 2*D+1) < TAU  # lagged coordinate is not clipped
    assert F(99, 100)**2 < F(2*D, 2*D+1) < 1
    assert 2*D*weight(-1)[1] < lo
    assert 2*D*weight(1)[0] > F(101, 100)**2*hi
    assert 2*D*weight(1)[1] < 4*lo
    # Only z+ contributes. All rewarded signs agree after multiplication
    # by the retried column. Absolute sum = z0*z+*(z+ - 1)/2 in these units.
    assert F(99, 100)*F(101, 100)*F(1, 100)/2 > beta/(8*L)


def walsh(i, j):
    return (-1)**bin(i & j).count("1")


def trimmed(hist):
    top = sorted((v*v for v, n in hist.items() for _ in range(min(n, K))), reverse=True)
    return F(sum(n*v*v for v, n in hist.items())-sum(top[:K]), D)


def replay(cycle, expected, energy):
    # A 1 = D e_0. Both replies remain fixed during all column checks.
    y = (D-2, -2, -2)
    e = {0: 1, 1: -4, 2: -4}
    scores = dict.fromkeys(range(K), 0)
    active, frozen = Counter({0: D}), Counter()
    bad, rejected = set(), defaultdict(set)
    corrections, spent = [], F(0)

    def aty(j):
        return sum(a*walsh(i, j) for i, a in enumerate(y))

    def v(j):
        return aty(j)-e.get(j, 0)

    def g(j):
        return D-v(j)-sum(2*walsh(i, j) for i in range(K) if i not in scores)

    def select(j):
        def eligible(z):
            return beta**2*a2 <= z*z < 4*beta**2*a2 and z*z <= a2

        beta = next(F(1, 2**r) for r in range(L) if 4**r*g(j)**2 >= a2)
        assert 256*K*beta**2 >= 1 and eligible(g(j))
        omit = bad | rejected[beta]
        assert j not in omit
        count = sum(n for z, n in hist.items() if eligible(z))
        count -= sum(eligible(g(h)) for h in omit)
        assert count*128*K*L*beta**2 >= D
        return beta

    for t in range(94):  # 93 available high bits, then one last stopping check
        batch, lo, hi = heavy(active, frozen)
        if t <= 33:
            assert sum(batch.values()) == (0 if t < 33 else 2**63)
        for i, q in list(scores.items()):
            assert active[q] > 0
            if q in batch:
                corrections.append((t, i))
                del scores[i]
        active -= batch
        frozen += batch

        # Outside the first four columns the residual depends only on j mod 4.
        hist = Counter(g(j) for j in range(4))
        for j in range(4, 8):
            hist[g(j)] += D//4-1
        r2 = trimmed(hist)
        if t == 0:
            start, a2 = r2, 4*K*r2
            assert start == 12-F(108, D)
            # Uniform opposite signs cancel in every test. Reselect each
            # time, excluding all previously detected corruptions.
            for j, beta in enumerate((F(1, 2), F(1, 8), F(1, 8))):
                assert select(j) == beta and aty(j) != v(j)
                bad.add(j)
        if 4*r2 <= start:
            assert not scores and r2 == 0 and corrections == expected and spent == energy
            print(cycle, "corrections (time, row)", corrections, "sum beta^2", spent)
            return
        low = cycle[t % len(cycle)] if t < 33 else 0
        j = 2**(t+2) + low
        assert 0 <= low < 4 and j < D
        if t == 0:
            first = j
        if t == 1:
            assert active == Counter({1: D//2, -1: D//2})
            level = select(first)
            retry(level, lo, hi)
            rejected[level].add(first)
        beta = select(j)
        assert t != 1 or beta == level  # continue the same search after rejection
        assert aty(j) == v(j) and (8*beta).denominator == 1
        step = int(8*beta)*(1 if g(j) > 0 else -1)
        for i in scores:
            scores[i] += step*walsh(i, j)
        split = Counter()
        for q, n in active.items():
            assert n % 2 == 0
            split[q+step] += n//2
            split[q-step] += n//2
        active = split
        spent += beta**2
    raise AssertionError("fresh bits exhausted")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay((1, 2, 3), [(39, 0), (39, 1), (39, 2)], F(129, 64))
    replay((1, 1, 2), [(33, 0), (44, 2), (67, 1)], F(25, 16))
