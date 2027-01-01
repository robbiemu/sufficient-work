"""Run python3 -B artifacts/hs-transcripts/spine_check.py.

Finite checks of spine.md (4), (6) and binned.md, i=0. Counts and pair
weights are exact, entropy comparisons use floating point. No asymptotics.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import fsum, log2, prod


def chi(i, j):
    return (-1)**((i & j).bit_count() % 2)


def missing_label():
    # T=16, D=2, s=1. Only three independent S4 lines matter to
    # column (00,0). Each first-layer image has six equiprobable preimages.
    perms = list(permutations(range(4)))
    law = defaultdict(Counter)
    for label, left, right in product(range(4), perms, perms):
        final = left[label], right[label]
        # At each v=(w,0) probe b=1,2. The last binary bit has no effect.
        tau = tuple(chi(b, a) for a in final for b in (1, 2))
        assert tuple(sum(b for b in (1, 2) if tau[2*w+b-1] < 0)
                     for w in range(2)) == final
        law[tau][label] += 1
    assert len(law) == 16
    assert all(c == dict.fromkeys(range(4), 36) for c in law.values())
    # Both Y_w are unit vectors at label, and L_w contains that label.
    print("T=16 B=0 per-slice entropy without L=2 bits, with L=0")


# T=64, D=3, s=2. Each layer swaps labels 0,1 independently on its four
# even lines, identity elsewhere. Input is one at (u=2j,a=0), j=0..3,
# zero elsewhere. Only the first two coordinates of each 16-entry Y_w
# can be nonzero. After the tail the two last-bit outputs coincide and
# even Walsh rows give the known sum. We guess the odd rows as follows.
BITS = tuple(product(range(2), repeat=4))
GUESS = (-2, 2, -2, -2)


def middle(m, w):
    return m[w & 2:(w & 2)+2]


def transcript(u, m, r):
    # Probe (2j,0) at (2w,1). The second address depends on the first sign.
    def probe(j, w):
        return chi(j, w)*(-1)**(u[j] ^ middle(m, w)[j % 2] ^ r[w])

    first = probe(0, 0)
    next_w = 1 if first == 1 else 2
    return first, probe(1, next_w)


def labels(tau, u):
    return ((u[0],), (u[1],) if tau[0] == 1 else (),
            (u[1],) if tau[0] == -1 else (), ())


def slice_y(u, M, w):
    return tuple(sum(chi(j, w) for j in range(4) if (u[j] ^ M[j % 2]) == k)
                 for k in range(2))


def rounding(u, v, M, w, diff, delta):
    # Second Walsh step on the difference. Split by the remaining input
    # bit and check [G + sign*X] - ([G] + sign*[X]) after the swaps.
    def line(i, k):
        src = k ^ M[i]
        return sum(chi(j, w & 2) * ((u[j] == src) - (v[j] == src))
                   for j in (i, i+2))

    sign = chi(1, w)
    for k, value in enumerate(diff):
        g, x = line(0, k), line(1, k)
        assert value == g + sign*x
        yield value//delta - (g//delta + sign*(x//delta))


def entropy(weights):
    """H(last component | preceding components), in bits."""
    totals = Counter()
    for key, count in weights.items():
        totals[key[:-1]] += count
    return fsum(count * log2(totals[key[:-1]] / count)
                for key, count in weights.items()) / sum(totals.values())


def replay(delta):
    # Under P, F=(tau,U,Pi_1). Compare its tail support to the product
    # of the supports given (W,M) alone. Every full tail is equiprobable.
    tails, reference = defaultdict(set), defaultdict(set)
    for u, m, r in product(BITS, repeat=3):
        tau = transcript(u, m, r)
        tails[tau, u, m].add(r)
        for w, L in enumerate(labels(tau, u)):
            reference[w, (tau, L), middle(m, w)].add(r[w])

    def bins(y):
        return tuple(a // delta for a in y) if delta else y

    groups = [defaultdict(Counter) for _ in range(4)]
    success = 0
    cross, inverse = [], []
    for (tau, u, m), support in tails.items():
        lists = labels(tau, u)
        local = [reference[w, (tau, lists[w]), middle(m, w)] for w in range(4)]
        assert support == set(product(*local))
        counts, hits, keys = [], [], []
        for w, target in enumerate(GUESS):
            M = middle(m, w)
            a, b = slice_y(u, M, w)
            accurate = nearby = 0
            for bit in local[w]:
                z = (-1)**bit * (a-b)
                # Invert the report. Fourteen inactive coordinates are
                # known zeros, so offsets on just the active pair suffice.
                diff = (-1)**bit * target
                center = ((a+b+diff)//2, (a+b-diff)//2)
                close = all(abs(i-j) <= int(bool(delta))
                            for i, j in zip(bins(center), bins((a, b))))
                nearby += close
                if abs(z-target) <= delta:
                    accurate += 1
                    assert close
            counts.append(accurate)
            hits.append(nearby)
            keys.append(((tau, lists[w]), M, bins((a, b))))
        mass = prod(counts)
        if mass:
            success += mass
            cross.append(mass * log2(len(support)/mass))
            inverse.append(mass * log2(len(support)/prod(hits)))
            for g, key in zip(groups, keys):
                g[key][u] += mass

    assert success == (1152 if delta else 128)
    budget = log2(4096/success)
    cost = fsum(cross)/success
    assert cost <= budget + 1e-12
    total = 0
    deficits = []
    diff_bins, errors = set(), set()
    for w, g in enumerate(groups):
        y_law = {key: sum(c.values()) for key, c in g.items()}
        a = entropy(y_law)
        total += a
        single, pair = Counter(), Counter()
        for (W, M, Y), c in g.items():
            mass = sum(c.values())
            for u in c:
                single[W, u, M] += c[u]
                for v in c:
                    # Independent draws given (W,M,Y), weighted by fiber size.
                    pair[W, (u, v), M] += Fraction(c[u]*c[v], mass)
                    diff = tuple(i-j for i, j in zip(slice_y(u, M, w),
                                                     slice_y(v, M, w)))
                    diff_bins.update(bins(diff))
                    errors.update(rounding(u, v, M, w, diff, delta or 1))
        assert sum(pair.values()) == success
        d, D = 2-entropy(single), 2-entropy(pair)
        assert d < D <= 2*d + a + 1e-12
        deficits.append(f"{d:.4f}/{D:.4f}")
    assert diff_bins == ({-1, 0} if delta else {0})
    assert errors == ({-1, 0, 1} if delta else {0})
    assert total <= fsum(inverse)/success + (8*log2(3) if delta else 0) + 1e-12
    if delta:
        assert total > budget
    print(f"T=64 delta={delta} success={success}/4096 sum(a)={total:.6f} "
          f"cost={cost:.6f} B={budget:.6f} d/D={' '.join(deficits)}")


if __name__ == "__main__":
    missing_label()
    replay(0)
    replay(3)
