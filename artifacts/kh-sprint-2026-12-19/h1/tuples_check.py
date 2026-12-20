"""Tiny exact checks for the tuple-spread and online witness reductions."""

from fractions import Fraction as F
from itertools import combinations
from math import ceil


def negrow_examples():
    # XOR masks relative to a common order-d Hadamard, one bit per whole row.
    for d in (4, 8, 16):
        for family in ([0, 1], [1 << i for i in range(d)]):
            k, u, v, spread = row_spread(family, d)
            if len(family) == 2:
                assert (k, u, v, spread) == (2, F(1, 2), F(1, 2 * d), F(3, 4 * d))
            else:
                assert (k, u, v) == (d, F(1, d), F(1, d))
                assert spread == 1 - F(1, d) ** (d + 1) - F(d - 1, d) ** (d + 1)
            print(d, len(family), k, str(u), str(v), str(spread))


def row_spread(family, d):
    a = [F(sum((x >> i) & 1 for x in family), len(family)) for i in range(d)]
    a = [min(p, 1 - p) for p in a]
    u = max(a)
    k = ceil(1 / u)
    v = sum(a) / d
    spread = sum(1 - p ** (k + 1) - (1 - p) ** (k + 1) for p in a) / d
    assert spread >= F(3, 10) * v / u
    return k, u, v, spread


def exhaustive_small():
    # All subfamilies of row negations of an order-four Hadamard. Never
    # enumerate 16^17 tuples. Compute the exact expected union by marginals.
    count = 0
    for size in range(2, 17):
        for fam in combinations(range(16), size):
            row_spread(fam, 4)
            count += 1
    print("families", count)


def sampler(initial=F(1, 16), expire=True):
    # Check conditional expectation and the deadline distinction exactly.
    # One level, four positions offered at stages 0,0,1,1. The sampler
    # uses theta=1/2, and small rational starting weights for illustration.
    # Each witness is a list of (disagreement mask, last accepted stage).
    witnesses = [((0b0101, 0), (0b1010, 1)), ((0b1010, 1),), ((0b0111, 0),)]
    weights = [initial] * len(witnesses) + [F(1, 4)]
    prefix = 0
    options = []
    for i, s in enumerate([0, 0, 1, 1]):
        active = [
            any(t >= s and (mask >> i) & 1 for mask, t in witness)
            for witness in witnesses
        ]
        ordinary = [
            any((mask >> i) & 1 for mask, t in witness) for witness in witnesses
        ]
        if i == 2:
            assert ordinary != active
            assert ordinary == [True, False, True] and active == [False, False, False]

        if not expire:
            active = ordinary

        def after(query):
            out = [
                w * ((0 if query else F(3, 2)) if hit else 1)
                for w, hit in zip(weights, active)
            ]
            return out + [weights[-1] * (2 if query else 1) * F(2, 3)]

        no, yes = after(False), after(True)
        assert (sum(no) + sum(yes)) / 2 <= sum(weights)
        chosen = sum(yes) < sum(no)
        weights = yes if chosen else no
        assert sum(weights) < 1
        prefix += int(chosen)
        assert weights[-1] == F(2**prefix, 4) * F(2, 3) ** (i + 1)
        options.append(int(chosen))
    print("sampler", options, str(sum(weights)))
    return options, sum(weights)


if __name__ == "__main__":
    negrow_examples()
    exhaustive_small()
    assert sampler() == ([1, 0, 0, 1], F(16, 81))
    assert sampler(F(1, 64))[0] == [0, 0, 0, 1]
    assert sampler(F(1, 64), False)[0] == [0, 0, 1, 0]
