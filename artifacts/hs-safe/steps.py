"""Reproduce the singleton walk games in steps.md. Standard library, assertions on."""

from fractions import Fraction as Q
from functools import cache
from math import factorial, isqrt, prod


GAMMA = Q(1, 16)
GRID = 10**20
LABELS = (3, 5, 6, 9, 10, 12, 15, 0, 1, 2, 4, 8, 7, 11, 13, 14)
ANCHORS = range(7, 12)


def bit(i):
    return 1 << i


def mask(indices):
    return sum(bit(i) for i in indices)


def sign(bits):
    return 1 - 2 * (bits.bit_count() % 2)


def log_two():
    # 2 atanh(1/3), bounding the tail by dropping denominators.
    partial = sum(Q(2, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(10))
    return partial, partial + Q(2, 3**21) * Q(9, 8)


def states():
    """Enclose x and sqrt(1-x^2) on the outward trajectory."""
    lo = hi = 0
    for _ in range(99):
        yield (Q(lo, GRID), Q(hi, GRID),
               Q(isqrt(GRID**2 - hi**2), GRID),
               Q(isqrt(GRID**2 - lo**2) + 1, GRID))
        # x + (1-x^2)/16 is increasing on [0,1].
        lo += (GRID**2 - lo**2) // (16 * GRID)
        hi -= (hi**2 - GRID**2) // (16 * GRID)


def trajectory():
    walk = list(states())
    # For d tending to infinity, d times the inflation parameter is constant.
    cost = GAMMA**2 / 8
    assert all(walk[i][2] - walk[i + 1][3] > cost for i in range(85))
    assert walk[85][3] - walk[86][2] < cost
    assert walk[85][0] > Q(9999, 10000)

    d = 16
    low, high = log_two()
    assert 10 < 15 * low < 15 * high < 11
    eps = GAMMA**2 / (10 * 128 * 11 * d)
    b = cost / d
    for raised, turns in [(5, 90), (9, 97)]:
        for i in range(turns):
            # The survival sum is largest just before each sweep.
            assert walk[i + 1][3] - walk[i][2] + b * (d - raised + raised * walk[i][3]) < 0
        x, _, phi_lo, phi_hi = walk[turns]
        assert x > Q(99, 100)
        lo = b * (d - raised + raised * phi_lo)
        hi = b * (d - raised + raised * phi_hi)
        # Bernoulli's inequality bounds the common scale at the next move.
        scale = Q(1, 10 * d)
        upper = scale / (1 - (raised * turns + 1) * b)
        a = (walk[turns + 1][2] - phi_hi + lo) * scale
        z = (walk[turns + 1][3] - phi_lo + hi) * upper
        assert eps < a < z < Q(1, 10**7)
        assert -Q(1, 50000) < (walk[1][2] - 1 + lo) * upper
        assert (walk[1][3] - 1 + hi) * scale < 0
        print("raised", raised, "moves", raised * turns,
              "outward increment x 10^9 between", int(a * 10**9), "and", int(z * 10**9) + 1)
    # Every nonzero derivative term dominates J and the tolerance.
    assert GAMMA * Q(1, 2)**6 * Q(99, 100)**5 > Q(9, 10000)


def unrestricted():
    cols = [mask(r for r in range(16) if sign(j & r) < 0) for j in range(16)]
    anchors = [cols[j] for j in (0, 1, 2, 4, 8)]
    count = 0
    for c in range(2**16):
        if any((c ^ a).bit_count() != 8 for a in anchors):
            continue
        count += 1
        # Unnormalized Fourier coefficients divided by two.
        coeff = [8 - (c ^ col).bit_count() for col in cols]
        assert sum(coeff) == 8 * sign(c & 1)
        assert abs(coeff[15]) <= 8
    assert count == 222
    # Flip a four-column block in rows 0..3, preserving the five anchors.
    switched = [c ^ (15 if j & 3 == 3 else 0) for j, c in enumerate(cols)]
    assert all((a ^ b).bit_count() == 8
               for i, a in enumerate(switched) for b in switched[:i])
    assert (switched[0] ^ switched[1] ^ switched[2] ^ switched[3]).bit_count() == 4
    print("columns orthogonal to anchors", count, "switched completion checked")


def circuits():
    # Expand F as a multilinear polynomial by summing the row monomials.
    def terms(sites):
        for subset in range(1, bit(len(sites))):
            if subset.bit_count() % 2:
                continue
            monomial = [sites[i] for i in range(len(sites)) if subset & bit(i)]
            total = sum(prod(sign(LABELS[j] & r) for j in monomial)
                        for r in range(16))
            if total:
                assert total == 16
                yield mask(monomial)

    assert sorted(LABELS) == list(range(16))
    assert not list(terms(list(ANCHORS)))
    for j in range(7):
        relation, = terms([j, *ANCHORS])
        assert relation == bit(j) | bit(7) | (LABELS[j] << 8)
        yield relation


# Rows of the public code have these two disjoint dependencies.
LEFT = mask([8, 9, 10, 12])
RIGHT = mask([6, 7, 11, 13])
NULL = (0, LEFT, RIGHT, LEFT ^ RIGHT)


def encode(h):
    return h | (((h & LEFT).bit_count() % 2) << 12) | (((h & RIGHT).bit_count() % 2) << 13)


def closure(q):
    for dep in (LEFT, RIGHT):
        if (q & dep).bit_count() == 3:
            q |= dep
    return q


def bad_words(double, paired):
    # Integer threshold and t bounds for each bank.
    low, high = log_two()
    norm2 = 15 if double else 12
    multiplier = 2 * (7 if paired else 6)
    threshold = 11 if double else 10 if paired else 9
    assert threshold**2 < multiplier * low * norm2 < multiplier * high * norm2 < (threshold + 1)**2
    assert Q(7, 10)**2 < multiplier * low / norm2 < multiplier * high / norm2 < 1
    # Only the doubled coordinate can have a larger argument. It stays below 2.
    labels = LABELS[:12]
    rows = [mask(j for j, t in enumerate(labels) if sign(t & r) < 0) for r in range(16)]
    bad = set()
    for word in range(2**12):
        total = 12 - 2 * word.bit_count() + double * sign(word & 1)
        if abs(total) > threshold:
            for row in rows:
                bad.add(encode(word ^ row))
                if paired:
                    bad.add(encode(word ^ row ^ bit(6)))
    return bad


def game(name, expected, relations):
    double = name == "double"
    paired = name == "paired"
    bad = bad_words(double, paired)
    # An affordable action of higher rank gives smaller V. Rank zero means
    # all orientations of unraised sites are blocked on some completion.
    ranks = (3 if double else 2, 2, 2, 2, 2, 2, 1)

    @cache
    def rank(q):
        return max((ranks[j] for j, g in enumerate(relations)
                    if (paired and j == 6) or any((g ^ n) & ~q == 0 for n in NULL)),
                   default=0)

    def children(q):
        for j in range(14):
            if not q & bit(j):
                yield j, closure(q | bit(j))

    def greedy(q):
        # Both answers give the same V. Keep the first column at ties.
        return max(children(q), key=lambda item: rank(item[1]))

    @cache
    def depths(q):
        # The two answers differ by a translation of all hidden signs.
        # Thus both children have identical depth for every rule.
        dimension = q.bit_count() - sum((q & dep) == dep for dep in (LEFT, RIGHT))
        common = len({w & q for w in bad}) < bit(dimension)
        choices = [depths(child) for _, child in children(q)]
        optimum = 0 if rank(q) else 1 + min(item[0] for item in choices)
        policy = 0 if rank(q) else 1 + depths(greedy(q)[1])[1]
        best = 0 if rank(q) == max(ranks) else 1 + min(item[2] for item in choices)
        direct = 0 if common else 1 + min(item[3] for item in choices)
        return optimum, policy, best, direct

    result = depths(0)
    assert depths.cache_info().currsize == 9216
    assert result == expected
    roots = [j for j, child in children(0) if 1 + depths(child)[0] == result[0]]
    q, path = 0, []
    while not rank(q):
        j, q = greedy(q)
        path.append(j)
    assert roots == ([] if paired else [12, 13])
    assert path == ([] if paired else list(range(10)))
    if not paired:
        assert rank(bit(12) | bit(13)) == 1
        assert min(g.bit_count() for g in relations) == 4
    print(name, "V greedy best mask", result, "optimal V starts", roots, "bad", len(bad))


def scaling():
    """Bracket the constants in the two asymptotic examples."""
    for k, lower, upper in [(3, Q(211, 1000), Q(212, 1000)),
                            (7, Q(9427, 100000), Q(9428, 100000))]:
        assert (1 - lower)**k + lower**k > Q(1, 2) > (1 - upper)**k + upper**k
        assert (1 - 2 * lower) / Q(9999, 10000) < Q(812, 1000)
        assert sum(Q(23, 10)**n / factorial(n) for n in range(10)) > Q(1812, 188)
        assert Q(115, 100)**2 < 2 * log_two()[0]
        if k == 3:
            assert 4 * lower * (1 - lower) > Q(1, 2)
            continue
        assert 4 * upper * (1 - upper) < Q(1, 2)
        for a, p, side, bound in [(408, lower, -1, 975), (409, upper, 1, 977)]:
            # Raise inequalities for D_2 and H_2 to integer powers.
            x = Q(a, 1000)
            divergence = ((x / p)**a * ((1 - x) / (1 - p))**(1000 - a))**2
            entropy = x**(-a) * (1 - x)**(a - 1000)
            assert side * (divergence - bit(1000)) > 0
            assert side * (entropy - bit(bound)) < 0
    print("scaling constants checked")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    trajectory()
    unrestricted()
    relations = tuple(circuits())
    game("flat", (2, 10, 4, 6), relations)
    game("double", (2, 10, 4, 2), relations)
    game("paired", (0, 0, 4, 4), relations)
    scaling()


if __name__ == "__main__":
    main()
