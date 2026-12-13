"""Finite exact checks for the categorical law, vector median, FP32 lattice and budgets."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, factorial, prod
from pathlib import Path
from random import Random
import struct
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "alternatives"))
from chain import BF_UNIT, bf_units, nearest

Q = 1 << 16
U = F(1, 1 << 24)
R = (F(1, 20) - U) / (1 + U)


def grouped_risk(sizes):
    k = 1 + len(sizes) // 2
    factors = []
    for size in sizes:
        lo, extra = divmod(Q, size)
        factors.append(F((size - extra) * lo**2 + extra * (lo + 1)**2, Q**2))
    return 4 * sum(prod(group) for group in combinations(factors, k)) / R**(2*k)


def constants():
    cases = (("arithmetic_mean", [32768]), ("three_dyadic_means", [8192]*3),
             ("five_dyadic_means", [4096]*5), ("three_weighted_means", [6211]*3),
             ("five_weighted_means", [3717]*5), ("five_unequal_batches", [3716]*4+[3717]))
    risks = {}
    for name, sizes in cases:
        exact = grouped_risk(sizes)
        assert exact < F(1, 20)
        risks[name] = {"draws_per_head": sum(sizes), "four_head_risk_exact": str(exact),
                       "four_head_risk_ceil_billionths": -((-exact.numerator*10**9)//exact.denominator)}
    assert grouped_risk([6210]*3) > F(1, 20) and grouped_risk([3716]*5) > F(1, 20)
    trials, n = 1 << 16, 1 << 20
    lower = F(trials, n) - F(comb(trials, 2), n*n)
    assert lower > F(605, 10000)
    for j in range(15):
        draws = 1 << j
        rows = 64*draws
        assert (F(1, draws)-F(1, rows))**2 > F(1, 400*rows)
        assert F(4*draws, rows) - F(comb(4*draws, 2), rows**2) > F(31, 512)
    assert F(398, 399)**917 / 2 > F(1, 20) >= F(398, 399)**918 / 2
    return {"exact_r": str(R), "issuers": risks, "plain_mean_16384_failure_lower": str(lower),
            "iid_sample_only_necessary_draws": 918}


def ticket_laws():
    """Enumerate every ticket, including tickets in common caps and tail cells."""
    tested = 0
    for ground in product((1, 3, 6, 8), repeat=3):
        for caps in product((1, 2, 4, 8), repeat=3):
            if any(w > c for w, c in zip(ground, caps)):
                continue
            # Three original rows in a nonchronological permutation.
            perm = (2, 0, 1)
            intervals = []
            for i in perm:
                if intervals and caps[i] == intervals[-1][0]:
                    intervals[-1][1].append(i)
                else:
                    intervals.append((caps[i], [i]))
            total = sum(caps)
            tickets = []
            for cap, ids in intervals:
                tickets.extend(ids[z//cap] for z in range(len(ids)*cap))
            proposed = Counter(tickets)
            one = [F(proposed[i], total) * F(ground[i], caps[i]) for i in range(3)]
            accept = sum(one)
            law = [v / accept for v in one]
            assert law == [F(w, sum(ground)) for w in ground]
            # A bivariate absorbing recursion checks repeated rejected proposals.
            for a, b in product(range(3), repeat=2):
                joint = F(ground[a]*ground[b], sum(ground)**2)
                assert joint == (1-accept)*joint + one[a]*law[b]
            tested += 1
    assert tested > 100
    return {"rational_envelopes": tested, "two_draw_probabilities": 9*tested}


def median_terms(groups):
    k = 1 + len(groups) // 2
    coordinate_median = [sorted(column)[k-1] for column in zip(*groups, strict=True)]
    norm_squared = sum(x*x for x in coordinate_median)
    squared = [sum(x*x for x in row) for row in groups]
    return norm_squared**k, sum(prod(t) for t in combinations(squared, k))


def median_checks():
    total = 0
    for g, alphabet in ((3, range(-2, 3)), (5, range(-1, 2))):
        vectors = tuple(product(alphabet, repeat=2))
        for groups in product(vectors, repeat=g):
            left, right = median_terms(groups)
            assert left <= right
            total += 1
    rng = Random(20261212)
    wide = 0
    for dimension, g in product((3, 17, 128), (3, 5, 7, 9)):
        k = 1 + g//2
        for _ in range(60):
            groups = [tuple(rng.randrange(-6, 7) for _ in range(dimension)) for _ in range(g)]
            left, right = median_terms(groups)
            assert left <= right
            v = groups[0]
            equal = median_terms([v]*k + [(0,)*dimension]*(k-1))
            assert equal[0] == equal[1]
            wide += 1
    assert median_terms(((1, 1, 0), (1, 0, 1), (0, 1, 1))) == (9, 12)

    # Enumerate a finite iid distribution with dependent coordinates in each draw.
    values, masses = ((0, 0), (2, 0), (0, 2)), (1, 1, 2)
    outcomes = Counter()
    for a, b in product(range(3), repeat=2):
        # Errors in units of 1/4 for batch weights (3/4, 1/4), o=(1/2,1).
        e = tuple(3*values[a][j] + values[b][j] - (2, 4)[j] for j in range(2))
        outcomes[e] += masses[a]*masses[b]
    den = sum(outcomes.values())
    moment = 0
    count = 0
    for groups in combinations_with_replacement(outcomes, 5):
        orderings = factorial(5) // prod(factorial(x) for x in Counter(groups).values())
        mass = orderings * prod(outcomes[x] for x in groups)
        count += mass
        moment += mass * median_terms(groups)[0]
    variance = sum(weight * sum(x*x for x in e) for e, weight in outcomes.items())
    exact = F(moment, den**5)
    bound = 10 * F(variance, den)**3
    assert count == den**5 and exact <= bound
    return {"exhaustive_ordered_2d_vectors": total, "higher_dimensional_cases": wide,
            "five_batch_sixth_moment_units_of_quarters": str(exact),
            "five_batch_sixth_moment_upper_units_of_quarters": str(bound)}


def fp_value(word):
    return F.from_float(struct.unpack("<f", struct.pack("<I", word))[0])


def fp32_checks():
    finite = 0
    for word in range(1 << 16):
        if (word >> 7) & 255 == 255:
            continue
        fixed = bf_units(word)
        expected = word << 16 if fixed else 0
        assert nearest(fixed, BF_UNIT) == expected
        for shift in (15, 16):
            target = F(fixed, BF_UNIT << shift)
            out = nearest(target.numerator, target.denominator)
            # Stays on the binary32 lattice. Normals may have more than 24 bits.
            assert abs(fp_value(out)-target) <= U*abs(target)
            if abs(target) <= F(1, 1 << 126):
                assert fp_value(out) == target
        finite += 1
    # Walk the subnormal/normal transition, including both signs and adjacent grid points.
    near = sorted({*range(0, 1 << 23, 257), *(range((1 << 23)-17, (1 << 23)+18))})
    for rank in near:
        for sign in (-1, 1):
            w = nearest(sign*rank, 1 << 149)
            assert fp_value(w) == F(sign*rank, 1 << 149)
    for low in (0x01000000, 0x01000001, 0x3f7fffff, 0x3f800000, 0x3f800001, 0x7f7effff):
        mid = (fp_value(low) + fp_value(low+1)) / 2
        assert (mid*(1 << 149)).denominator == 1
        for sign in (-1, 1):
            expected = low + (low & 1)
            if sign < 0:
                expected |= 1 << 31
            assert nearest(sign*mid.numerator, mid.denominator) == expected
    # Both normal ties around one occur on actual native arithmetic-mean tapes.
    for tiny, expected in ((0x3b00, 0x3f800000), (0x3bc0, 0x3f800002)):
        exact_sum = (1 << 14)*bf_units(0x4000) + bf_units(tiny)
        assert nearest(exact_sum, BF_UNIT << 15) == expected
    for sign, bf in ((1, 0x0001), (-1, 0x8001)):
        exact_sum = bf_units(0x7f7f) + bf_units(0xff7f) + bf_units(bf)
        assert nearest(exact_sum, BF_UNIT << 15) == ((1 << 31 if sign < 0 else 0) | 2)
        mixed = 18*bf_units(bf) - 17*bf_units(bf)
        assert nearest(mixed, BF_UNIT << 16) == ((1 << 31 if sign < 0 else 0) | 1)
    return {"all_finite_BF16_words": finite, "sparse_signed_averages": 2*finite,
            "FP32_transition_grid_values_both_signs": 2*len(near), "signed_halfway_cases": 12,
            "true_BF16_tape_ties_near_one": 2, "signed_extreme_cancellation_cases": 4}


if __name__ == "__main__":
    print(json.dumps({"constants": constants(), "ticket_laws": ticket_laws(),
                      "median": median_checks(), "fp32": fp32_checks()},
                     indent=2, sort_keys=True))
