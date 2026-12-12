"""Exact independent checks of the aggregate envelope, gaps, and stopped joint law."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
import json


def floor_at(value, scale):
    return F(value.numerator * scale // value.denominator, scale)


def envelope_check():
    profiles = [
        (0, 0, 0, 0),
        (1, 0, 0, 0),
        (F(1, 2),) * 4,
        (F(1, 1024), F(1, 32), F(7, 64), F(7, 8)),
        (F(1, 128), F(15, 64), F(15, 32), F(15, 16)),
        (F(1, 8), F(1, 4), F(1, 2), 1),
        (F(17, 128), F(33, 128), F(65, 128), F(127, 128)),
        (F(15, 128), F(31, 128), F(63, 128), F(127, 128)),
    ]
    n = 4
    levels = n.bit_length()
    gamma = F(1, 2**levels)
    tested_windows = 0
    shapes = 0
    discrepancies = 0
    max_excess = 0
    for profile in profiles:
        p = tuple(map(F, profile))
        old = {(gamma,) * n}
        for k in range(levels + 1):
            threshold = F(1, 2**k)
            # 8/7 exceeds exp(1/8) since exp(x)<1/(1-x) at 0<x<1.
            # Thus this class of possible outward bands includes the certified ones.
            mandatory = sum(1 << i for i, x in enumerate(p) if x >= threshold)
            possible = sum(1 << i for i, x in enumerate(p) if 8*x >= 7*threshold)
            proposals = [mask for mask in range(1 << n)
                         if (mask & mandatory) == mandatory
                         and mask.bit_count() <= 2*(mask & possible).bit_count()]
            # For any listed B, E=B intersect possible is a witness for this relaxed
            # geometry. Every admissible E subset B gives a B present in the list.
            value = min(F(1), 2*threshold)
            old = {tuple(max(x, value) if mask & (1 << i) else x
                         for i, x in enumerate(caps))
                   for caps in old for mask in proposals}
        for caps in old:
            shapes += 1
            assert all(pi <= ci for pi, ci in zip(p, caps))
            assert sum(caps) <= n*gamma + F(64, 7)*sum(p)
            finite_p = tuple(floor_at(x, n) for x in p)
            finite_c = tuple(floor_at(x, n) for x in caps)
            discrepancies += int(caps != finite_c)
            for mask in range(1 << n):
                pool = [i for i in range(n) if not mask & (1 << i)]
                mu = sum(finite_p[i] for i in pool)
                nu = sum(finite_c[i] for i in pool)
                assert nu <= 1 + 16*(mu + mask.bit_count() + F(n, n))
                max_excess = max(max_excess, nu - 16*mu)
                tested_windows += 1
    assert discrepancies > 0
    return {"profiles": len(profiles), "distinct_profile_cap_vectors": shapes,
            "grid_rounding_changes": discrepancies, "finite_window_cases": tested_windows,
            "largest_pool_proposal_mass_minus_16_true_mass": str(max_excess)}


def gap_precision():
    pairs = [(F(0), F(1, 64)), (F(1, 64), F(1, 32)), (F(1, 8), F(1, 4)),
             (F(1, 4), F(1, 2)), (F(1, 2), F(3, 4)), (F(3, 4), F(7, 8)),
             (F(3, 16), F(13, 16))]
    powers = 0
    worst = F(0)
    for n, (s, t), guard in product((1, 3, 7, 17, 31, 65), pairs, (0, 3, 9)):
        bits = 2*n.bit_length() + 2 + guard
        width = 1 << bits
        v = (1-t)/(1-s)
        lo = v.numerator*width // v.denominator
        hi = -(-v.numerator*width // v.denominator)

        def multiply(a, b):
            return (a[0]*b[0] // width, min(width, -(-a[1]*b[1] // width)))

        @cache
        def enclose(g):
            if g == 0:
                return width, width
            if g == 1:
                return lo, hi
            half = enclose(g//2)
            value = multiply(half, half)
            return multiply(value, (lo, hi)) if g % 2 else value

        bad = []
        for g in range(n+1):
            lower, upper = enclose(g)
            assert F(lower, width) <= v**g <= F(upper, width)
            assert upper-lower <= max(0, 3*g-2)
            bad.append((max(0, lower-1), min(width, upper+1)))
            powers += 1
        # A prefix grid cell intersecting any closed enclosure is conservatively bad.
        end = 0
        ambiguity = 0
        for left, right in sorted(bad):
            ambiguity += max(0, right-max(left, end))
            end = max(end, right)
        ratio = F(ambiguity*2**guard, width)
        assert ratio <= F(3, 4)
        worst = max(worst, ratio)
    return {"power_enclosures": powers, "largest_ambiguity_times_2pow_guard": str(worst)}


# Four addressed slots, with 0,1 sharing caps, as do 2,3. The two heads have
# threshold ratios 2. The law check uses abstract rational input probabilities.
BASE = ((F(1, 32), F(1, 8), F(1, 64), F(3, 16)),
        (F(1, 8), F(1, 32), F(1, 16), F(1, 128)))
PROBS = tuple(tuple(min(1, (2**j)*p) for p in head)
              for head in BASE for j in range(3))
CAPS = ((F(1, 2), F(1, 4)), (F(1, 4), F(1, 2)), (F(1, 2), F(1)),
        (F(1, 4), F(1, 2)), (F(1, 2), F(1, 4)), (F(1), F(1, 2)))


def requests(history):
    if not history:
        return (0,)
    first = history[0][1][0]
    if len(history) == 1:
        return (3,) if first & 3 else (1,)
    second, hits = history[1]
    if len(history) == 2:
        if second == (3,):
            return (1, 4) if hits[0] else (1,)
        if hits[0] & ~first:
            return (2, 3)
        return () if hits[0] else (3,)
    if len(history) == 3:
        third, hits = history[2]
        if third == (1, 4):
            return (5,) if hits[1] else (2,)
        if third == (2, 3):
            return (4,) if not hits[1] else ()
        if third == (3,):
            return (4,) if hits[0] else ()
    return ()


def bins(left, right, cuts):
    points = sorted({left, right, *(p for p in cuts if left < p < right)})
    return tuple((b, (b-a)/(right-left)) for a, b in zip(points, points[1:]))


def truth_bits(p, slot, mark):
    return sum(1 << test for test in range(len(p)) if mark <= p[test][slot])


def report(flags, batch):
    return tuple(sum(1 << i for i, flag in enumerate(flags) if flag & (1 << q))
                 for q in batch)


def complete(p, c, modulus):
    possibilities = []
    for i in range(4):
        cuts = [*(test[i] for test in p), *(pair[i//2] for pair in c)]
        if modulus:
            possibilities.append(tuple((F(j, modulus), F(1, modulus))
                                       for j in range(1, modulus+1)))
        else:
            possibilities.append(bins(F(0), F(1), cuts))
    law = defaultdict(F)
    for choice in product(*possibilities):
        marks = [mark for mark, _ in choice]
        flags = [truth_bits(p, i, mark) for i, mark in enumerate(marks)]
        mass = prod(prob for _, prob in choice)
        known = 0
        public = ()
        transcript = ()
        while batch := requests(public):
            hits = report(flags, batch)
            under = sum(1 << i for i in range(4)
                        if any(marks[i] <= c[q][i//2] for q in batch))
            transcript += ((batch, under & ~known, hits),)
            known |= under
            public += ((batch, hits),)
        law[transcript] += mass
    return law


@cache
def gap_patterns(fail, slots):
    # Invert the geometric gaps on complementary ranks, including an empty suffix.
    if not slots:
        return ((0, F(1)),)
    patterns = [(0, fail**len(slots))]
    if fail == 1:
        return tuple(patterns)
    for g, slot in enumerate(slots):
        mass = fail**g*(1-fail)
        if not mass:
            break
        for mask, weight in gap_patterns(fail, slots[g+1:]):
            if weight:
                patterns.append((mask | (1 << slot), mass*weight))
    assert sum(weight for _, weight in patterns) == 1
    return tuple((mask, weight) for mask, weight in patterns if weight)


def progressive(p, c):
    law = defaultdict(F)

    @cache
    def local(i, low, high):
        dist = defaultdict(F)
        for mark, mass in bins(low, high, (test[i] for test in p)):
            dist[truth_bits(p, i, mark)] += mass
        return tuple(dist.items())

    def visit(old, flags, known, public, transcript, mass):
        batch = requests(public)
        if not batch:
            law[transcript] += mass
            return
        new = tuple(max(old[g], *(c[q][g] for q in batch)) for g in range(2))
        patterns = []
        for g in range(2):
            survivors = tuple(i for i in range(2*g, 2*g+2) if not known & (1 << i))
            if new[g] == old[g]:
                patterns.append(((0, F(1)),))
            else:
                patterns.append(gap_patterns((1-new[g])/(1-old[g]), survivors))
        for left, right in product(*patterns):
            fresh = left[0] | right[0]
            choices = [local(i, old[i//2], new[i//2]) if fresh & (1 << i)
                       else ((flag, F(1)),) for i, flag in enumerate(flags)]
            for option in product(*choices):
                all_flags = tuple(flag for flag, _ in option)
                hits = report(all_flags, batch)
                new_event = (batch, fresh, hits)
                weight = mass * left[1] * right[1] * prod(w for _, w in option)
                visit(new, all_flags, known | fresh, public+((batch, hits),),
                      transcript+(new_event,), weight)

    visit((F(0), F(0)), (0,)*4, 0, (), (), F(1))
    return law


def stopped(modulus):
    def quant(x):
        return floor_at(F(x), modulus) if modulus else F(x)
    p = tuple(tuple(map(quant, test)) for test in PROBS)
    c = tuple(tuple(map(quant, pair)) for pair in CAPS)
    for q, row in enumerate(p):
        assert all(v <= c[q][i//2] for i, v in enumerate(row))
    direct = complete(p, c, modulus)
    lazy = progressive(p, c)
    assert sum(direct.values()) == 1 and direct == lazy
    schedules = set()
    proposed = F(0)
    true = F(0)
    unchanged_nonempty = False
    for transcript, mass in direct.items():
        seen = 0
        schedules.add(tuple(batch for batch, _, _ in transcript))
        for j, (_, fresh, hits) in enumerate(transcript):
            proposed += mass * fresh.bit_count()
            for mask in hits:
                seen |= mask
            unchanged_nonempty |= j > 0 and fresh == 0 and any(hits)
        true += mass * seen.bit_count()
    assert len(schedules) >= 6 and proposed > true and unchanged_nonempty
    return {"joint_private_and_public_transcripts": len(direct), "schedules": len(schedules),
            "total_probability": "1", "expected_installs": str(proposed),
            "expected_distinct_hits": str(true), "literal_integer_tapes": modulus**4 if modulus else 0}


def selected_empty():
    # Identical physical dots and tau=2 in both tests give p=1/2 and c=1.
    n = 32
    reach = F(1, 2)**n
    assert F(n) == 2*n*F(1, 2)
    return {"rows": n, "probability_of_reaching_second_level": str(reach),
            "second_level_caps_given_reach": n, "second_level_hits_given_reach": 0}


def stopped_moment():
    # Marginals range from a vanishing true probability under a full cap to
    # deterministic hits. The factors refer only to independent original rows.
    p = (F(1), F(1, 1 << 80), F(247, 1024), F(15, 16), F(1, 3))
    c = (F(1), F(1), F(1, 2), F(1), F(1, 2))
    allowance = 16
    x = 1+F(1, 4*allowance)
    a = 1+4*allowance
    factors = 0
    fixed_set_distributions = 0
    for modulus in (None, 8):
        true = tuple(floor_at(pi, modulus) for pi in p) if modulus else p
        cap = tuple(floor_at(ci, modulus) for ci in c) if modulus else c
        assert x**(1-a) < F(1, 2)
        for window in range(1 << len(p)):
            pool = [i for i in range(len(p)) if not window & (1 << i)]
            mu = sum(true[i] for i in pool)
            nu = sum(cap[i] for i in pool)
            extra = F(len(p), modulus) if modulus else F(0)
            assert nu <= 1+allowance*(mu+window.bit_count()+extra)
            mgf = F(1)
            states = {0: F(1)}
            for i in pool:
                pi, ci = true[i], cap[i]
                mgf *= 1+(x-1)*ci+(x**(1-a)-x)*pi
                next_states = defaultdict(F)
                for excess, weight in states.items():
                    for increment, probability in ((0, 1-ci), (1, ci-pi), (1-a, pi)):
                        next_states[excess+increment] += weight*probability
                states = next_states
                factors += 1
            assert mgf == sum(weight*x**excess for excess, weight in states.items())
            log_upper = (x-1)*nu+(x**(1-a)-x)*mu
            assert log_upper <= (x-1)+F(window.bit_count(), 4)+extra/4
            assert sum(states.values()) == 1
            fixed_set_distributions += 1
    return {"independent_row_factors": factors, "complete_excess_distributions": fixed_set_distributions,
            "largest_individual_cap_to_true_ratio_in_fixture": str(2**80)}


if __name__ == "__main__":
    print(json.dumps({"envelope": envelope_check(), "gap_precision": gap_precision(),
                      "stopped_continuous": stopped(None), "stopped_grid_16": stopped(16),
                      "conditional_obstruction": selected_empty(), "fixed_test_moments": stopped_moment()},
                     indent=2, sort_keys=True))
