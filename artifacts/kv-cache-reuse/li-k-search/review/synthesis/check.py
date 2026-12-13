"""Exact three-row comparison of range draws and shared finite marks."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
import json
from math import comb, perm


MARKS = 8
ROWS = (5, 17, 23)
CAPS = ((4, 2, 4), (2, 4, 8), (8, 4, 8))
TRUE = ((2, 1, 3), (1, 3, 6), (5, 3, 5))
ORDERS = ((0, 2, 1), (2, 1, 0), (1, 0, 2))


def next_test(test, hits):
    if test == 0 and 5 not in hits:
        return 1
    if test == 1 and 17 not in hits:
        return 2
    return None


def hit_ids(test, marks):
    return tuple(row for row, mark, p in zip(ROWS, marks, TRUE[test]) if 0 < mark <= p)


def cap_law(test):
    """Binomial occupancy followed by distinct IDs in uniform random order."""
    distribution = {frozenset(): Fraction(1)}
    for cap in sorted(set(CAPS[test])):
        rows = tuple(i for i in ORDERS[test] if CAPS[test][i] == cap)
        size, probability = len(rows), Fraction(cap, MARKS)
        local = defaultdict(Fraction)
        for count in range(size + 1):
            mass = comb(size, count) * probability**count * (1 - probability)**(size - count)
            for order in permutations(rows, count):
                local[frozenset(order)] += mass / perm(size, count)
        expanded = defaultdict(Fraction)
        for previous, previous_mass in distribution.items():
            for selected, mass in local.items():
                expanded[previous | selected] += previous_mass * mass
        distribution = expanded
    assert sum(distribution.values()) == 1
    return distribution


@lru_cache(None)
def installed_law(test, old_marks):
    # The requested tests in this fixture form a prefix. Zero records an unseen row.
    outcomes = defaultdict(Fraction)
    for proposal, proposal_mass in CAP_LAWS[test].items():
        if not proposal_mass:
            continue
        choices = []
        for i, old_mark in enumerate(old_marks):
            previous_cap = max((caps[i] for caps in CAPS[:test]), default=0)
            cap = CAPS[test][i]
            if old_mark or i not in proposal or cap <= previous_cap:
                choices.append([(old_mark, Fraction(1))])
                continue
            admit = Fraction((cap - previous_cap) * MARKS, cap * (MARKS - previous_cap))
            options = [(0, 1 - admit)]
            options.extend(
                (mark, admit / (cap - previous_cap))
                for mark in range(previous_cap + 1, cap + 1)
            )
            choices.append(options)
        for joint in product(*choices):
            new_marks = tuple(mark for mark, _ in joint)
            mass = proposal_mass
            for _, probability in joint:
                mass *= probability
            if mass:
                outcomes[new_marks] += mass
    assert sum(outcomes.values()) == 1
    return outcomes


def oracle_law(test, previous, old_marks, prior_mass, output):
    for marks, probability in installed_law(test, old_marks).items():
        hits = hit_ids(test, marks)
        transcript = previous + (hits,)
        following = next_test(test, hits)
        if following is None:
            output[transcript] += prior_mass * probability
        else:
            oracle_law(following, transcript, marks, prior_mass * probability, output)


def calculation():
    direct = defaultdict(Fraction)
    for marks in product(range(1, MARKS + 1), repeat=len(ROWS)):
        test, transcript = 0, []
        while test is not None:
            hits = hit_ids(test, marks)
            transcript.append(hits)
            test = next_test(test, hits)
        direct[tuple(transcript)] += Fraction(1, MARKS ** len(ROWS))
    proposed = defaultdict(Fraction)
    oracle_law(0, (), (0,) * len(ROWS), Fraction(1), proposed)
    assert direct == proposed
    assert sum(direct.values()) == 1
    budgets = {}
    for length in (1, 2, 3):
        budgets[str(length)] = str(sum(p for trace, p in direct.items() if len(trace) == length))
    for size in range(1, 17):
        harmonic = sum(Fraction(1, j) for j in range(1, size + 1))
        draws = Fraction(0)
        for count in range(1, size + 1):
            draws += Fraction(size, size - count + 1)
            assert draws <= count * harmonic
    return {
        "marks_per_row": MARKS,
        "source_ids": ROWS,
        "complete_tapes": MARKS ** len(ROWS),
        "joint_transcripts": len(direct),
        "probability_by_reached_tests": budgets,
        "coupon_bound_max_group_checked": 16,
    }


CAP_LAWS = tuple(cap_law(test) for test in range(len(CAPS)))

if __name__ == "__main__":
    print(json.dumps(calculation(), indent=2))
