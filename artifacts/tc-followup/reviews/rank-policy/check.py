"""Independent deterministic checks of the known-order policy interface."""

from collections import Counter
from fractions import Fraction
from functools import cmp_to_key
from itertools import combinations
from math import comb, prod, ulp
from pathlib import Path
from random import Random
import sys


PROBE = Path(__file__).resolve().parents[2] / "probes" / "rank-policy"
sys.path.insert(0, str(PROBE))
from policy import decide, MASS, suffix_sums, TABLE, unrank, WEIGHTS


IDS = tuple(range(64))
SLOT_WEIGHTS = tuple(
    513 ** (max(i, 63 - i) - 32) * 500 ** (63 - max(i, 63 - i))
    for i in IDS
)


def elementary(weights, degree):
    """Coefficient at the requested degree by forward polynomial expansion."""
    polynomial = [1] + [0] * degree
    for weight in weights:
        for i in range(degree, 0, -1):
            polynomial[i] += weight * polynomial[i - 1]
    return polynomial[degree]


def ticket_interval(subset, weights):
    """Sum lexicographically prior subset masses by their first differing row."""
    start = 0
    previous = -1
    prefix = 1
    for taken, row in enumerate(subset):
        remaining = len(subset) - taken - 1
        for earlier in range(previous + 1, row):
            start += prefix * weights[earlier] * elementary(weights[earlier + 1:], remaining)
        previous = row
        prefix *= weights[row]
    return start, start + prefix


def test_intervals():
    assert WEIGHTS == SLOT_WEIGHTS[:32] == SLOT_WEIGHTS[32:][::-1]
    assert MASS == elementary(SLOT_WEIGHTS[:32], 7)
    weights = (1, 3, 5, 2, 1, 4, 7)
    count = 0
    for degree in range(len(weights) + 1):
        table = suffix_sums(weights, degree)
        law = Counter(unrank(weights, table, degree, ticket) for ticket in range(table[0][degree]))
        expected = {rows: prod(weights[i] for i in rows) for rows in combinations(range(7), degree)}
        assert law == expected
        count += sum(law.values())
    rng = Random(412010)
    subsets = [tuple(range(7)), tuple(range(25, 32)), (0, 1, 2, 3, 4, 5, 31)]
    subsets.extend(tuple(sorted(rng.sample(range(32), 7))) for _ in range(48))
    for rows in subsets:
        start, stop = ticket_interval(rows, WEIGHTS)
        assert stop - start == prod(WEIGHTS[i] for i in rows)
        for ticket in (start, (start + stop) // 2, stop - 1):
            assert unrank(WEIGHTS, TABLE, 7, ticket) == rows
        if start:
            assert unrank(WEIGHTS, TABLE, 7, start - 1) < rows
        if stop < MASS:
            assert unrank(WEIGHTS, TABLE, 7, stop) > rows
    print("subset intervals", len(subsets), "half mass bits", MASS.bit_length(), "small tickets", count)


def inverse(order):
    return {value: rank for rank, value in enumerate(order)}


def inversions(order, target):
    ranks = inverse(target)
    return sum(ranks[i] > ranks[j] for i, j in combinations(order, 2))


def exact_order(keys):
    quotients = [value.as_integer_ratio() for value in keys]

    def compare(i, j):
        a, b = quotients[i]
        c, d = quotients[j]
        first, second = a * d, c * b
        return ((first < second) - (first > second)) or (i > j) - (i < j)

    return tuple(sorted(IDS, key=cmp_to_key(compare)))


def run_panel(proxy, keys, tickets):
    expected = exact_order(keys)
    paid = []
    draws = []

    def score(i):
        assert i not in paid
        paid.append(i)
        return keys[i]

    def draw(limit):
        assert limit == MASS
        ticket = tickets[len(draws)]
        draws.append(ticket)
        return ticket

    result = decide(proxy, score, draw)
    assert tuple(draws) == tickets
    assert result.sample == tuple(paid[:14])
    assert len(set(result.sample)) == 14
    assert len(set(result.sample) & set(proxy[:32])) == 7
    assert result.sample == tuple(i for i in proxy if i in result.sample)
    assert result.sampled_inversions == inversions(result.sample, expected)
    assert result.approved == (result.sampled_inversions == 0)
    assert result.order == (proxy if result.approved else expected)
    assert result.full_rows == len(paid) == (14 if result.approved else 64)
    if not result.approved:
        assert paid[14:] == [i for i in proxy if i not in result.sample]
    return result


def test_score_keys():
    keys = [i - 32 for i in IDS]
    keys[:10] = (
        2**53 + 1, float(2**53 + 1), Fraction(1, 10), 0.1, -0.0, 0,
        ulp(0.0), Fraction(1, 2**1074), Fraction(1, 3), float(Fraction(1, 3)),
    )
    expected = exact_order(keys)
    positions = inverse(expected)
    assert positions[0] < positions[1]
    assert positions[3] < positions[2]
    assert positions[4] + 1 == positions[5] and positions[6] + 1 == positions[7]
    assert positions[8] < positions[9]
    assert run_panel(expected, keys, (0, MASS - 1)).approved
    assert not run_panel(expected[::-1], keys, (MASS - 1, 0)).approved
    smoke = decide(IDS, lambda i: -i)
    assert smoke.approved and smoke.order == IDS and smoke.full_rows == 14
    print("mixed exact keys, ties, paid fallback and default draw smoke passed")


def full_keys(order):
    ranks = inverse(order)
    return [-ranks[i] for i in IDS]


def release_probability(order):
    """Count valid subsequences by last full rank, advancing one proxy row at a time."""
    ranks = inverse(order)
    active = {(0, 0, -1): 1}
    for i, weight in enumerate(SLOT_WEIGHTS):
        current = ranks[i]
        updated = active.copy()
        for (left, right, last), mass in active.items():
            if last >= current:
                continue
            if i < 32:
                if left == 7:
                    continue
                state = (left + 1, right, current)
            else:
                if left != 7 or right == 7:
                    continue
                state = (left, right + 1, current)
            updated[state] = updated.get(state, 0) + weight * mass
        active = updated
    return Fraction(sum(mass for (a, b, _), mass in active.items() if a == b == 7), MASS**2)


def moved(left, right):
    """Reverse-marked drivers from each half cross to the opposite end."""
    return right[::-1] + tuple(i for i in IDS if i not in left and i not in right) + left[::-1]


def test_threshold():
    assert release_probability(IDS) == 1
    assert release_probability(IDS[::-1]) == 0
    center_swap = IDS[:31] + (32, 31) + IDS[33:]
    inclusion = Fraction(WEIGHTS[-1] * elementary(WEIGHTS[:-1], 6), MASS)
    assert release_probability(center_swap) == 1 - inclusion**2
    keys = full_keys(center_swap)
    assert run_panel(IDS, keys, (MASS - 1, 0)).approved
    assert run_panel(IDS, keys, (MASS - 1, MASS - 1)).sampled_inversions == 1

    first_nine_order = moved(tuple(range(9)), ())
    assert inversions(IDS, first_nine_order) == 531
    original_risk = Fraction(elementary(WEIGHTS[9:], 7), MASS)
    assert release_probability(first_nine_order) == original_risk
    uniform_risk = Fraction(comb(55, 14), comb(64, 14))
    assert uniform_risk > Fraction(1, 20) > original_risk
    print("531 inversions, product-law and uniform approval", f"{float(original_risk):.12f}",
          f"{float(uniform_risk):.12f}")

    left, right = tuple(range(11, 16)), tuple(range(45, 51))
    order = moved(left, right)
    assert inversions(IDS, order) == 505
    retained_left = [SLOT_WEIGHTS[i] for i in IDS[:32] if i not in left]
    retained_right = [SLOT_WEIGHTS[i] for i in IDS[32:] if i not in right]
    expected_risk = Fraction(elementary(retained_left, 7) * elementary(retained_right, 7), MASS**2)
    assert release_probability(order) == expected_risk
    upper = Fraction(496_927_925, 10**10)
    assert Fraction(495, 10_000) < expected_risk < upper < Fraction(1, 20)
    keys = full_keys(order)
    checked = run_panel(IDS, keys, (0, 0))
    assert checked.approved
    bad_ticket = ticket_interval((0, 1, 2, 3, 4, 5, 11), WEIGHTS)[0]
    assert run_panel(IDS, keys, (bad_ticket, 0)).sampled_inversions == 7
    good_boundary = moved(left[:-1] + (16,), right)
    assert inversions(IDS, good_boundary) == 504
    boundary_risk = release_probability(good_boundary)
    assert expected_risk < boundary_risk < 1
    print("Kendall boundary approval", 504, f"{float(boundary_risk):.12f}",
          505, f"{float(expected_risk):.12f}")

    forbidden = set(left) | {63 - i for i in right}
    shared_risk = Fraction(elementary([w for i, w in enumerate(WEIGHTS) if i not in forbidden], 7), MASS)
    twice_risk = 1 - (1 - expected_risk)**2
    assert min(shared_risk, twice_risk) > Fraction(1, 20)
    print("invalid shared ticket and two-try approval", f"{float(shared_risk):.12f}",
          f"{float(twice_risk):.12f}")


def test_malformed_key():
    def score(i):
        return float("nan") if i == 7 else -i

    result = decide(IDS, score, lambda limit: 0)
    assert result.approved and result.full_rows == 14 and 7 not in result.sample
    ticket = ticket_interval((0, 1, 2, 3, 4, 5, 7), WEIGHTS)[0]
    try:
        decide(IDS, score, lambda limit: ticket)
    except ValueError:
        print("malformed unpurchased key can pass and the same purchased key raises")
    else:
        raise AssertionError("purchased NaN was accepted")


if __name__ == "__main__":
    assert __debug__
    test_intervals()
    test_score_keys()
    test_threshold()
    test_malformed_key()
