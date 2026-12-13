"""Exact checks of the norm-prefix proposal on sparse qualifying ranges."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb, isqrt
import json


def pair(rational):
    return [rational.numerator, rational.denominator]


def normalized_point(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def proposal_prefix(n, m, unit_circle):
    if unit_circle:
        threshold = Fraction(1, 2)
        good = [normalized_point(Fraction(i, 4 * n)) for i in range(1, m + 1)]
        bad = [normalized_point(1 + Fraction(i, n)) for i in range(1, n - m + 1)]
    else:
        threshold = Fraction(1)
        good = [(1, Fraction(i, n)) for i in range(1, m + 1)]
        bad = [(0, 1 + Fraction(i, n)) for i in range(1, n - m + 1)]
    points = good + bad
    assert len(set(points)) == n
    squared_norms = [x * x + y * y for x, y in points]
    if unit_circle:
        assert all(squared == 1 for squared in squared_norms)
        assert min(x for x, _ in good) >= Fraction(15, 17)
        assert all(x < 0 for x, _ in bad)
    order = sorted(range(n), key=squared_norms.__getitem__, reverse=True)
    prefix = [i for i in order if squared_norms[i] >= threshold**2]
    qualifying = {i for i in prefix if points[i][0] >= threshold}
    assert qualifying == set(range(m)) and len(prefix) == n
    return prefix, qualifying


def mean_from_proposal_transitions(prefix, qualifying, target):
    """Solve the first-step equations over sets of already returned row IDs."""
    @cache
    def remaining(seen):
        if len(seen) == target:
            return Fraction(0)
        successor_sum = Fraction(0)
        self_loops = 0
        for row in prefix:
            if row in seen or row not in qualifying:
                self_loops += 1
            else:
                successor_sum += remaining(seen | {row})
        return (len(prefix) + successor_sum) / (len(prefix) - self_loops)

    return remaining(frozenset())


def small_exact(n, m, target):
    prefix, qualifying = proposal_prefix(n, m, unit_circle=True)
    mean = mean_from_proposal_transitions(prefix, qualifying, target)
    expected = sum((Fraction(n, m - i) for i in range(target)), Fraction(0))
    assert mean == expected

    horizon = 4
    counts = {key: 0 for key in combinations(sorted(qualifying), target)}
    for proposals in product(prefix, repeat=horizon):
        found = set()
        for row in proposals:
            if row in qualifying:
                found.add(row)
            if len(found) == target:
                counts[tuple(sorted(found))] += 1
                break
    assert len(counts) == comb(m, target)
    assert len(set(counts.values())) == 1
    return {
        "points": n,
        "qualifying": m,
        "requested": target,
        "expected_proposals_from_state_equations": pair(mean),
        "proposal_horizon": horizon,
        "probability_returned_by_horizon": pair(Fraction(sum(counts.values()), n**horizon)),
        "completions_per_qualifying_subset": list(counts.values()),
    }


def sparse_case(n, m):
    results = []
    for unit_circle in (False, True):
        prefix, qualifying = proposal_prefix(n, m, unit_circle)
        # Count surviving proposal strings by the last proposal's failed row.
        unsuccessful = 1
        horizon = n.bit_length() - 1
        for _ in range(horizon):
            unsuccessful *= len(prefix) - len(qualifying)
        by_horizon = 1 - Fraction(unsuccessful, len(prefix) ** horizon)
        expected = mean_from_proposal_transitions(prefix, qualifying, 1)
        assert by_horizon <= Fraction(horizon * m, n)
        assert expected == Fraction(n, m)
        results.append((expected, by_horizon))
    assert results[0] == results[1]
    expected, by_horizon = results[0]
    return {
        "points": n,
        "qualifying": m,
        "norm_prefix": n,
        "expected_first_answer": pair(expected),
        "floor_log2_n": horizon,
        "probability_first_answer_by_limit": pair(by_horizon),
    }


def main():
    print(json.dumps({
        "coordinate_families": ["submitted", "unit circle with strict margin"],
        "sparse": [sparse_case(n, m) for n in (16, 64, 256, 1024)
                   for m in (1, isqrt(n))],
        "small_state_and_path_enumerations": [
            small_exact(8, 3, 2),
            small_exact(6, 3, 3),
            small_exact(4, 4, 4),
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
