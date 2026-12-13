"""Exact sparse-range control for the norm-only FI-IPS proposal envelope."""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path


def point_set(n, answers):
    assert 1 <= answers <= n
    return ([(F(1), F(i, n)) for i in range(1, answers + 1)]
            + [(F(0), F(1) + F(i, n)) for i in range(1, n - answers + 1)])


def example(n, answers, draws):
    points = point_set(n, answers)
    assert len(set(points)) == n
    q = (F(1), F(0))
    threshold = F(1)
    candidates = [x for x in points if sum(a*a for a in x) >= threshold**2]
    actual = [x for x in points if sum(a*b for a,b in zip(x,q)) >= threshold]
    j, m = len(candidates), len(actual)
    assert j == n and m == answers and 1 <= draws <= m
    expected = sum((F(j, m - i) for i in range(draws)), F(0))
    trial_limit = n.bit_length() - 1
    first_success = 1 - (1-F(m,j)) ** trial_limit
    return {'n': n, 'qualifying_rows': m, 'requested_distinct_rows': draws,
            'norm_envelope_rows': j, 'expected_proposals_numerator': expected.numerator,
            'expected_proposals_denominator': expected.denominator,
            'log2_n_trial_limit': trial_limit,
            'first_hit_probability_at_limit': [first_success.numerator, first_success.denominator]}


result = {'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          'one_qualifying_row': [example(n, 1, 1) for n in (4,16,256,4096)],
          'growing_sparse_range': [example(n, int(n**0.5), 1) for n in (16,256,4096)],
          'coupon_collection_boundary': [example(n, n, n) for n in (4,16,64)]}
print(json.dumps(result, indent=2, sort_keys=True))
