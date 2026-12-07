"""Exhaust the head-clock reveal, delayed rejections and adaptive true histories."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


M = 6
N = 2
H = 2
WEIGHTS = ((2, 4), (3, 1))
INITIAL = (0,) * N


def cut(query, row):
    head, level = query
    return min(M, WEIGHTS[head][row] * 2**level)


def previous(history, row, head=None):
    return max((cut(query, row) for query, _ in history
                if head is None or query[0] == head), default=0)


def asked(history):
    size = len(history)
    if size < 2:
        return size, 0
    seen = dict(pair for _, hits in history for pair in hits)
    if size == 2:
        if len(seen) == N and sum(seen.values()) % 3 == 0:
            return None
        return (1 if 0 in dict(history[1][1]) else 0), 1
    if size == 3:
        if len(seen) == N and sum(seen.values()) % 3 == 1:
            return None
        return 1 - history[2][0][0], 1
    if size == 4 and len(seen) < N:
        return 0, 2
    return None


def observed(query, marks):
    return tuple((i, u) for i, u in enumerate(marks)
                 if u and u <= cut(query, i))


def reference(all_marks):
    history = ()
    while (query := asked(history)) is not None:
        history += ((query, observed(query, all_marks)),)
    return history, all_marks


def branch_row(tape, unknown_or_u, history, query, row):
    if unknown_or_u:
        return ((unknown_or_u, F(1)),)
    head = query[0]
    a = previous(history, row, head)
    b = previous(history, row)
    p = cut(query, row)
    z = tape[H * row + head]
    assert z > a and b < M
    if z > p:
        return ((0, F(1)),)
    d = F(p - a, M - a)
    r = F(max(0, p - b), M - b)
    assert 0 <= r <= d <= 1
    success = r / d
    outcomes = []
    if success:
        outcomes.extend((u, success / (p - b)) for u in range(b + 1, p + 1))
    if success < 1:
        lo = max(p, b)
        outcomes.extend((u, (1 - success) / (M - lo)) for u in range(lo + 1, M + 1))
    assert sum(prob for _, prob in outcomes) == 1
    return outcomes


def complete_rows(marks, history):
    rows = []
    for i, known in enumerate(marks):
        if known:
            rows.append(((known, F(1)),))
        else:
            b = previous(history, i)
            assert b < M
            rows.append(tuple((u, F(1, M - b)) for u in range(b + 1, M + 1)))
    return product(*rows)


def exact_run(tape, probability, marks, history, rejected, recovered, missed_while_true,
              first_after_reject_and_aux_miss, semantic_law, stats):
    query = asked(history)
    if query is None:
        stats['total'] += probability
        stats['ever_resolved_rejection'] += probability * bool(rejected)
        stats['rejected_then_true'] += probability * recovered
        stats['some_true_hit_with_missing_head_proposal'] += probability * missed_while_true
        stats['first_true_after_rejection_and_missing_head_proposal'] += probability * first_after_reject_and_aux_miss
        stats[f'length_{len(history)}'] += probability
        for result in complete_rows(marks, history):
            us = tuple(u for u, _ in result)
            prob = probability
            for _, factor in result:
                prob *= factor
            semantic_law[(history, us)] += prob
        return

    head = query[0]
    per_row = (branch_row(tape, marks[i], history, query, i) for i in range(N))
    for result in product(*per_row):
        produced = tuple(u for u, _ in result)
        prob = probability
        new_rejected = set(rejected)
        for i, (u, factor) in enumerate(result):
            prob *= factor
            if not marks[i] and u and u > cut(query, i):
                new_rejected.add(i)
        hits = observed(query, produced)
        hit_rows = {i for i, _ in hits}
        already_true = {i for _, old_hits in history for i, _ in old_hits}
        aux_misses = {i for i in hit_rows if tape[H * i + head] > cut(query, i)}
        exact_run(tape, prob, produced, history + ((query, hits),), new_rejected,
                  recovered or bool(hit_rows & rejected),
                  missed_while_true or bool(aux_misses),
                  first_after_reject_and_aux_miss or bool((aux_misses & rejected) - already_true),
                  semantic_law, stats)


def run():
    dense = Counter()
    for us in product(range(1, M + 1), repeat=N):
        dense[reference(us)] += F(1, M**N)
    measured = Counter()
    stats = Counter()
    for tape in product(range(1, M + 1), repeat=N * H):
        exact_run(tape, F(1, M**(N * H)), INITIAL, (), set(), False, False, False,
                  measured, stats)
    assert sum(dense.values()) == stats['total'] == 1 and dense == measured
    assert all(v > 0 for v in stats.values())
    # A one-row incomparable constant illustrates why independent heads are different.
    first, second = F(1, 2), F(3, 4)
    independent_impossible_mask = first * (1 - second)
    conditional_first_hit = (second - first) / (1 - first)
    retained_given_proposal = conditional_first_hit / second
    print(json.dumps({
        'discrete_mark_count': M,
        'independent_head_tapes_exhausted': M**(N * H),
        'dense_true_tapes_exhausted': M**N,
        'matched_completed_tapes_and_adaptive_transcripts': len(dense),
        'total_variation': str(sum(abs(measured[k] - dense[k]) for k in measured | dense) / 2),
        'path_probabilities': {k: str(v) for k, v in sorted(stats.items())},
        'one_row_independent_heads_impossible_mask_probability': str(independent_impossible_mask),
        'one_row_second_head_retain_given_proposal_and_first_miss': str(retained_given_proposal),
    }, indent=2))


if __name__ == '__main__':
    run()
