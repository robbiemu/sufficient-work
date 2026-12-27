"""Retrospective comparison of traversal policies for exact membership."""
from bisect import bisect_right
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
import sys
from pathlib import Path
from reader import cutoff_stream, once, waves

X = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(X/'exact-set'), str(X/'cutoff')]
from bank import SUBSETS, banks, dots, query, IDS
from scan import exact, high


def uniform(keys, k):
    """All n! arrival orders, averaged by rank among the relevant rows."""
    scores = sorted(u[-1] for u in keys)
    n = len(keys)
    # i's true key is no greater than any of its prior upper keys.
    counts = Counter((n-bisect_right(scores, a)) for row in keys for a in row[:-1])
    completed = Counter(n-bisect_right(scores, row[-2]) for row in keys)
    def average(c):
        return sum(Fraction(t*min(k, j+1), j+1) for j, t in c.items())
    return average(counts), average(completed)


def case(parts, full, subset, old):
    energy = [query(p, subset) for p in parts+[full]]
    depth = len(parts)
    q = energy[-1]
    assert q > 0 and all(a < b for a, b in zip(energy, energy[1:]))
    reports = [list(zip(dots(p, subset), [p[i][i] for i in IDS])) for p in parts+[full]]
    @lru_cache(None)
    def read(i, h):
        if h == depth:
            return exact(*reports[h][i], i, 1)
        return high(*reports[h][i], q-energy[h], i, 1)
    routes = {}
    for label, order, size in [('id', IDS, 1), ('reverse', IDS[::-1], 1)] + [
            ('chunk'+str(c), IDS, c) for c in (4, 8, 16)]:
        routes[label] = cutoff_stream(order, 16, depth, read, size)
    by_head = sorted(IDS, key=lambda i:read(i, 0), reverse=True)
    routes['ordered'] = cutoff_stream(by_head, 16, depth, read, screened=True)
    routes['waves'] = waves(64, 16, depth, read)
    for tag, u, d in [('head', 0, 1), ('p90', 9, 10), ('p15', 15, 16)]:
        j = next(j for j, val in enumerate(energy) if d*val >= u*q)
        routes[tag] = once(64, 16, depth, read, j)

    # The expectation, hindsight comparisons and verification use true scores.
    all_keys = [[read(i, j) for j in range(depth+1)] for i in IDS]
    for row in all_keys:
        assert all(a >= b for a,b in zip(row, row[1:]))
    expect, finished = uniform(all_keys, 16)
    truth = sorted(IDS, key=lambda i:all_keys[i][-1], reverse=True)
    boundary = all_keys[truth[15]][-1]
    target = sorted(truth[:16])
    assert sum(1 << i for i in target) == int(old['winner_mask'])
    optimal = int(old['optimal'])
    assert expect >= optimal == routes['waves']['visits']
    assert routes['waves']['full'] == int(old['up_full'])
    for ref in ('head', 'p90', 'p15'):
        c = routes[ref]
        h = c['start']
        assert c['full'] == (64 if h == depth else
                             sum(all_keys[i][h] >= boundary for i in IDS))
    out = dict(direct=64*depth, optimum=optimal, mean=expect, mean_full=finished)
    for label, r in routes.items():
        assert r.pop('ids') == target, (label, target)
        assert optimal <= r['visits'] <= 64*depth
        if 'dense' in r:
            assert r['visits'] <= r['dense'] <= 64*depth
        out.update({label+'_'+k: v for k, v in r.items()})
    return out


def run():
    with (X/'exact-set/prices.csv').open() as f:
        old = {(r['task'], int(r['query'])):r for r in csv.DictReader(f)}
    writer = None
    for group, task, name, layers, parts, full in banks():
        if name != 'suffix':
            continue
        for j, subset in enumerate(SUBSETS):
            row = dict(group=group, task=task, query=j, layers=layers)
            row.update(case(parts, full, subset, old.pop((task, j))))
            if not writer:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
    assert not old


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    run()
