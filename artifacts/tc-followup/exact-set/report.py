"""Recompute counts and find the boundary examples in the saved receipt."""
from collections import Counter
from pathlib import Path
import csv


def table():
    with Path(__file__).with_name('prices.csv').open() as f:
        for row in csv.DictReader(f):
            yield {k: v if k in ('group', 'task') or k.endswith('_path') else int(v)
                   for k, v in row.items()}


def summary(rows):
    for label, group in [('first', [r for r in rows if r['query'] == 0]),
                         ('mean', [r for r in rows if r['query'] == 14]),
                         ('all', rows)]:
        print(label, 'group n q direct up full restart down optimal self save 17th>0')
        for kind in ('primary', 'extra', 'paired', 'all'):
            a = [r for r in group if kind == 'all' or r['group'] == kind]
            counts = Counter()
            for r in a:
                counts.update({k: r[k] for k in
                               ('queries', 'direct', 'up', 'up_full', 'up_restart',
                                'down', 'optimal', 'up_self', 'both_positive')})
                counts['save'] += int(r['up'] < r['direct'])
            print(label, kind, len(a), *(counts[k] for k in
                       ('queries', 'direct', 'up', 'up_full', 'up_restart', 'down',
                        'optimal', 'up_self', 'save', 'both_positive')))
        assert all(r['up'] == r['optimal'] and r['up_self']
                   and r['down'] == r['direct'] and r['both_positive']
                   and not r['equal'] for r in group)
    assert len(rows) == 1560 == len({(r['task'], r['query']) for r in rows})
    first = [r for r in rows if not r['query']]
    for r in [first[0], min(first, key=lambda z:z['up']/z['direct']),
              next(t for t in first if t['up']==t['direct'])]:
        print(r['task'], 'up direct full other-branch bound',
              *(r[k] for k in ['up','direct','up_full','up_lo','up_hi']))


if __name__ == '__main__':
    assert __debug__
    summary(list(table()))
