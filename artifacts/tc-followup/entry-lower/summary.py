"""Receipt checks, small branch enumeration and summarized prices."""
import csv
from itertools import product
from pathlib import Path
from random import Random
import sys
X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'entry-direction'))
from conflict import branch
from bounds import price


def controls():
    rng = Random(468)
    r, l = 1, 3
    pool = list(range(6))
    common = set(pool)
    qualified = set(range(20))
    full = 58*l
    trials = 0
    for _ in range(120):
        p = [rng.choice((1, 1, 1, 2, 3)) for i in pool]+[l]*58
        edges = []
        for _ in range(6):
            avail = [i for i in pool if p[i] < l]
            if len(avail) >= 2:
                i, j = rng.sample(avail, 2)
                edges.append((i, rng.randint(p[i]+1, l), j, rng.randint(p[j]+1, l)))
        for few, cap in product((True, False), (2, 3)):
            def charge(v):
                return price(v, common, qualified, r, l, few, cap)
            v = w = 64*l
            for x in product(*(range(t, l+1) for t in p[:6])):
                if x.count(l) < 2 or (x.count(r) <= cap) != few:
                    continue
                v = min(v, full+sum(x))
                if all(x[i] >= a or x[j] >= b for i, a, j, b in edges):
                    w = min(w, full+sum(x))
            assert charge(p) == v
            actual, (_, stops) = branch(p, edges, charge, 64*l)
            assert actual == w and stops == 0
            assert branch(p, edges, charge, 64*l, steps=2)[0] <= actual
            trials += 1
    print('exhaustive six-row comparisons', trials)


def main():
    with Path(__file__).with_name('prices.csv').open() as f:
        keys = {'proxy', 'task', 'group', 'book', 'pairs', 'fourth'}
        data = [{k: v if k in keys else int(v) for k, v in x.items()}
                for x in csv.DictReader(f)]
    assert len(data) == len({(x['query'], x['task'], x['proxy']) for x in data}) == 3120
    for x in data:
        assert x['single'] <= x['ready'] <= x['lower'] <= x['paired']
        assert x['combined'] == max(x['paired'], x['raised'])
        assert x['combined'] <= x['best_seen'] == min(x['local'], x['breadth'])
        assert x['local'] <= x['priority']
    cols = ['passed', 'single', 'ready', 'lower', 'paired', 'raised', 'combined',
            'priority', 'local', 'best_seen', 'capped', 'lift_capped']
    print('proxy view tight_local tight_best', *cols)
    for tag in ('head', 'suffix'):
        for j in (0, 14, 'all'):
            group = [x for x in data if x['proxy'] == tag and j in (x['query'], 'all')]
            print(tag, j, *(sum(x['passed'] and x['combined'] == x[key] for x in group)
                  for key in ('local', 'best_seen')), *(sum(x[k] for x in group) for k in cols))
    for label in ('160-program0', 'challenge0-text', 'openbook0-letter'):
        r = next(x for x in data if not x['query'] and x['task'] == label and x['proxy']=='suffix')
        print(label, *(r[k] for k in cols[1:8]))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    controls()
    main()
