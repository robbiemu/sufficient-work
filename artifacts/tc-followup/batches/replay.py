"""Dense block counting only. No model or deployment time measurement."""
import csv
from functools import lru_cache
from pathlib import Path
import sys
from reader import fixed, regroup

X = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(X/'exact-set'), str(X/'cutoff')]
from bank import SUBSETS, banks, dots, query, IDS
from scan import exact, high

WIDTHS = (1, 4, 8, 16, 32, 64)
LABELS = ('id', 'cos', 'head', 'p90', 'p15')


def case(parts, full, subset, old):
    q = query(full, subset)
    depth = len(parts)
    energy = [query(p, subset) for p in parts]+[q]
    assert all(a < b for a, b in zip(energy, energy[1:]))
    values = [list(zip(dots(p, subset), [p[i][i] for i in IDS])) for p in parts+[full]]
    @lru_cache(None)
    def read(i, h):
        a, d = values[h][i]
        return exact(a, d, i, 1) if h == depth else high(a, d, q-energy[h], i, 1)
    def by_key(h):
        return sorted(IDS, key=lambda i: read(i,h), reverse=True)
    def stage(u, d):
        h = next(j for j,z in enumerate(energy) if d*z >= u*q)
        return h, by_key(h)
    cosine = sorted(IDS, key=lambda i: exact(*values[0][i], i, 1), reverse=True)
    plan = [(0, IDS), (0, cosine), (0, by_key(0)), stage(9,10), stage(15,16)]
    got = []
    for b in WIDTHS:
        runs = []
        for first, order in plan:
            winners, levels = fixed(order, 16, depth, b, first, read)
            replay, paid = fixed(order, 16, 1, b, 0, lambda i,h:read(i, depth if h else first))
            assert replay == winners
            runs.append((winners, levels, paid))
        got.append((b, runs, regroup(64, 16, depth, b, read)))
    # Reference and oracle costs start here.
    truth = by_key(depth)
    winners = sorted(truth[:16])
    assert sum(1<<i for i in winners) == int(old['winner_mask'])
    boundary = read(truth[15], depth)
    assert read(truth[16], depth)[0] > 0
    required = [next((j for j in range(depth) if read(i,j)<boundary), depth) for i in IDS]
    assert sum(required)==int(old['optimal'])
    for b, runs, adaptive in got:
        ids, counts, mixed = adaptive
        assert ids == winners
        needed = [(sum(j > h for j in required)+b-1)//b for h in range(depth)]
        assert all(a >= c for a,c in zip(counts,needed))
        assert all(a >= c for a,c in zip(counts,counts[1:]))
        out = dict(width=b, direct=64*depth, ideal=sum(needed)*b,
                   adaptive=sum(counts)*b, adaptive_full=counts[-1]*b,
                   mixed=sum(mixed))
        for label, (first, order), (ids, levels, paid) in zip(LABELS, plan, runs):
            assert ids == winners
            optimal = [max(first,max(required[i] for i in order[j:j+b]))
                       for j in range(0,64,b)]
            assert levels == optimal
            if first < depth:
                assert paid == [int(j>first) for j in levels]
                calls = 64+sum(paid)*b
                restart = first*64+sum(paid)*b*depth
            else:
                calls, restart = 64, 64*depth
            out[label] = sum(levels)*b
            out[label+'_full'] = levels.count(depth)*b
            out[label+'_start'] = first
            out[label+'_restart'] = restart
            out[label+'_calls'] = calls
            assert sum(needed)*b <= out[label] <= min(out['direct'], restart)
        if b == 1:
            assert out['adaptive'] == out['ideal'] == out['head']
        yield out


def run():
    with (X/'exact-set/prices.csv').open() as f:
        old = {(r['task'], int(r['query'])):r for r in csv.DictReader(f)}
    writer = None
    for group, task, name, layers, parts, full in banks():
        if name != 'suffix':
            continue
        for j, subset in enumerate(SUBSETS):
            for res in case(parts, full, subset, old.pop((task, j))):
                row = dict(group=group, task=task, query=j, layers=layers, **res)
                if not writer:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)
    assert not old


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    run()
