"""Check receipts against prior exact-set and paired gate outcomes."""
import csv
import json
from pathlib import Path

D = Path(__file__).resolve().parent


def read(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: v if k in ('task', 'proxy', 'group') or k.endswith(('_depth', '_path'))
                    else int(v) for k, v in row.items()}


def validate():
    old = {(r['task'], r['query']): r for r in read(D.parent/'exact-set'/'prices.csv')}
    gate = {(r['task'], r['tag'], r['name']): r for r in
            json.loads((D.parent/'gate'/'attempts.json').read_text()) if r['name'] != 'all'}
    rows = list(read(D/'prices.csv'))
    lookup = {(r['task'], r['request'], r['proxy']) for r in rows}
    assert len(lookup) == len(rows) == 3120
    assert lookup == {(t, j, k) for t, j in old for k in ('head', 'suffix')}
    for r in rows:
        j, tag, name = r['request'], r['proxy'], r['task']
        o = old[name, j]
        assert o['winner_mask'] == r['actual'] and o['group'] == r['group']
        assert o['both_positive'] and o['optimal'] == o['up'] <= r['membership']
        assert tag != 'head' or o['up'] == r['membership']
        if r['group'] == 'paired' and j in (0, 14):
            a = gate.pop((name, 'single' if j == 0 else 'average', tag))
            assert (a['depth'] or 0) == r['start']
            assert int(a['passed']) == r['good'] and a['hits'] == r['hits']
        l, b = r['layers'], r['start']
        s, f = r['proxy_set'], r['actual']
        assert 0 <= b <= l and r['full'] == l*64
        assert s.bit_count() == f.bit_count() == 16 and (s & f).bit_count() == r['hits']
        assert s != f or r['good'] == 1
        p, v = [[int(x, 16) for x in r[key]] for key in ('membership_depth', 'joint_depth')]
        assert len(p) == len(v) == 64 and min(p) >= b and max(v) <= l
        assert sum(p) == r['membership'] and sum(v) == r['optimal']
        assert all(x <= y for x, y in zip(p, v)) and min(v) == r['first_unfinished']
        assert all(p[i] == l for i in range(64) if f >> i & 1)
        for ok, key, suffix in [(1, 'positive', 'pos'), (0, 'negative', 'neg')]:
            forced = [(i, l-p[i]) for i in range(64)
                      if not f >> i & 1 and (s >> i & 1) == ok]
            assert sum(x for _, x in forced) == r[suffix+'_force']
            winner = ok == r['good']
            depths = v if winner else [l]*64
            assert sum(depths) == r[key] and all(depths[i] == l for i, _ in forced)
            assert 3*r[key] <= 4*r['optimal'] or not ok
            if r['self_'+suffix]:
                assert r[key] == r['optimal'] <= r['lower_'+suffix]
            assert sum(b+sum(range(b+1, x+1)) for x in depths) == r[
                'restart' if ok else 'reverse_restart']
            assert not ok or depths.count(l) == r['resume_full']
    assert not gate
    print('3120 set matches, 1560 identical head prices, 128 paired verdicts and overlaps')
    return rows


def report(rows):
    for name in ('head', 'suffix'):
        for j, tag in [(0, 'first'), (14, 'mean'), (None, 'all')]:
            group = [r for r in rows if r['proxy'] == name and j in (None, r['request'])]
            print(name, tag, 'n query query_singles full start set pos neg opt good equal',
                  'save save_good_miss save_neg self_pos self_neg complete',
                  'forced_pos forced_neg calls reverse_calls restart reverse_restart')
            for kind in ('primary', 'extra', 'paired', 'pooled'):
                g = [r for r in group if kind in ('pooled', r['group'])]
                def col(k):
                    return sum(r[k] for r in g)
                query = col('layers')
                sizes = [1]*4+[2]*6+[3]*4+[4]
                singles = sum(sizes[r['request']]*r['layers'] for r in g)
                saved = [r for r in g if r['positive'] < r['full']]
                print(kind, len(g), query, singles, col('full'), 64*col('start'),
                      col('membership'), col('positive'), col('negative'), col('optimal'),
                      col('good'), sum(r['hits'] == 16 for r in g), len(saved),
                      sum(r['hits'] < 16 for r in saved), sum(r['negative'] < r['full'] for r in g),
                      col('self_pos'), col('self_neg'), col('resume_full'),
                      col('pos_force'), col('neg_force'), col('calls'),
                      col('reverse_calls'), col('restart'), col('reverse_restart'))
            if j == 0:
                for r in group:
                    if r['task'] in ('70-math', 'openbook0-letter', 'challenge0-letter'):
                        print(r['task'], *(r[k] for k in ('start', 'hits', 'good', 'membership',
                                      'pos_force', 'positive', 'negative', 'optimal', 'full')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    report(validate())
