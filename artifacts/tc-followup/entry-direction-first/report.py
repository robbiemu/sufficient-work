"""Aggregate immutable receipts and compare both schedules with waiting."""
import csv
from pathlib import Path

D = Path(__file__).resolve().parent


def rows(path=D/'prices.csv'):
    with path.open() as f:
        for d in csv.DictReader(f):
            yield {k: v if k in ('task', 'group', 'mode', 'proxy', 'depths')
                   else int(v) for k, v in d.items()}


def check(data):
    store = {(x['task'], x['request'], x['proxy'], x['mode']): x for x in data}
    assert len(store) == len(data)
    for x in data:
        depth = [int(z, 16) for z in x['depths']]
        l, b = x['direct']//64, x['start']
        assert len(depth) == 64 and min(depth) >= b and max(depth) <= l
        assert sum(depth) == x['cost'] and depth.count(l) == x['full'] >= x['reached']
        assert sum(b+sum(range(b+1, j+1)) for j in depth) == x['restart']
        assert x['forced'] <= x['cost'] <= x['direct']
        assert bool(x['cases']) == (x['cost'] < x['direct'])
        assert not x['cases'] or x['good']
        assert x['cases'] <= 256 and (x['cases'] <= 1 or x['largest'] >= x['cases'])
        assert x['good'] or x['forced'] == x['direct']
        w = store[x['task'], x['request'], x['proxy'], 'wait']
        assert all(w[k] == x[k] for k in ('group', 'start', 'direct', 'good', 'hits',
                                          'forced', 'reached'))
        assert w['cases'] <= 1
        if x['mode'] == 'priority':
            assert (x['cases'] > 1) == (x['cost'] < w['cost'])
            assert all(int(z, 16) >= a for z, a in zip(w['depths'], depth))


def report(data):
    fields = ['direct', 'forced', 'cost', 'good', 'full', 'reached', 'restart', 'tests',
              'menus', 'too_many', 'alternatives']
    print('selection mode group n early variable exact hits_changed tight max_sets',
          *fields)
    for query, tag in [(0, 'first'), (14, 'mean'), (None, 'all')]:
        for proxy in ('head', 'suffix'):
            for mode in ('priority', 'breadth', 'wait'):
                for kind in ('primary', 'extra', 'paired', 'pooled'):
                    a = [x for x in data if x['proxy'] == proxy and x['mode'] == mode and
                         kind in ('pooled', x['group']) and query in (None, x['request'])]
                    if not a:
                        continue
                    print(proxy+'-'+tag, mode, kind, len(a), sum(x['cases'] > 0 for x in a),
                          sum(x['cases'] > 1 for x in a), sum(x['cases'] == 1 for x in a),
                          sum(x['hits'] < 16 and x['cases'] > 0 for x in a),
                          sum(x['forced'] == x['cost'] and x['good'] for x in a),
                          max(x['cases'] for x in a), *(sum(x[k] for x in a) for k in fields))
    for tag in ('head', 'suffix'):
        init = [x for x in data if not x['request'] and x['proxy'] == tag]
        for mode in ('priority', 'breadth', 'wait'):
            a = [x for x in init if x['mode'] == mode]
            if a:
                print(tag, mode, 'largest', [(x['task'], x['cases'], x['hits'], x['cost'])
                      for x in sorted(a, key=lambda x:x['cases'], reverse=True)[:2]])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    data = list(rows())
    assert len(data) == 9360
    check(data)
    report(data)
