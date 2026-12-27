"""Compare two paid enclosures, including the two-block boundary panel."""
import csv
from pathlib import Path
import sys

from refine import reader, Refine, X, difference
sys.path.insert(0, str(X/'reviews/entry-certificate'))
from boundaries import trial


def control():
    q = (2, 1, 1)
    for mult in (1, 3):
        k = mult*4700
        rows = [(94*mult, 47*mult, 47*mult)]*15+[(k, 0, 0)]*2+[(-510*mult, 0, 0)]*47
        a = trial(q, rows)
        def visible(s, f, h):
            assert h == 0 and tuple(sorted(s)) == tuple(range(16))
            assert f == tuple(range(15))+(16,)
            return ((8*k)**2,)*3
        try:
            reader.difference = Refine(visible)
            b = trial(q, rows)
        finally:
            reader.difference = difference
        assert a == (34, 1, True, 1)
        assert b == ((34, 1, True, 1) if mult == 1 else (33, 2, True, 1))
        print('scale', k, 'old', a[0], 'refined', b[0], 'sets', b[1])


def summary():
    with Path(__file__).with_name('prices.csv').open() as f:
        table = list(csv.DictReader(f))
    assert len(table) == len({(r['task'], r['request'], r['proxy']) for r in table}) == 3120
    fields = ('prior', 'cost', 'retries', 'uniform', 'successes', 'full', 'restart')
    print('proxy view n changed early variable', *fields)
    for tag in ('head', 'suffix'):
        for q in ('0', '14', 'all'):
            keep = [x for x in table if x['proxy']==tag and q in ('all', x['request'])]
            print(tag, q, len(keep), sum(x['cost'] != x['prior'] for x in keep),
                  sum(int(x['cases']) > 0 for x in keep), sum(int(x['cases']) > 1 for x in keep),
                  *(sum(int(x[k]) for x in keep) for k in fields))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    control()
    summary()
