"""Work counts, no model timing. A 64-row completion is never a release."""
from collections import Counter
from pathlib import Path
import json

DIRECT = ('soft', 'hard')
TESTS = ('rank', 'hits', 'exact', 'decode', *DIRECT, 'free', 'known', 'union', 'tight', 'both')
CHECKS = (0, 16, 24, 32, 40, 48, 56, 60, 62, 63)


def cost(row, target):
    if 'violations' in row:
        return 64
    j = (row[target][0] if row[target] is not None else None
         ) if target in DIRECT else row['when'][target]
    return j if j is not None else 64


def group(requests, mode):
    b = [z['trials'][mode] for z in requests]
    print(' ', mode, 'invalid', sum('violations' in z for z in b), 'per rule (release/saved)')
    print('   ', ' '.join('%s %d/%d' % (key, sum(cost(z, key) < 64 for z in b),
               sum(64-cost(z, key) for z in b)) for key in TESTS))
    print('    best box certificate savings', ' '.join(
        '%s %d'%(k, sum(max(0, 64-z['hindsight'][k]) for z in b if 'hindsight' in z))
        for k in ('hits', 'exact', 'decode')))
    print('    union direction before decoder', sum(cost(z,'tight')<cost(z,'decode') for z in b),
          'before soft', sum(cost(z,'tight')<cost(z,'soft') for z in b),
          'bounded at first success', sum(bool(z.get('witness')) and z['witness'][1]==1 for z in b))
    for t in ('tight', 'both'):
        vals = [cost(z, t) for z in b]
        print('   ', t, 'cumulative by cap', *(sum(v <= k for v in vals) for k in CHECKS),
              'saved on grid', sum(64-next((k for k in CHECKS if k>=v),64) for v in vals))


def main(rows):
    assert len(rows) == 192
    print('Saved out of 2048. Cumulative caps', *CHECKS, 'then full completion')
    for tag in ('single', 'average'):
        for name in ('head', 'all', 'suffix'):
            a = [z for z in rows if z['tag']==tag and z['name']==name]
            assert len(a) == 32
            print(tag, name, 'rank', sum(z['discord']<=504 for z in a),
                'hits', sum(z['hits']>=12 for z in a), 'exact', sum(z['hits']==16 for z in a),
                'direction', sum(z['passed'] for z in a))
            for m in ('free', 'fixed', 'cap'):
                group(a, m)
    work = Counter()
    for z in rows:
        for v in z['trials'].values():
            work.update(v.get('work', {}))
    print('All shared-path simulation counters', sorted(work.items()))


if __name__ == '__main__':
    main(json.loads(Path(__file__).with_name('attempts.json').read_bytes()))
