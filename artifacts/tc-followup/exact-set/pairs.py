"""Recheck the pair decisions with exact paid scores, untouched pilot intervals."""
from collections import Counter
import json
from pathlib import Path
import sys
from keys import paid_pair

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'angle-bits'))
from replay_words import all_data, Pilot, encoder, sweep, metrics, IDS, WIDTHS


def closed(pilot):
    def tick(r, i):
        assert type(r) is int and r % 64 == 63-i
        return r // 64
    return [(tick(l, i), tick(u, i)) for i, (l, u) in enumerate(zip(pilot.lo, pilot.hi))]


def small():
    # Test both stops in the independent challenge at both paid widths.
    m = 1 << 32
    gram = [[(1+(i == j))*m for j in IDS] for i in IDS]
    for t in (0, 1):
        visible = [(2*m+i*t, 2*m) for i in IDS]
        for p in (encoder.Bins(gram, visible, m, 3, [3]*64),
                  Pilot(gram, visible, m, 'fixed', [m+t]*64)):
            order, paid = paid_pair(closed(p), 16, lambda i: (3*m+i*t, 3*m+t))
            assert order == (list(range(48, 64)) if t else list(range(16)))
            assert len(paid) == len(set(paid))
            print('same tick', 'strict' if t else 'tie', type(p).__name__,
                  'winners', order[0], 'through', order[-1], 'purchases', len(paid))
    assert paid_pair([(-2, -1), (-1, 0)], 1, lambda i: (-2+i, 4 if i==0 else 1))[0] == [0]
    assert paid_pair([(-2, -1), (-1, 0)], 1, lambda i: (-2+i, 3 if i==0 else 1))[0] == [1]
    assert paid_pair([(0, 0)]*3, 2, lambda _: 1/0) == ([0, 1], [])
    for bounds, val in [([(0, 1), (2, 1)], (0, 1)),
                        ([(0, 1)]*2, (0, 0)), ([(0, 1)]*2, (1.0, 1)),
                        ([(0, 1)]*2, (2, 1))]:
        try:
            paid_pair(bounds, 1, lambda _: val)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid input')
    print('negative order, closed endpoints, zero tie and four input guards checked')


def compare():
    records = json.loads((X/'angle-bits/outcomes.json').read_bytes())
    prior = {(r['group'], r['task'], r['tag'], r['name']): r['trials'] for r in records}
    totals = {width: Counter() for width in WIDTHS}
    for group, task, tag, name, _, _, part, full, old in all_data():
        saved = prior.pop((group, task, tag, name))
        n = sweep.TAGS[tag]
        gram = [row[:64] for row in part[:64]]
        visible = sweep.scores(part, n)
        vv = sweep.query(full, n) - sweep.query(part, n)
        rr = [full[i][i]-gram[i][i] for i in IDS]
        def answer(i):
            return sum(full[i][64:64+n]), full[i][i]
        for width in WIDTHS:
            if width == 'exact':
                p = Pilot(gram, visible, vv, 'fixed', rr)
            else:
                codes = [encoder.encode(gram[i][i], rr[i], width) for i in IDS]
                p = encoder.Bins(gram, visible, vv, width, codes)
            got, paid = paid_pair(closed(p), 16, answer)
            _, truth = metrics(part, full, n, old)
            assert got == truth
            assert len(paid) == len(set(paid))
            path = saved[str(width)]['pair']
            assert path == paid
            totals[width].update(requests=1, old=len(path), new=len(paid),
                                 paths_changed=int(path!=paid), wrong=int(got!=truth))
    assert not prior and len(records) == 272
    for width, counts in totals.items():
        print(width, dict(counts))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    small()
    compare()
