#!/bin/bash
# Run from the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
x=artifacts/tc-followup
d="$x/exact-set"
r="$x/reviews/ordered-price"
shasum -a 256 -c "$r/inputs.sha256" >/dev/null
shasum -a 256 -c "$d/inputs.sha256" >/dev/null
shasum -a 256 -c "$x/angle-bits/inputs.sha256" >/dev/null
(cd "$d" && shasum -a 256 -c SHA256SUMS >/dev/null)
cd "$d"
python3.11 -B controls.py | cmp - controls.txt
python3.11 -B pairs.py | cmp - pairs.txt
python3.11 -B - <<'PY'
from fractions import Fraction
from itertools import product
import json
from scan import front
from pairs import X, all_data, Pilot, encoder, sweep, IDS, WIDTHS
from replay_words import pair_path

if not __debug__:
    raise RuntimeError('assertions required')

# Score explicit vectors. Each fixed prefix admits every pictured completion.
def possibilities(q, x):
    def report(w):
        return sum(a*b for a, b in zip(q, w)), sum(b*b for b in w)
    def value(w):
        a, d = report(w)
        return Fraction(a*abs(a), d)
    values = []
    for h in range(3):
        v = [value(x)]
        for t in (-8, -2, -1, 0, 1, 2, 8):
            v.append(value(x[:h+1] + tuple(t*a for a in q[h+1:])))
        values.append((report(x[:h+1]), min(v), max(v)))
    return values

ids = range(3)
cuts = 0
alphabet = tuple(product((-1, 1), (-1, 0, 1), (-1, 0, 1)))
prefixes = list(product(ids, repeat=3))
# Cumulative prices include a free first or last block.
costs = ((0, 1, 2), (0, 0, 3), (0, 2, 2), (0, 2, 7))
def totals(depths):
    return tuple(sum(c[h] for h in depths) for c in costs)
prices = {t: totals(t) for t in prefixes}
for a, b in product((0, 1), repeat=2):
    menu = [possibilities((a, b, 1), x) for x in alphabet]
    for rows in product(menu, repeat=3):
        order = sorted(ids, key=lambda i: (-rows[i][2][1], i))
        for k in (1, 2):
            cuts += 1
            wins, rest = order[:k], order[k:]
            def safe(t):
                return min((rows[i][t[i]][1], -i) for i in wins) > max(
                    (rows[i][t[i]][2], -i) for i in rest)
            possible = [t for t in prefixes if safe(t)]
            paths = []
            for sign, goal in ((1, wins), (-1, rest[::-1])):
                levels, path = [-1]*3, []
                def read(i, h):
                    assert h == levels[i]+1
                    levels[i] = h
                    if h:
                        path.append(i)
                    return rows[i][h][0]
                out = front(3, k, [a, a+b, a+b+1], read, sign)
                assert out['ordered'] == goal and out['winners'] == sorted(wins)
                assert out['path'] == path and out['depths'] == levels
                assert tuple(levels) in possible and all(levels[i] == 2 for i in goal)
                eligible = [prices[t] for t in possible if all(t[i] == 2 for i in goal)]
                assert totals(levels) == tuple(map(min, zip(*eligible)))
                paths.append(out)
            for u, v in (paths, paths[::-1]):
                lo, hi = u['opposite']
                assert lo <= len(v['path']) <= hi
            best = tuple(map(min, zip(*(prices[t] for t in possible))))
            chosen = totals(paths[k-1]['depths'])
            assert all(2*c <= 3*m for c, m in zip(chosen, best))
            assert best == tuple(map(min, zip(*(totals(t['depths']) for t in paths))))
assert cuts == 46656
print(cuts, 'two-block cuts, four price schedules and both directions passed')

for y in (-1, 1):
    def get(i, h):
        return (1, 1, -1)[i] + h*(1, 1, y)[i], 1+h
    up, down = (front(3, 2, [1, 2], get, z) for z in (1, -1))
    assert up['path'] == [0, 1] and up['opposite'] == (1, 3)
    assert len(down['path']) == 2+y
# A nested key interval alone cannot validate a reported sequence of norms.
assert front(2, 1, [1, 2], lambda i, h: (0, 2-h))['depths'] == [1, 1]
print('Inconclusive bracket and consistency boundary reproduced')

m = 1 << 32
gram = [[(1+(i == j))*m for j in IDS] for i in IDS]
for t in (0, 1):
    visible = [(2*m+i*t, 2*m) for i in IDS]
    for p in (encoder.Bins(gram, visible, m, 3, [3]*64),
              Pilot(gram, visible, m, 'fixed', [m+t]*64)):
        try:
            pair_path(p, lambda i, prev: (3*m+i*t, m+t, [m]*len(prev)))
        except AssertionError:
            order = sorted(IDS, key=p.lo.__getitem__, reverse=True)
            i, j = order[15], max(order[16:], key=p.hi.__getitem__)
            assert len(p.done) == 17 and (i, j) == (15, 16)
            assert {i, j} <= set(p.done) and p.lo[i] < p.hi[j]
        else:
            raise AssertionError('expected an unresolved pair')
print('Four original assertions after 17 purchases reproduced')

records = json.loads((X/'angle-bits/outcomes.json').read_bytes())
index = {(r['group'], r['task'], r['tag'], r['name']): r['trials'] for r in records}
released = full_count = 0
for group, task, tag, name, _, _, part, full, old in all_data():
    trials = index.pop((group, task, tag, name))
    n = sweep.TAGS[tag]
    gram = [r[:64] for r in part[:64]]
    visible = sweep.scores(part, n)
    vv = sweep.query(full, n)-sweep.query(part, n)
    hidden = [full[i][i]-gram[i][i] for i in IDS]
    def reply(i, prior):
        return (sum(full[i][64:64+n]), hidden[i], [full[i][j]-gram[i][j] for j in prior])
    for width in WIDTHS:
        trial = trials[str(width)]
        pilot = (Pilot(gram, visible, vv, 'fixed', hidden) if width == 'exact'
                 else encoder.Bins(gram, visible, vv, width, trial['payload']))
        selected, steps = pair_path(pilot, reply)
        assert steps == trial['pair'] and len(steps) == trial['costs']['pair']
        if selected is None:
            assert sorted(steps) == list(IDS)
            full_count += 1
        else:
            assert selected == sorted(old['reference']) and len(steps) < 64
            released += 1
assert not index and (released, full_count) == (1690, 214)
print(released, 'old early sets and', full_count, 'full fallbacks matched the paths and costs')
PY
