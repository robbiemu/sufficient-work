"""Replay separate gate decisions on the retained paired Pythia panels."""
import json
from pathlib import Path
import sys

import rule

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/"omission"))
import sweep

MODES = ("free", "fixed", "cap")
IDS = rule.IDS


def hindsight(S, before, after, hit):
    """Smallest witness for at least 'hit' common winners in this box test.

    This diagnostic sees paid endpoints everywhere. It is not a policy.
    """
    lo, hi = before
    l, h = after
    out = [i for i in IDS if i not in S]
    result = 65
    for t in {u[i] for i in S for u in (lo, l)}:
        if sum(l[i] >= t for i in S) < hit or sum(h[i] < t for i in out) < 32+hit:
            continue
        need = max(0, hit-sum(lo[i] >= t for i in S))
        need += max(0, 32+hit-sum(hi[i] < t for i in out))
        result = min(result, need)
    return result


def simulate(part, full, n, mode):
    gram = [row[:64] for row in part[:64]]
    projected = sweep.scores(part, n)
    vv = sweep.query(full, n)-sweep.query(part, n)
    if mode == 'free':
        radii = None
    else:
        radii = [full[i][i]-gram[i][i] for i in IDS]
        assert min(radii) >= 0
        if mode == 'cap':
            failures = sum(radii[i] > gram[i][i] for i in IDS)
            if failures:
                return dict(violations=failures)
            radii = None

    def reply(i, previous):
        return (sum(full[i][64:64+n]), full[i][i]-gram[i][i],
                [full[i][j]-gram[i][j] for j in previous])

    args = gram, projected, vv, mode, radii
    main = rule.Pilot(*args)
    before = main.lo.copy(), main.hi.copy()
    answer = main.run(reply)
    soft, hard = rule.Pilot(*args).baseline(reply)
    answer.update(soft=soft, hard=hard)
    # Post-decision diagnostics start here.
    after = main.lo, main.hi
    F = frozenset(sweep.order(full, n)[:16])
    answer['hindsight'] = {key:hindsight(proxy, before, after, target)
                            for key, proxy, target in [('decode', F, 16), ('hits', main.S, 12),
                                                       ('exact', main.S, 16)]}
    sort = rule.top(main.lo)
    assert all(main.lo[a] > main.hi[b] for a, b in zip(sort, sort[1:]))
    assert sort == sweep.order(full, n)
    return answer


def verify(base, row, mode, exact):
    if 'violations' in row:
        assert mode == 'cap' and row['violations'] > 0
        return
    assert all(sorted(row[k]) == list(IDS) for k in ('path', 'direct_path'))
    w = row['when']
    rank, passed = base['discord'] <= 504, base['passed']
    for key, j in w.items():
        if j is not None:
            assert j == 0 or 16 <= j < 64
            assert dict(rank=rank, decode=True, exact=base['hits']==16, hits=base['hits']>=12,
                        free=passed, known=passed, union=passed, tight=passed,
                        both=passed and rank)[key]
            if key in row['hindsight']:
                assert row['hindsight'][key] <= j
    for key in ('soft', 'hard'):
        if row[key] is not None:
            assert row[key][1] == exact and row[key][0] >= row['hindsight']['decode']
    assert row['decoded'] == (exact if w['decode'] is not None else None)
    assert (row['witness'] is None) == (w['tight'] is None)
    for k1, k2 in [('known', 'free'), ('union', 'free'), ('tight', 'union'),
                   ('tight', 'known'), ('hits', 'exact'), ('decode', 'exact')]:
        if w[k2] is not None:
            assert w[k1] is not None and w[k1] <= w[k2]
    assert w['both'] == (max(w['tight'], w['rank']) if
                         None not in (w['tight'], w['rank']) else None)
    if w['tight'] is not None:
        paid = set(row['path'][:w['tight']])
        if mode == 'free':
            assert set(base['critical']) | set(base['same']) <= paid
            assert {i for i,f in enumerate(base['factors']) if f} <= paid
        elif mode == 'fixed':
            assert set(base['same']) <= paid


def run(tasks=sweep.TASKS):
    report = sweep.load(sweep.REPORT)
    prior = {(z['task'], z['tag'], z['name']):z
             for z in sweep.load(X/'omission'/'cases.json')}
    for task in tasks:
        panel = sweep.Panel(task, report)
        for tag, n in sweep.TAGS.items():
            for name, depth, part, old in sweep.masks(panel, tag):
                assert part is not panel.full
                trials = {mode:simulate(part, panel.full, n, mode) for mode in MODES}
                S, F, metrics = sweep.verify(panel, tag, part, old)
                base = prior[task, tag, name]
                assert depth == base['depth'] and all(base[k]==v for k,v in metrics.items())
                for mode, row in trials.items():
                    verify(base, row, mode, sorted(F[:16]))
                    if 'path' in row:
                        assert set(row['path'][:16]) == S
                yield dict(task=task, tag=tag, name=name, depth=depth, **metrics, trials=trials)


if __name__ == '__main__':
    assert __debug__
    print(json.dumps(list(run()), sort_keys=True, separators=(',', ':')))
