"""Verify releases against the full panel only after each policy finishes."""
import csv
from pathlib import Path
import sys
from reader import decision, exact, IDS, X
sys.path.insert(0, str(X/'cutoff'))
from bank import banks, query, SUBSETS
from extremes import accepts


def aggregates(parts):
    rows = [[sum(r[:64]) for r in g[:64]] for g in parts]
    totals = list(map(sum, rows))
    cached = {}

    def diag(a, h):
        if (a, h) not in cached:
            amt = sum(rows[h][i] for i in a)
            sub = sum(sum(parts[h][i][j] for j in a) for i in a)
            cached[a, h] = amt, totals[h]-8*amt+16*sub
        return cached[a, h]

    def fun(s, f, h):
        u, a = diag(s, h)
        v, b = diag(f, h)
        mixed = sum(sum(parts[h][i][j] for j in f) for i in s)
        return a, b, totals[h]-4*(u+v)+16*mixed
    return fun


def run(parts, subset, proxy, mode, moments, old):
    l = len(parts)-1
    en = tuple(query(g, subset) for g in parts)
    start = 0 if proxy == 'head' else next(i for i, x in enumerate(en) if 10*x >= 9*en[-1])
    observed = [-1]*64

    def value(i, h):
        return sum(parts[h][i][j] for j in subset), parts[h][i][i]

    def observe(i, h):
        assert (observed[i] == -1 and h == start) or observed[i]+1 == h
        observed[i] = h
        return value(i, h)

    def gram(i, j, h):
        assert h <= min(observed[i], observed[j])
        return parts[h][i][j]

    def sums(s, f, h):
        assert h <= min(observed)
        return moments(s, f, h)

    out = decision(start, en, observe, gram, sums, breadth=mode == 'breadth', wait=mode == 'wait')
    assert sum(observed) == out['cost'] and observed.count(l) == out['full']

    # Evaluation and hindsight price begin here.
    def rank(i, h):
        return exact(*value(i, h), i, 1)
    order = sorted(IDS, key=lambda i: rank(i, l), reverse=True)
    proxy_ids = sorted(IDS, key=lambda i: rank(i, start), reverse=True)
    s, f = tuple(sorted(proxy_ids[:16])), tuple(sorted(order[:16]))
    w, o = [rank(order[j], l)[0] for j in (15, 16)]
    assert w >= o > 0 and all(observed[i] == l for i in s)
    assert sum(1 << i for i in s) == int(old['proxy_set'])
    assert sum(1 << i for i in f) == int(old['actual'])
    passed = accepts(*moments(s, f, l))
    assert int(passed) == int(old['good'])
    assert not out['cases'] or passed
    assert mode != 'priority' or out['cost'] <= int(old['positive'])
    if mode == 'wait':
        assert out['cost'] == int(old['positive'])
        assert out['restart'] == int(old['restart'])
    # Changing just i can spoil this pass before the indicated depth.
    minimum = []
    for i in IDS:
        t = o if i in f else w
        b = l if i in s else next(j for j in range(start, l+1)
                                  if en[-1]-en[j] < t or
                                  (en[-1]-en[j] == t and value(i, j)[0] <= 0))
        if passed:
            assert observed[i] >= b
        minimum.append(b)
    lower = sum(minimum) if passed else 64*l
    return dict(start=start, direct=64*l, good=int(passed), hits=len(set(s) & set(f)),
                forced=lower, reached=minimum.count(l) if passed else 64, **out)


def main(jlist):
    with (X/'ordered-direction'/'prices.csv').open() as f:
        previous = {(r['task'], int(r['request']), r['proxy']): r for r in csv.DictReader(f)}
    writer = None
    for group, task, name, l, prefixes, full in banks():
        if name != 'suffix':
            continue
        parts = prefixes+[full]
        moments = aggregates(parts)
        for j in jlist:
            for tag in ('head', 'suffix'):
                for mode in ('priority', 'breadth', 'wait'):
                    r = dict(group=group, task=task, request=j, proxy=tag, mode=mode)
                    r.update(run(parts, SUBSETS[j], tag, mode, moments, previous[task, j, tag]))
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, fieldnames=list(r), lineterminator='\n')
                        writer.writeheader()
                    writer.writerow(r)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main([int(j) for j in sys.argv[1:]] or range(15))
