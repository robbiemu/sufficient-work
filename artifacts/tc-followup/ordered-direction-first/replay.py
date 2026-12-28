"""Paid-prefix decision and reference checks on one Gram bank at a time."""
import csv
from functools import lru_cache
from pathlib import Path
import sys

from extremes import certificate, accepts
X = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(X/'exact-set'), str(X/'cutoff')]
from scan import exact, front, high, reverse
from bank import banks, query, SUBSETS

N = range(64)
K = 16


def grams(parts):
    totals = [list(map(sum, (row[:64] for row in g[:64]))) for g in parts]

    @lru_cache(maxsize=256)
    def moments(s, f, h):
        # The caller must have every candidate through depth h.
        rows = totals[h]
        z = sum(rows)
        def val(x, y):
            w = sum(sum(parts[h][i][j] for j in y) for i in x)
            return z - 4*(sum(rows[i] for i in x)+sum(rows[j] for j in y))+16*w
        return val(s, s), val(f, f), val(s, f)
    return moments


def price(group, task, l, parts, subset, tag, moments):
    assert len(parts) == l+1
    energy = [query(g, subset) for g in parts]
    assert energy[0] > 0 and all(a < b for a, b in zip(energy, energy[1:]))
    start = 0 if tag == 'head' else next(i for i, x in enumerate(energy)
                                          if 10*x >= 9*energy[-1])
    # The bank simulates an oracle for paid prefixes. No candidate has a
    # cached measurement. The full matrices are used for final scoring tests.
    depth = [start]*64
    def pair(i, h):
        assert h <= depth[i]
        return sum(parts[h][i][j] for j in subset), parts[h][i][i]
    def buy(i, h):
        assert depth[i] < h <= l
        depth[i] = h

    def order(h):
        return sorted(N, key=lambda i: exact(*pair(i, h), i, 1), reverse=True)
    s = tuple(sorted(order(start)[:K]))

    def callback(i, h):
        if h:
            assert depth[i]+1 == start+h
            buy(i, start+h)
        return pair(i, start+h)

    if start == l:
        f = s
    else:
        result = front(64, K, energy[start:], callback)
        f = tuple(result['winners'])
        assert depth == [start+x for x in result['depths']]
    assert all(depth[i] == l for i in f)
    init = depth[:]
    common = set(N)-set(f)-set(s)
    lost = set(s)-set(f)
    assert set(f)|common|lost == set(N)
    assert sum(init) >= K*l
    a0, b0, _ = moments(s, f, start)
    assert min(a0, b0) > 0

    def gap(h, want):
        # Only a linear combination of fully purchased rows at hidden depths.
        weights = {}
        for i in N:
            x = 4*int(i in s)-1
            y = 4*int(i in f)-1
            coeff = x-y if want else x+3*y
            if coeff:
                assert depth[i] == l
                weights[i] = coeff
        return sum(vi*vj*(parts[l][i][j]-parts[h][i][j])
                   for i, vi in weights.items() for j, vj in weights.items())

    def attempt(want):
        depth[:] = init
        forced, pool = (lost, common) if want else (common, lost)
        for i in forced:
            if depth[i] < l:
                buy(i, l)
        calls = 0
        while min(depth) < l:
            h = min(depth)
            assert {i for i in N if depth[i] < l} <= pool
            a, b, c = moments(s, f, h)
            if not want:
                b *= 9
                c *= 3
            calls += 1
            if certificate(a, b, c, gap(h, want), want):
                return want, depth[:], calls
            for i in N:
                if depth[i] == h:
                    buy(i, h+1)
        return accepts(*moments(s, f, l)), depth[:], calls

    def lower_side(yes, paid):
        # Lower bound for the opposing membership certificate, using only
        # keys visible at the end of this run. Absolute depths include start.
        depth[:] = paid
        def lower(i, h):
            if h == l:
                return exact(*pair(i, h), i, 1)
            return reverse(high(*pair(i, h), energy[-1]-energy[h], i, -1))
        point = max(lower(i, paid[i]) for i in common | lost)
        return (64-K)*l + sum(
            l if (i in s) != yes else next(
                h for h in range(start, l+1) if lower(i, h) > point)
            for i in f)

    yes, pos, pc = attempt(True)
    no, neg, nc = attempt(False)
    assert yes == no
    lb_pos = lower_side(yes, pos)
    lb_neg = lower_side(no, neg)
    # Fresh reference and an independent charge check after both paths end.
    depth[:] = [l]*64
    rank = order(l)
    assert tuple(sorted(rank[:K])) == f
    assert pair(rank[K], l)[0] > 0
    result = accepts(*moments(s, f, l))
    assert yes == result
    paid, other = (pos, neg) if yes else (neg, pos)
    assert other == [l]*64
    forced, pool = (lost, common) if yes else (common, lost)
    assert all(paid[i] == l for i in forced)
    h = min(paid)
    assert all(paid[i] == max(init[i], h) for i in pool)
    assert min(init) >= start and sum(paid)*3 <= sum(other)*4
    assert sum(pos)*3 <= sum(paid)*4
    initial_force = sum(l-init[i] for i in lost)
    first_step = sum(l-init[i] for i in common)
    assert sum(pos) >= sum(init)+initial_force
    assert sum(neg) >= sum(init)+first_step
    def reruns(t):
        # Conservative restart at every depth even for forced completions.
        return sum(start+(j*(j+1)-start*(start+1))//2 for j in t)
    return dict(group=group, task=task, proxy=tag, layers=l, start=start,
                hits=len(set(s) & set(f)), good=int(yes), full=64*l,
                membership=sum(init), positive=sum(pos), negative=sum(neg),
                optimal=sum(paid), resume_full=pos.count(l), calls=pc, reverse_calls=nc,
                restart=reruns(pos), reverse_restart=reruns(neg),
                pos_force=initial_force, neg_force=first_step,
                lower_pos=lb_pos, lower_neg=lb_neg,
                self_pos=int((yes or pos == neg) and sum(pos) <= lb_pos),
                self_neg=int((not no or pos == neg) and sum(neg) <= lb_neg),
                first_unfinished=h, reached=sum(i < l for i in paid),
                proxy_set=sum(1 << i for i in s), actual=sum(1 << i for i in f),
                membership_depth=''.join(format(i, 'x') for i in init),
                joint_depth=''.join(format(i, 'x') for i in paid))


def main():
    writer = None
    for group, task, name, l, prefixes, full in banks():
        if name != 'suffix':
            continue
        parts = prefixes+[full]
        moments = grams(parts)
        for j, subset in enumerate(SUBSETS):
            for proxy in ('head', 'suffix'):
                row = {'request': j}
                row.update(price(group, task, l, parts, subset, proxy, moments))
                if writer is None:
                    writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main()
