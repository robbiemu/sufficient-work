"""Price every request from its two cut keys, then compare saved receipts."""
import csv
from fractions import Fraction
from functools import cache
from pathlib import Path
import sys

from dual import cert

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X/'cutoff'))
from bank import banks, SUBSETS

ids = range(64)


def keys(parts, subset):
    energies = [sum(g[i][j] for i in subset for j in subset) for g in parts]
    assert energies[-1] > 0 and all(e < energies[-1] for e in energies[:-1])
    score, low, high = [], [], []
    for e, g in zip(energies, parts):
        k, lo, hi = [], [], []
        for i in ids:
            a, d = sum(g[i][j] for j in subset), g[i][i]
            assert d > 0 and a*a <= d*e
            k.append((Fraction(a*abs(a), d), 0, -i))
            v = energies[-1]-e
            lo.append((-v-Fraction(min(a, 0)**2, d), int(a >= 0), -i))
            hi.append((v+Fraction(max(a, 0)**2, d), -int(a <= 0), -i))
        score.append(k)
        low.append(lo if v else k)
        high.append(hi if v else k)
    return energies, score, low, high


def price(parts, data, b):
    energies, score, low, high = data
    if not energies[b]:
        raise ValueError('undefined proxy')
    L = len(parts)-1
    depths = range(b, L+1)
    f = set(sorted(ids, key=score[L].__getitem__)[-16:])
    s = set(sorted(ids, key=score[b].__getitem__)[-16:])
    o = set(ids)-f
    w, v = min(score[L][i] for i in f), max(score[L][i] for i in o)
    assert w > v
    x, y = [[3 if i in cut else -1 for i in ids] for cut in (s, f)]

    @cache
    def moments(h):
        def project(cut):
            return [4*sum(row[j] for j in cut)-sum(row[:64]) for row in parts[h][:64]]
        def dot(a, b):
            return sum(u*v for u, v in zip(a, b))
        xx, yy = project(s), project(f)
        return dot(x, xx), dot(y, yy), dot(x, yy)

    assert min(moments(b)[:2]) > 0
    p, q, t = moments(L)
    good = t > 0 and 25*t*t >= 16*p*q
    upper = [L if i in f else next(h for h in depths if high[h][i] < w) for i in ids]
    lower = [L if i in o else next(h for h in depths if low[h][i] > v) for i in ids]

    def joint(side, want):
        base = upper if side else lower
        fixed = [L if (x[i] != y[i]) == want else base[i] for i in ids]
        a = 3 if not side and not want else 1
        c = 3 if side and not want else 1
        delta = [a*x[i]+(-c if want else c)*y[i] for i in ids]
        support = [i for i in ids if delta[i]]
        assert all(fixed[i] == L for i in support)
        # Check all possible common depth floors, independently of the queue.
        for calls, h in enumerate(range(min(fixed), L+1)):
            paid = [max(j, h) for j in fixed]
            if h == L:
                return paid, sum(fixed)-sum(base), calls
            A, B, C = moments(h)
            gap = sum(delta[i]*delta[j]*(parts[L][i][j]-parts[h][i][j])
                      for i in support for j in support)
            if cert(a*a*A, c*c*B, a*c*C, gap, want):
                assert want == good
                return paid, sum(fixed)-sum(base), calls+1

    def opposite(paid):
        bound = max(low[paid[i]][i] for i in o)
        return 48*L+sum(L if (x[i] != y[i]) == good else
                        next(h for h in depths if low[h][i] > bound) for i in f)

    def restart(paid):
        return sum(b+sum(range(b+1, t+1)) for t in paid)

    pos, pf, pc = joint(True, True)
    neg, nf, nc = joint(True, False)
    down_y, _, _ = joint(False, True)
    down_n, _, _ = joint(False, False)
    up = pos if good else neg
    assert max(sum(pos), sum(neg)) == 64*L == max(sum(down_y), sum(down_n))
    alt = min(sum(down_y), sum(down_n))
    best = min(sum(up), alt)
    ly, ln = opposite(pos), opposite(neg)
    assert max(ly, ln) <= alt and 3*sum(pos) <= 4*best
    fmt = lambda z: ''.join(format(i, 'x') for i in z)
    fields = dict(layers=L, start=b, hits=len(s & f), good=int(good), full=64*L,
                  membership=sum(upper), positive=sum(pos), negative=sum(neg),
                  optimal=best, resume_full=pos.count(L), calls=pc, reverse_calls=nc,
                  restart=restart(pos), reverse_restart=restart(neg),
                  pos_force=pf, neg_force=nf, lower_pos=ly, lower_neg=ln,
                  self_pos=int(sum(pos) == sum(up) <= ly),
                  self_neg=int(sum(neg) == sum(up) <= ln),
                  first_unfinished=min(up), reached=sum(h < L for h in up),
                  proxy_set=sum(2**i for i in s), actual=sum(2**i for i in f),
                  membership_depth=fmt(upper), joint_depth=fmt(up))
    return fields, (sum(pos), sum(neg), sum(down_y), sum(down_n)), v[0]


def tagged(heads, tails):
    """Add one private visible unit coordinate per candidate."""
    cols = [heads]
    parts = []
    for k in range(len(tails)+1):
        if k:
            cols.append(tails[k-1])
        parts.append([[sum(z[i]*z[j] for z in cols)+int(i == j < 64)
                       for j in range(65)] for i in range(65)])
    return parts


def examples():
    # The first version did not explicitly require positive proxy query energy.
    sys.path.insert(0, str(X/'ordered-direction'))
    from replay import price as tested, grams
    for q in (1, 0):
        parts = tagged([0]*64+[q], [[1]*65])
        try:
            r = tested('test', 'domain', 1, parts, (64,), 'head', grams(parts))
        except AssertionError:
            assert q == 0
        else:
            assert q and r['good']
    print('proxy query energy one accepted and zero refused')

    for side, hits, expected in [(True, 15, (81,128,128,128)),
                                 (True, 4, (128,116,128,128)),
                                 (False, 15, (128,128,113,128)),
                                 (False, 4, (128,128,128,116))]:
        winners = set(range(hits)) | set(range(16, 32-hits))
        hi, lo = (4, -1) if side else (1, -4)
        parts = tagged([1 if side else -1]*64+[1],
                       [[hi if i in winners else lo for i in ids]+[2], [0]*64+[1]])
        row, charges, _ = price(parts, keys(parts, (64,)), 0)
        assert charges == expected and row['hits'] == hits
        print('upper yes/no, lower yes/no', *charges)

    signs = [1]*16+[-1]*48
    for j in ids:
        tail = signs[:]
        tail[j] *= -1
        parts = tagged(signs+[1], [tail+[1]])
        row, charges, _ = price(parts, keys(parts, (64,)), 0)
        assert charges == ((64,64,48,64) if j < 16 else (16,64,64,64))
        assert row['hits'] == 16 and row['good']
    print('single changed hidden reply, every possible last ID', 64)


def census():
    with (X/'ordered-direction'/'prices.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 3120
    saved = {(r['group'], r['task'], int(r['request']), r['proxy']): r for r in rows}
    assert len(saved) == len(rows)
    first, total, calls = [], 0, 0
    for group, task, name, L, prefix, full in banks():
        if name != 'suffix':
            continue
        assert len(prefix) == L
        parts = prefix+[full]
        for j, subset in enumerate(SUBSETS):
            data = keys(parts, subset)
            start = next(h for h, e in enumerate(data[0]) if 10*e >= 9*data[0][-1])
            for tag, b in [('head', 0), ('suffix', start)]:
                r, costs, outsider = price(parts, data, b)
                r.update(group=group, task=task, request=j, proxy=tag)
                assert outsider > 0 and costs[2:] == (64*L, 64*L)
                expected = saved.pop((group, task, j, tag))
                assert r.keys() == expected.keys()
                assert all(str(v) == expected[k] for k, v in r.items()), [
                    k for k in r if str(r[k]) != expected[k]]
                if j == 0 and tag == 'suffix':
                    first.append(r)
                calls += r['calls'] + r['reverse_calls']
                total += 1
    assert not saved and len(first) == 104
    print('receipts matching every field', total)
    print('upper certificate decisions by independent weight optimization', calls)
    print('first suffix requests, self-certified, passing, exact', len(first),
          sum(r['self_pos'] for r in first), sum(r['good'] for r in first),
          sum(r['hits'] == 16 for r in first))
    for name in ('membership', 'positive', 'optimal', 'pos_force', 'full', 'restart'):
        print(name, sum(r[name] for r in first))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    examples()
    census()
