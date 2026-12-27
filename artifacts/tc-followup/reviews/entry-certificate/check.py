"""Audit all three schedules with a separate ellipsoid bound and angle test."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import ceil, comb, isqrt, sqrt
from pathlib import Path
import sys

X = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(X/'cutoff'), str(X/'reviews'/'direction-cost')]
from bank import banks
from dual import cert

I = range(64)
REQUESTS = tuple(s for k in range(1, 5) for s in combinations(range(64, 68), k))


def upper(p, q, v, t, radii):
    """Bound squared support by a rational weighted Cauchy inequality."""
    if not radii or not any(radii):
        return ceil(p)
    b = F(q*q, v)
    c = p-b
    scale = 1 << 48
    r = sum(isqrt(int(x*scale**2))+1 for x in radii)
    s = F(16*r*r, scale**2)
    lam = t/(t-v)
    assert b >= 0 and c >= 0 and lam > 1
    # Find useful weights numerically. Every positive choice is safe.
    left, right = 0., 1.
    u, w, a, k = sqrt(b), sqrt(c), sqrt(s), float(lam-1)
    for _ in range(40):
        y = (left+right)/2
        if u/sqrt(y)+k*a/sqrt(1+k*y) > w/sqrt(1-y):
            left = y
        else:
            right = y
    terms = (u*sqrt(y), w*sqrt(1-y), a*sqrt(1+k*y))
    i, j, m = [1+int(scale*x/sum(terms)) for x in terms]
    return ceil((i+j+m)*max(b/i+lam*s/m, c/j+s/m))


def examine(parts, subset, proxy, rows, earlier):
    end = len(parts)-1
    energy = [sum(g[i][j] for i in subset for j in subset) for g in parts]
    tail = [energy[-1]-e for e in energy]
    start = 0 if proxy == 'head' else next(h for h, e in enumerate(tail) if 10*e <= energy[-1])
    dots = [[sum(g[i][j] for j in subset) for i in I] for g in parts]

    def actual(h, i):
        a = dots[h][i]
        return F(a*abs(a), parts[h][i][i]), 0, -i

    @lru_cache(None)
    def potential(h, i):
        if h == end:
            return actual(h, i)
        a = dots[h][i]
        return tail[h]+F(max(a, 0)**2, parts[h][i][i]), -int(a <= 0), -i

    order = sorted(I, key=lambda i: actual(end, i), reverse=True)
    s = frozenset(sorted(I, key=lambda i: actual(start, i), reverse=True)[:16])
    f = frozenset(order[:16])
    assert actual(end, order[16])[0] > 0

    def delta(winners):
        return {i: 4 if i in s else -4 for i in s ^ winners}

    @lru_cache(None)
    def anchor(h):
        z = [sum((3 if j in s else -1)*parts[h][i][j] for j in I) for i in I]
        return sum((3 if i in s else -1)*z[i] for i in I), z

    def visible(h, d):
        a, z = anchor(h)
        x = sum(z[i]*k for i, k in d.items())
        y = sum(k*l*parts[h][i][j] for i, k in d.items() for j, l in d.items())
        return a, a-2*x+y, a-x

    a, b, c = visible(end, delta(f))
    good = int(c > 0 and 25*c*c >= 16*a*b)
    lower = [end]*64
    if good:
        for i in set(I)-s:
            rival = [j for j in order if j != i][15]
            threshold = actual(end, rival)[0]
            for h in range(start, end+1):
                if tail[h] < threshold or (tail[h] == threshold and dots[h][i] <= 0):
                    lower[i] = h
                    break
    assert int(earlier['proxy_set']) == sum(1 << i for i in s)
    assert int(earlier['actual']) == sum(1 << i for i in f)
    assert int(earlier['good']) == good

    @lru_cache(512)
    def passes(h, winners, t, paid):
        # Accumulate d_0 and its projection one disjoint block at a time.
        d = delta(winners)
        unknown = dict(paid)
        centers = {}
        radii = []
        for i, j in paid:
            x, y = dots[j][i], t-tail[j]
            assert i in winners-s and y > 0 and x > 0
            centers[i] = -4*x/y
            radii.append(x*x/y-parts[j][i][i])
            assert radii[-1] >= 0
        p = q = 0
        for j in range(h+1, end+1):
            known = [i for i in d if unknown.get(i, end) >= j]
            k = sum(centers[i] for i in unknown if unknown[i] < j)
            x = sum(d[i]*(dots[j][i]-dots[j-1][i]) for i in known)
            e = energy[j]-energy[j-1]
            p += sum(d[i]*d[l]*(parts[j][i][l]-parts[j-1][i][l])
                     for i in known for l in known)+2*k*x+k*k*e
            q += x+k*e
        return cert(*visible(h, d), upper(p, q, tail[h], t, radii), True)

    def trace(mode):
        depths = [end if i in s else start for i in I]
        tests = menus = large = alternatives = largest = cases = 0
        known = {}
        while min(depths) < end:
            h = min(depths)
            keys = [potential(depths[i], i) for i in I]
            ranked = sorted(I, key=keys.__getitem__, reverse=True)
            leaders = [i for i in ranked if depths[i] == end][:16]
            unbought = [i for i in I if depths[i] < end]
            top = next(i for i in ranked if depths[i] < end)
            last = keys[leaders[-1]]
            fixed = keys[top] < last
            strong = last[0] > tail[h]
            if fixed or (strong and mode != 'wait'):
                best = frozenset(leaders)
                if (h, best) not in known:
                    tests += 1
                    known[h, best] = passes(h, best, None, ())
                if fixed:
                    if known[h, best]:
                        cases = 1
                        break
                    depths = [max(j, h+1) for j in depths]
                    continue
                if known[h, best]:
                    # Each candidate has a maximum number of displacements
                    # that still let it beat the best displaced finished row.
                    capacity = {i: sum(keys[i] > keys[k] for k in leaders) for i in unbought}
                    pools = [[i for i in unbought if capacity[i] >= m] for m in range(1, 17)]
                    size = 1+sum(comb(len(pool), m) for m, pool in enumerate(pools, 1))
                    if size > 256:
                        large += 1
                    else:
                        menus += 1
                        largest = max(size, largest)
                        options = ((m, chosen) for m, pool in enumerate(pools, 1)
                                   for chosen in combinations(pool, m))
                        for m, chosen in options:
                            tests += 1
                            alternatives += 1
                            team = frozenset(leaders[:-m]).union(chosen)
                            paid = tuple((i, depths[i]) for i in chosen)
                            if not passes(h, team, keys[leaders[-m]][0], paid):
                                break
                        else:
                            cases = size
                            break
            if not strong and mode == 'breadth':
                top = next(i for i in ranked if depths[i] == h)
            depths[top] += 1
        assert all(x >= y for x, y in zip(depths, lower))
        assert not cases or good
        restart = sum(start+sum(range(start+1, h+1)) for h in depths)
        if mode == 'wait':
            assert sum(depths) == int(earlier['positive']) and restart == int(earlier['restart'])
            if good:
                assert depths == [int(j, 16) for j in earlier['joint_depth']]
        return dict(start=start, direct=64*end, good=good, hits=len(s & f),
                    forced=sum(lower), reached=lower.count(end), cost=sum(depths),
                    full=depths.count(end), restart=restart, tests=tests, menus=menus,
                    too_many=large, alternatives=alternatives, largest=largest, cases=cases,
                    depths=''.join(format(h, 'x') for h in depths))

    for mode in ('priority', 'breadth', 'wait'):
        expected = rows[mode]
        fields = trace(mode)
        assert expected.keys()-fields.keys() == {'task', 'request', 'group', 'proxy', 'mode'}
        for key, value in fields.items():
            assert str(value) == expected[key], (expected['task'], subset, proxy, mode,
                                                 key, value, expected[key])


def main():
    def read(directory):
        with (X/directory/'prices.csv').open() as f:
            for row in csv.DictReader(f):
                yield (row['task'], int(row['request']), row['proxy']), row

    saved = {}
    for key, row in read('entry-direction'):
        assert row['mode'] not in saved.setdefault(key, {})
        saved[key][row['mode']] = row
    earlier = dict(read('ordered-direction'))
    assert len(saved) == len(earlier) == 3120
    panels = requests = first = individual = approvals = possible = 0
    for group, name, kind, n, parts, full in banks():
        if kind != 'suffix':
            continue
        panels += 1
        first += n
        for j, subset in enumerate(REQUESTS):
            individual += n*len(subset)
            for proxy in ('head', 'suffix'):
                key = (name, j, proxy)
                rows = saved.pop(key)
                assert len(rows) == 3 and all(x['group'] == group for x in rows.values())
                examine(parts+[full], subset, proxy, rows, earlier[key])
                requests += 3
                approvals += sum(int(r['cases']) > 0 for r in rows.values())
                possible += sum(int(r['cases']) for r in rows.values())
    assert not saved
    print(panels, 'panels', requests, 'receipts matched including decisions and costs')
    print(approvals, 'early approvals covering', possible, 'sets with repetitions')
    print('individual query blocks for first, mean and all', first, 4*first, individual)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main()
