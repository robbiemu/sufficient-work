"""Prove each archived price from component Grams, without the priced readers."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, isqrt, lcm
from pathlib import Path
from runpy import run_path
import sys

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X/'reviews'/'entry-certificate'))
from check import upper   # Cauchy support bound in the earlier independent review
from dual import cert     # scalar weight test from the joint direction review
panels = run_path(str(X/'reviews'/'ordered-census'/'panels.py'))
ROWS, VIEWS = panels['ROWS'], panels['VIEWS']


def root(n):
    return isqrt(int(n))


def verify_edges(p, edges, charge, target):
    """Rule out every cheaper profile by a binary split on one demand."""
    todo = [p]
    while todo:
        q = todo.pop()
        if charge(q) >= target:
            continue
        incident = {}
        for i, a, j, b in edges:
            if q[i] < a and q[j] < b:
                incident.setdefault(i, []).append((a, j, b))
                incident.setdefault(j, []).append((b, i, a))
        assert incident, (q, charge(q), target)
        i = max(incident, key=lambda k: len(incident[k]))
        cut = sorted(x[0] for x in incident[i])[len(incident[i])//2]
        high, low = q[:], q[:]
        high[i] = cut
        for a, j, b in incident[i]:
            if a >= cut:
                low[j] = max(low[j], b)
        todo.extend((low, high))


def audit(g, view, name, row, lb, old, breadth, totals):
    end = len(g)-1
    energy, obs = panels['data'](g, view)
    v = [energy[-1]-x for x in energy]
    start = 0 if name == 'head' else next(j for j, x in enumerate(v) if 10*x <= energy[-1])

    def key(i, h):
        a, b = obs[i][h]
        return F(a*abs(a), b), 0, -i

    @cache
    def best(i, h):
        a, b = obs[i][h]
        return v[h]+F(max(0, a)**2, b), -int(a <= 0), -i

    actual = [key(i, end) for i in ROWS]
    rank = sorted(ROWS, key=actual.__getitem__, reverse=True)
    assert actual[rank[16]][0] > 0
    s = frozenset(sorted(ROWS, key=lambda i: key(i, start), reverse=True)[:16])
    f = frozenset(rank[:16])
    common = set(ROWS)-(s | f)

    @cache
    def anchor(h):
        z = [sum((3 if j in s else -1)*g[h][i][j] for j in ROWS) for i in ROWS]
        return sum((3 if i in s else -1)*z[i] for i in ROWS), z

    @cache
    def moment(h, team):
        # Recover Y from X and the sparse difference X-Y.
        p, z = anchor(h)
        d = {i: 4 if i in s else -4 for i in s ^ team}
        x = sum(u*z[i] for i, u in d.items())
        y = sum(u*w*g[h][i][j] for i, u in d.items() for j, w in d.items())
        q = p+y-2*x
        assert p > 0 and q > 0
        return p, q, p-x, y

    def body(h, team, t, paid):
        # On a segment between adjacent observed depths the difference is
        # a fixed row sum plus a scalar query multiple. Clear denominators.
        d = {i: 4 if i in s else -4 for i in s ^ team}
        shifts, radii = {}, {}
        for i, x in paid.items():
            a, b = obs[i][x]
            assert d[i] == -4 and a > 0 and t > v[x]
            shifts[i] = -4*a/(t-v[x])
            radii[i] = a*a/(t-v[x])-b
            assert radii[i] >= 0
        denom = lcm(*(u.denominator for u in shifts.values()))
        cuts = sorted({h, end, *paid.values()})
        dot = dict.fromkeys(cuts, 0)
        square = 0
        for x, y in zip(cuts, cuts[1:]):
            ids = [i for i in d if paid.get(i, end) >= y]
            multiple = sum(int(denom*shifts[i]) for i in paid if paid[i] <= x)
            sq = sum(d[i]*d[j]*(g[y][i][j]-g[x][i][j]) for i in ids for j in ids)
            proj = sum(d[i]*(obs[i][y][0]-obs[i][x][0]) for i in ids)
            power = energy[y]-energy[x]
            last = denom*denom*sq+multiple*(2*denom*proj+multiple*power)
            square += last
            for stop in cuts:
                if stop <= x:
                    dot[stop] += denom*proj+multiple*power
        return (F(square, denom**2), {x: F(q, denom) for x, q in dot.items()},
                F(last, denom**2), radii)

    p, q, t, _ = moment(end, f)
    good = t > 0 and 25*t*t >= 16*p*q
    assert good == bool(int(row['good'])) == bool(int(lb['passed']))
    assert int(row['hits']) == len(s & f)
    base = [end]*64
    if good:
        for i in set(ROWS)-s:
            cut = actual[[j for j in rank[:17] if j != i][15]][0]
            base[i] = next(h for h in range(start, end+1)
                           if v[h] < cut or (v[h] == cut and obs[i][h][0] <= 0))
    assert int(row['forced']) == sum(base) == int(lb['single'])
    assert int(row['reached']) == base.count(end)
    assert int(row['start']) == start and int(row['direct']) == 64*end
    levels = [int(x, 16) for x in row['depths']]
    assert len(levels) == 64 and all(base[i] <= levels[i] <= int(old['depths'][i], 16)
                                    for i in ROWS)
    assert sum(levels) == int(row['cost']) == int(lb['local'])
    assert levels.count(end) == int(row['full'])
    assert sum(start+sum(range(start+1, x+1)) for x in levels) == int(row['restart'])
    assert int(row['prior']) == int(old['cost']) == int(lb['priority'])
    assert int(breadth['cost']) == int(lb['breadth'])
    assert int(lb['best_seen']) == min(sum(levels), int(breadth['cost']))
    # Rebuild the priority path and all counts using support and weight bounds.
    stats = Counter()
    path = [end if i in s else start for i in ROWS]
    seen = {}
    while min(path) < end:
        h = min(path)
        leaders = sorted((i for i in ROWS if path[i] == end),
                         key=actual.__getitem__, reverse=True)[:16]
        available = {i: best(i, path[i]) for i in ROWS if path[i] < end}
        first = max(available, key=available.get)
        cut = actual[leaders[-1]]
        fixed = available[first] < cut
        if fixed or cut[0] > v[h]:
            team = frozenset(leaders)
            if (team, h) not in seen:
                p, q, t, at_h = moment(h, team)
                seen[team, h] = cert(p, q, t, moment(end, team)[3]-at_h, True)
                stats['tests'] += 1
            if fixed:
                if seen[team, h]:
                    stats['cases'] = 1
                    break
                path = [max(x, h+1) for x in path]
                continue
            if seen[team, h]:
                cap = {i: sum(x > actual[k] for k in leaders) for i, x in available.items()}
                menus = [[i for i in cap if cap[i] >= n] for n in range(1, 17)]
                size = 1+sum(comb(len(m), n) for n, m in enumerate(menus, 1))
                if size > 256:
                    stats['too_many'] += 1
                else:
                    stats['menus'] += 1
                    stats['largest'] = max(stats['largest'], size)
                    choices = ((n, a) for n, m in enumerate(menus, 1) for a in combinations(m, n))
                    for n, chosen in choices:
                        stats['alternatives'] += 1
                        stats['tests'] += 1
                        cut = actual[leaders[-n]][0]
                        team = frozenset(leaders[:-n]+list(chosen))
                        paid = {i: path[i] for i in chosen}
                        j = min(paid.values())
                        p, q, t, at_h = moment(h, team)
                        def safe(start_at):
                            a, b, _, radii = body(start_at, team, cut, paid)
                            known = moment(start_at, team)[3]-at_h
                            gap = known+upper(a, b[start_at], v[start_at], cut, radii.values())
                            return cert(p, q, t, gap, True)
                        if safe(h):
                            continue
                        if j == h:
                            break
                        stats['retries'] += 1
                        stats['uniform'] += max(paid.values()) == j
                        if not safe(j):
                            break
                        stats['successes'] += 1
                    else:
                        stats['cases'] = size
                        break
        path[first] += 1
    assert path == levels and (not stats['cases'] or good)
    for k in ('tests', 'alternatives', 'cases', 'menus', 'too_many', 'largest',
              'retries', 'successes', 'uniform'):
        assert stats[k] == int(row[k]), (row['task'], view, name, k, stats[k], row[k])
    totals['sets'] += stats['cases']
    totals['early'] += stats['cases'] > 0
    totals['retries'] += stats['retries']
    totals['successes'] += stats['successes']

    ready, one, pair, fourth, combined = (int(lb[k]) for k in
                                          ('ready', 'lower', 'paired', 'raised', 'combined'))
    assert sum(base) <= ready <= one <= pair
    assert combined == max(pair, fourth) <= int(lb['best_seen'])
    if sum(base) == combined:
        return

    @cache
    def fails(r, team):
        p, q, z, gap = moment(r, team)
        return not cert(p, q, z, moment(end, team)[3]-gap, True)

    def attack(r, team, cut, paid):
        if any(best(i, x) <= cut for i, x in paid.items()):
            return False
        if any(v[x] >= cut[0] for x in paid.values()):
            return True
        p, q, z, _ = moment(r, team)
        square, projections, last, radii = body(r, team, cut[0], paid)
        if len(paid) == 1:
            i, = paid
            x = paid[i]
            axial = projections[x]**2/v[x]
            perp = last-axial
            assert perp >= 0
            def sample(k):
                a = 4*radii[i]*k*cut[0]/(cut[0]-v[x])
                b = 4*radii[i]*(4-k)
                return square+a+b+2*(root(a*axial)+root(b*perp))
            gap = max(map(sample, range(5)))
        else:
            # Enclose each signed linear term on a 1/256 grid. The
            # distance from their interval sum to zero is a lower bound.
            a, b = [16*radii[i]*cut[0]/(cut[0]-v[x]) for i, x in paid.items()]
            x, y = paid.values()
            cross = root(a*b*F(min(v[x], v[y]), max(v[x], v[y])))
            lo = hi = 0
            for size, h in ((a, x), (b, y)):
                dot = projections[h]
                m = root(size*dot**2*256**2/v[h])
                lo += m if dot >= 0 else -m-1
                hi += m+1 if dot >= 0 else -m
            gap = square+a+b+2*cross+F(max(lo, -hi, 0), 128)
        return not cert(p, q, z, int(gap), True)

    def credit(d, r):
        raised = [i for i in ROWS if d[i] == r]
        all_rows = [r-base[i] for i in raised if i not in common]
        others = sorted(r-base[i] for i in raised if i in common)
        return sum(all_rows+others[-3:])

    assert 64*end-credit([end]*64, end) >= fourth
    for r in range(min(base), end):
        active = {i for i in ROWS if actual[i][0] >= v[r]}
        if len(active) < 16:
            continue
        def cost(d, many, k, lift=False):
            pool = {i for i in common if d[i] == r}
            avail = len(pool & active)
            increments = [end-d[i] for i in active-pool]
            extra = 0
            if many:
                if len(pool) < k:
                    return 64*end
                avail = min(avail, len(pool)-k)
            else:
                extra = max(0, len(pool)-k)
            increments.extend(end-r-int(j < extra) for j in range(avail))
            if len(increments) < 16:
                return 64*end
            return sum(d)+extra+sum(sorted(increments)[:16])-(credit(d, r) if lift else 0)

        d = [max(r, x) for x in base]
        assert cost(d, False, 2) >= pair and cost(d, True, 3) >= ready
        if cost(d, True, 3) >= pair and cost(d, True, 4, True) >= fourth:
            continue
        if fails(r, f):
            continue
        for i in ROWS:
            if d[i] == end:
                continue
            rest = [j for j in rank[:17] if j != i]
            if i in f and fails(r, frozenset(rest[:16])):
                d[i] = end
                continue
            team = frozenset(rest[:15]+[i])
            assert len(team & common) <= 1
            while d[i] < end and attack(r, team, actual[rest[15]], {i: d[i]}):
                d[i] += 1
        assert cost(d, True, 3) >= one and cost(d, False, 3) >= pair
        if cost(d, True, 4) >= pair and cost(d, True, 4, True) >= fourth:
            continue

        edges = []
        for i, j in combinations([k for k in ROWS if d[k] < end], 2):
            rest = [k for k in rank[:18] if k != i and k != j]
            def team(*members):
                t = frozenset(rest[:16-len(members)]+list(members))
                assert len(t) == 16 and len((t | {i, j}) & common) <= 2
                return t
            if i in f or j in f:
                if actual[rest[15]][0] > 0 and fails(r, team()):
                    edges.append((i, end, j, end))
                    continue
                for a, b in ((i, j), (j, i)):
                    h = d[a]
                    while h < end and attack(r, team(a), actual[rest[15]], {a: h}):
                        h += 1
                    if h > d[a]:
                        edges.append((a, h, b, end))
            cut = actual[rest[14]]
            if min(best(i, d[i]), best(j, d[j])) <= cut:
                continue
            both = team(i, j)
            y = end-1
            for x in range(d[i], end):
                while y >= d[j] and not attack(r, both, cut, {i: x, j: y}):
                    y -= 1
                if y < d[j]:
                    break
                edges.append((i, x+1, j, y+1))
        totals['conflicts'] += len(edges)
        verify_edges(d, edges, lambda q: cost(q, True, 4), pair)
        verify_edges(d, edges, lambda q: cost(q, True, 4, True), fourth)


def read(folder):
    with (X/folder/'prices.csv').open() as stream:
        for row in csv.DictReader(stream):
            yield (row['task'], int(row.get('request', row.get('query'))), row['proxy']), row


def main():
    local = dict(read('entry-local'))
    lower = dict(read('entry-lower'))
    original = {(k, row['mode']): row for k, row in read('entry-direction')}
    totals = Counter()
    for group, task, end, source, *_ in panels['sources']():
        g = panels['prefixes'](task, end, source)
        for j, view in enumerate(VIEWS):
            for name in ('head', 'suffix'):
                k = task, j, name
                row, lb = local.pop(k), lower.pop(k)
                assert row['group'] == group == lb['group']
                audit(g, view, name, row, lb, original[k, 'priority'], original[k, 'breadth'], totals)
                totals['checked'] += 1
                if j == 0 and name == 'suffix':
                    for key in ('combined', 'local', 'passed'):
                        totals[key] += int(lb[key])
                    totals['tight'] += int(lb['passed']) and lb['combined'] == lb['local']
                    totals['proxy'] += 64*int(row['start'])
                    totals['query'] += end
        del g
    assert not local and not lower and totals['checked'] == 3120
    for key in sorted(totals):
        print(key, totals[key])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    main()
