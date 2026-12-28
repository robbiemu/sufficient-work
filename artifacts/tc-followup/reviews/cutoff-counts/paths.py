"""Independent raw Gram reconstruction. No imports from the study."""
import gzip
import json
from collections import Counter
from itertools import combinations, product
from math import atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path

X = Path(__file__).resolve().parents[2]
IDS = range(64)
VIEWS = [s for k in range(1, 5) for s in combinations(range(64, 68), k)]
T = [1, -1, 0, 2]
WIDTH = [0, 1, 2, 3, 4, 6, 'exact']
N = Counter()


def read(path):
    with gzip.open(X / path) as f:
        return json.load(f)


def cases():
    for task, j, loss in product(('challenge', 'easy', 'hellaswag', 'openbook'),
                                 range(8), ('letter', 'text')):
        name = f'{task}{j}-{loss}'
        yield 'primary', name, 6, f'grams/{name}.json.gz'
    for m, layers in [('70', 6), ('160', 12)]:
        for task, j in product(('common', 'program', 'quartz', 'wiki'), range(4)):
            name = f'{m}-{task}{j}'
            yield 'paired' if j else 'extra', name, layers, f'transfer/{name}.json.gz'
        for task in ('bool', 'math', 'extract', 'same'):
            name = f'{m}-{task}'
            yield 'paired', name, layers, f'fresh/{name}-reference-reference.json.gz'


def components(task, layers, ref, lines):
    raw = read(f'selection/{ref}')
    assert raw['ids'] == list(range(68))
    groups = dict(zip(raw['groups'], raw['grams'], strict=True))
    # Use the diagonal and last four columns from the packed upper triangle.
    def extract(vals):
        for i in range(68):
            end = 2346 - (67-i)*(68-i)//2
            for j in sorted({i} | set(range(max(64, i), 68))):
                n, b = vals[end-68+j].as_integer_ratio()
                assert (1 << 192) % b == 0
                yield (i, j), n*((1 << 192)//b)
    def add(items):
        out = Counter()
        for a in items:
            out.update(dict(extract(a)))
        return out
    if lines:
        book = read(f'selection/depth/{task}.json.gz')
        assert book['names'][0] == 'key'
        return [add([groups['head']] + [g[0] for g in book['grams']]), add(groups.values())]
    ans = [add([groups.pop('head')])]
    for j in reversed(range(layers)):
        new = add([groups.pop(f'attn{j}'), groups.pop(f'mlp{j}')])
        if j == layers-1:
            new.update(add([groups.pop('final')]))
        if j == 0:
            new.update(add([groups.pop('embedding')]))
        new.update(ans[-1])
        ans.append(new)
    assert not groups
    return ans


def truth(a, d, q, t):
    z = 16*a*a - t*t*q*d
    return (a >= 0 or z < 0) if t < 0 else (a > 0 and z > 0)


def open_plain(a, d, q, v, t):
    assert v > 0
    limit = (t*t*q - 16*v)*d
    if limit < 0:
        return True
    if t < 0:
        return a < 0 and 16*a*a >= limit
    return a > 0 and 16*a*a > limit


def cell(d, total, bits):
    theta = atan2(sqrt(total-d), sqrt(d))
    if bits == 'exact':
        return theta, theta
    step = pi/(2 << bits)
    x = theta/step
    assert abs(x-round(x)) > 1e-10
    return int(x)*step, (int(x)+1)*step


def interval(p, v, band):
    l, r = band
    def peak(s):
        if l <= atan2(v, s) <= r:
            return hypot(s, v)
        return max(s*cos(l)+v*sin(l), s*cos(r)+v*sin(r))
    return -peak(-p), peak(p)


def allocation(p, bands, energy):
    """Dynamic program over every possible contact and feasible connecting chord."""
    lo, hi = bands[0]
    assert 0 <= lo < hi <= 1
    if p <= 0:
        start, base = lo, p*sqrt(lo)
        bands = bands[1:]
    else:
        start = base = 0.
        energy = [p*p] + energy
    # Each node stores cumulative weight, mass and best prefix value. Maintain
    # which outgoing slopes still cross all intervening closed intervals.
    nodes = [(0., start, base, 0., float('inf'))]
    x = 0.
    for w, (l, u) in zip(energy, bands + [(1., 1.)], strict=True):
        assert w > 0
        x += w
        keep, scores = [], {}
        for a, y, val, low, high in nodes:
            for z in (l, u):
                if low*(x-a) <= z-y <= high*(x-a):
                    value = val + sqrt((x-a)*(z-y))
                    scores[z] = max(value, scores.get(z, -2.))
            low = max(low, (l-y)/(x-a))
            high = min(high, (u-y)/(x-a))
            if low <= high:
                keep.append((a, y, val, low, high))
        nodes = keep + [(x, z, v, 0., float('inf')) for z, v in scores.items()]
    return scores[1.]


def check(bounds, t, answer, expected):
    l, u = bounds
    assert l <= u and min(abs(l-t/4), abs(u-t/4)) > 1e-10
    active = l < t/4 < u
    assert active == expected and (active or (l > t/4) == answer)
    return active


def verify(group, task, layers, ref, bank, path):
    lines = path is None
    g = components(task, layers, ref, lines)
    assert bank['layers'] == layers
    if path:
        assert len(path['batch']) == len(VIEWS) and path['layers'] == layers
    for k, s in enumerate(VIEWS):
        row = bank['rows'][k]
        powers = [sum(h[min(i,j), max(i,j)] for i in s for j in s) for h in g]
        q = powers[-1]
        cut = 0 if lines else next(j for j, e in enumerate(powers) if 10*e >= 9*q)
        assert row['d'] == (layers if lines else cut) and cut < layers
        if path:
            r = path['batch'][k]
            assert cut == r['d90']
            assert r['eligible'] == [next(j for j, e in enumerate(powers)
                                           if 16*e >= (16-t*t)*q) for t in T]
        for i in IDS:
            ds = [h[i, i] for h in g]
            dots = [sum(h[i, j] for j in s) for h in g]
            a0 = d0 = e0 = 0
            for a, d, e in zip(dots, ds, powers):
                assert d > d0 and e > e0 and (a-a0)**2 <= (d-d0)*(e-e0)
                a0, d0, e0 = a, d, e
                N['group_checks'] += 1
            bit = 1 << i
            answers = [truth(dots[-1], ds[-1], q, t) for t in T]
            assert answers == [bool(mask & bit) for mask in row['truth']]
            p = dots[cut]/sqrt(ds[cut]*q)
            v = sqrt((q-powers[cut])/q)
            for b, width in enumerate(WIDTH):
                ends = interval(p, v, cell(ds[cut], ds[-1], width))
                for j, t in enumerate(T):
                    check(ends, t, answers[j], bool(row['amb'][b][j] & bit))
                    N['fixed'] += 1
            if lines:
                continue
            cells = [cell(d, ds[-1], 3) for d in ds[:-1]]
            bands = [(cos(r)**2 if r < pi/2 else 0., cos(l)**2) for l, r in cells]
            local = menu = True
            for h in range(layers):
                d, a, v = ds[h], dots[h], q-powers[h]
                for j, t in enumerate(T):
                    active = open_plain(a, d, q, v, t)
                    assert active == bool(r['plain'][j][h] & bit)
                    assert active or answers[j] == (t < 0)
                    N['plain'] += 1
                p = a/sqrt(d*q)
                if local:
                    ends = interval(p, sqrt(v/q), cells[h])
                    local = check(ends, 1, answers[0], bool(r['local'][h] & bit))
                    N['local'] += 1
                    N['local_amb'] += local
                if menu:
                    lo = max(bands[j][0]*d/ds[j] for j in range(h+1))
                    hi = min(bands[j][1]*d/ds[j] for j in range(h+1))
                    box = [(lo, hi)] + bands[h+1:]
                    energy = [(powers[j+1]-powers[j])/q for j in range(h, layers)]
                    ends = -allocation(-p, box, energy), allocation(p, box, energy)
                    menu = check(ends, 1, answers[0], bool(r['menu'][h] & bit))
                    N['menu'] += 1
                    N['menu_amb'] += menu
                assert local == bool(r['local'][h] & bit)
                assert menu == bool(r['menu'][h] & bit)


if __name__ == '__main__':
    assert __debug__
    fixed = read('cutoff/masks.json.gz')
    assert fixed['widths'] == WIDTH and fixed['thresholds'] == T
    assert fixed['subsets'] == list(map(list, VIEWS))
    banks = {(b['group'], b['task'], b['name']): b for b in fixed['banks']}
    paths = read('progressive/paths.json.gz')
    lookup = {(p['group'], p['task']): p for p in paths}
    assert len(lookup) == len(paths) == 104 and len(banks) == len(fixed['banks']) == 136
    for g, name, l, src in cases():
        verify(g, name, l, src, banks.pop((g, name, 'suffix')), lookup.pop((g, name)))
        if g == 'paired':
            verify(g, name, l, src, banks.pop((g, name, 'all')), None)
    assert not lookup and not banks
    for key in sorted(N):
        print(key, N[key])
