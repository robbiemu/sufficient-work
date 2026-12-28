"""Independent first-query schedules and an exhaustive two-step batch fork."""
import csv
import gzip
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from pathlib import Path


X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X / 'batches'))
import reader

IDS = range(64)


def bounds(i, dot, length, rest):
    if not rest:
        key = Fraction(dot * abs(dot), length), 0, -i
        return key, key
    lo = -rest - Fraction(min(dot, 0)**2, length), int(dot >= 0), -i
    hi = rest + Fraction(max(dot, 0)**2, length), -int(dot <= 0), -i
    return lo, hi


def tiny(i, row, h):
    x = row[:h+1]
    return bounds(i, sum(x)+x[0], sum(z*z for z in x), 2-h)


def fork(y, swap):
    rows = [(4, 0, y), (1, -2, 0), (-1, 4, 0), (-1, 0, 0)]
    if swap:
        rows[0], rows[1] = rows[1], rows[0]
    winner = int(swap)
    assert bounds(1-winner, 0, 5, 1)[1] < (1, 0, -winner)
    paths = []

    def visit(h, path):
        lo, hi = [], []
        for i, depth in enumerate(h):
            a, b = tiny(i, rows[i], depth)
            lo.append(a)
            hi.append(b)
        if lo[winner] > max(hi[i] for i in range(4) if i != winner):
            paths.append(path)
            return
        for i, j in combinations(range(4), 2):
            if h[i] == h[j] < 2:
                visit([z+int(t in (i, j)) for t, z in enumerate(h)], path+[(i, j)])

    visit([0]*4, [])
    best = min(map(len, paths))
    prefixes = {tuple(p[:2]) for p in paths if len(p) == best}
    first = ((0, 1), (0, 1))
    if y == 2:
        assert best == 2 and prefixes == {first}
    else:
        assert best == 3 and first not in prefixes
        assert min(len(p) for p in paths if tuple(p[:2]) == first) == 4


def small_panels():
    # Enumerate reachable states by issuing all legal pairs at each step.
    states = {(0,)*4}
    for _ in range(4):
        for h in list(states):
            for i, j in combinations(range(4), 2):
                if h[i] == h[j] < 2:
                    states.add(tuple(z+int(t in (i, j)) for t, z in enumerate(h)))
    assert len(states) == 21
    choices = [(2, 1, 1), (-2, -1, -1), (4, 0, -3), (1, -2, 0), (-1, 4, 0), (-1, 2, 0)]
    for rows in product(choices, repeat=4):
        ends = [[tiny(i, row, h) for h in range(3)] for i, row in enumerate(rows)]
        def upper(i, h):
            return ends[i][h][1]
        def bottom(i, h):
            return tuple(-z for z in ends[i][h][0])
        truth = sorted(range(4), key=lambda i: upper(i, 2), reverse=True)
        for k in (1, 2, 3):
            winners, losers = truth[:k], truth[k:]
            good = [h for h in states if min(ends[i][h[i]][0] for i in winners)
                    > max(upper(i, h[i]) for i in losers)]
            best = min(map(sum, good))
            got, steps, _ = reader.regroup(4, k, 2, 2, upper)
            assert got == sorted(winners) and 2*sum(steps) >= best
            required = []
            for read, side in ((upper, winners), (bottom, losers)):
                cut = min(read(i, 2) for i in side)
                required.append([next((j for j in (0, 1) if read(i, j) < cut), 2)
                                 for i in range(4)])
            assert min(2*sum(sorted(v, reverse=True)[::2]) for v in required) == best
            for a, b, c, d in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
                for start in range(3):
                    cost = min(sum(h) for h in good if min(h) >= start
                               and h[a] == h[b] and h[c] == h[d])
                    prices = []
                    for read, side, v in zip((upper, bottom), (winners, losers), required):
                        got, levels = reader.fixed([a, b, c, d], len(side), 2, 2, start, read)
                        assert got == sorted(side)
                        assert levels == [max(start, v[a], v[b]), max(start, v[c], v[d])]
                        prices.append(2*sum(levels))
                    assert min(prices) == cost


def bank():
    for key in ('challenge', 'easy', 'hellaswag', 'openbook'):
        for j in range(8):
            for loss in ('letter', 'text'):
                task = f'{key}{j}-{loss}'
                yield 'primary', task, 'grams/'+task
    for model in ('70', '160'):
        for key in ('common', 'quartz', 'wiki', 'program'):
            for j in range(4):
                task = f'{model}-{key}{j}'
                yield 'paired' if j else 'extra', task, 'transfer/'+task
        for key in ('bool', 'math', 'extract', 'same'):
            task = model+'-'+key
            yield 'paired', task, 'fresh/'+task+'-reference-reference'


def panel(name):
    with gzip.open(X / 'selection' / (name+'.json.gz')) as f:
        raw = json.load(f)
    assert raw['ids'] == list(range(68))
    grams = dict(zip(raw['groups'], raw['grams'], strict=True))
    layers = (len(grams)-3)//2
    stages = [['head']] + [[f'attn{j}', f'mlp{j}'] for j in reversed(range(layers))]
    stages[1].append('final')
    stages[-1].append('embedding')
    assert sorted(sum(stages, [])) == sorted(grams)
    prefixes = [sum(stages[:j+1], []) for j in range(layers+1)]

    def entry(part, i, j):
        value = grams[part][i*(137-i)//2+j-i]
        num, den = value.as_integer_ratio()
        assert (1 << 192) % den == 0
        return num*((1 << 192)//den)

    energy = [sum(entry(p, 64, 64) for p in parts) for parts in prefixes]
    assert all(0 < a < b for a, b in zip(energy, energy[1:]))
    start = next(h for h, e in enumerate(energy) if e*16 >= energy[-1]*15)

    @cache
    def observe(i, h):
        dot, length = (sum(entry(p, i, j) for p in prefixes[h]) for j in (64, i))
        assert length > 0 and dot*dot <= energy[h]*length
        return bounds(i, dot, length, energy[-1]-energy[h])

    return layers, start, observe


def policy(mode, b, layers, start, observe):
    # Recompute the completed cutoff from scratch. Pick the first eligible
    # group for serial order, or the leading eligible row for the other two.
    adaptive = mode == 'adaptive'
    d = 0 if adaptive else start
    h = [d]*64
    upper = [observe(i, d)[1] for i in IDS]
    order = list(IDS) if adaptive else sorted(IDS, key=upper.__getitem__, reverse=True)
    trace = [(i, d) for i in order]
    last, mixed = [None]*64, 0
    counts = [0]*layers
    while True:
        complete = sorted((i for i in IDS if h[i] == layers), key=upper.__getitem__, reverse=True)
        cut = upper[complete[15]] if len(complete) >= 16 else None
        eligible = [i for i in order if h[i] < layers and (cut is None or upper[i] > cut)]
        if not eligible:
            break
        lead = eligible[0] if mode == 'serial' else max(eligible, key=upper.__getitem__)
        level = h[lead]
        if adaptive:
            same = [i for i in IDS if h[i] == level]
            group = sorted(same, key=upper.__getitem__, reverse=True)[:b]
        else:
            begin = order.index(lead)//b*b
            group = order[begin:begin+b]
        assert len(group) == b and all(h[i] == level for i in group)
        mixed += len({last[i] for i in group}) > 1
        counts[level] += 1
        for i in group:
            last[i] = level, counts[level]
            h[i] += 1
            trace.append((i, h[i]))
            upper[i] = observe(i, h[i])[1]
    wins = sorted(complete[:16])
    assert len(wins) == 16
    expected = iter(trace)

    def read(i, depth):
        assert next(expected) == (i, depth)
        return observe(i, depth)[1]

    if adaptive:
        got, paid, mix = reader.regroup(64, 16, layers, b, read)
        assert got == wins and paid == counts and sum(mix) == mixed
    elif mode == 'fixed':
        got, paid = reader.fixed(order, 16, layers, b, d, read)
        assert got == wins and [paid[j//b] for j in IDS] == [h[i] for i in order]
    if mode != 'serial':
        assert next(expected, None) is None
    return wins, h, mixed


def certify(wins, history, b, layers, start):
    # Only the observed entries can be indexed here.
    outside = set(IDS)-set(wins)
    cut = min(history[i][-1][1] for i in wins)
    least = max(history[i][-1][0] for i in outside)
    a = [layers if i in wins else next(j for j, (_, u) in enumerate(row) if u < cut)
         for i, row in enumerate(history)]
    c = [layers if i in outside else next(j for j, (l, _) in enumerate(row) if l > least)
         for i, row in enumerate(history)]
    # Pack the tallest rows together, independently of the count by level.
    def pack(depths):
        return b*sum(sorted(depths, reverse=True)[::b])
    return pack(a), pack(c), pack(max(z, start) for z in a)


def first(filename):
    with (X / 'batches' / filename).open() as f:
        rows = [r for r in csv.DictReader(f) if r.get('query', '0') == '0']
    assert len(rows) == 624
    return {(r['task'], int(r['width'])): r for r in rows}


def audit():
    cert = first('certificate.csv')
    prices = first('prices.csv')
    totals = Counter()
    excess = {}
    for cohort, task, source in bank():
        layers, start, observe = panel(source)
        answers = []
        for b in (1, 4, 8, 16, 32, 64):
            winners, h, _ = policy('fixed', b, layers, start, observe)
            answers.append(winners)
            history = [[observe(i, j) for j in range(h[i]+1)] for i in IDS]
            lower, other, after = certify(winners, history, b, layers, start)
            paid = sum(h)
            assert lower <= after <= paid <= other
            s, serial, _ = policy('serial', b, layers, start, observe)
            f, flex, mixed = policy('adaptive', b, layers, start, observe)
            assert s == f == winners
            launched = {i for i in IDS if serial[i] > start}
            assert launched == {i for i in IDS if h[i] > start}
            extra = len(launched)
            restart = sum(serial)+start*extra
            full_restart = 64*start+layers*extra
            c, p = cert.pop((task, b)), prices.pop((task, b))
            assert c['group'] == p['group'] == cohort
            for key, value in dict(start=start, direct=64*layers, lower=lower, other=other,
                                   prefix=after-lower, grouping=paid-after, paid=paid,
                                   self_ok=int(paid == lower), serial=sum(serial),
                                   serial_restart=restart, extra_forwards=extra).items():
                assert int(c[key]) == value
            for key, value in dict(ideal=lower, p15=paid, p15_start=start, p15_calls=64+extra,
                                   p15_full=h.count(layers), p15_restart=full_restart,
                                   adaptive=sum(flex), adaptive_full=flex.count(layers), mixed=mixed).items():
                assert int(p[key]) == value
            if b == 16:
                assert serial == h
                if paid > lower:
                    excess[task] = lower, after-lower, paid-after, paid
                totals.update(dict(panels=1, direct=64*layers, minimum=lower, cost=paid,
                                   optimal=int(lower == paid), forwards=extra, restart=restart,
                                   full_restart=full_restart, prefix=after-lower, grouping=paid-after))
        truth = sorted(IDS, key=lambda i: observe(i, layers)[0], reverse=True)
        assert observe(truth[16], layers)[0][0] > 0
        assert all(sorted(truth[:16]) == ids for ids in answers)
    assert not cert and not prices
    assert excess == {'openbook0-letter': (176, 32, 0, 208), 'openbook2-letter': (208, 0, 48, 256),
                      '70-program2': (304, 0, 16, 320), '160-same': (704, 16, 0, 720)}
    assert totals == dict(panels=104, direct=47616, minimum=39072, cost=39184,
                          optimal=100, forwards=5168, restart=58736, full_restart=61824,
                          prefix=48, grouping=64)


if __name__ == '__main__':
    assert __debug__
    for swapped in (False, True):
        fork(2, swapped)
        fork(-3, swapped)
    small_panels()
    audit()
    print('Both ID orders, 1296 small panels, 624 first-query receipts and width-16 totals matched.')
