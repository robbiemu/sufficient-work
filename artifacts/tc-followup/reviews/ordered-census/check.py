"""Check every saved field and the readers' full sequences of callback requests."""
from bisect import insort
from collections import Counter
import csv
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from math import comb, factorial
import sys

from panels import SRC, VIEWS, X, data, prefixes, rank_keys, sources

sys.path[:0] = [str(X / 'exact-set'), str(X / 'stream')]
from scan import front
from reader import cutoff_stream, once, waves


def ledger(folder):
    with (X / folder / 'prices.csv').open() as f:
        rows = list(csv.DictReader(f))
    by_call = {(r['group'], r['task'], int(r['query'])): r for r in rows}
    assert len(by_call) == len(rows) == 1560
    return by_call


def compare(saved, fields):
    assert fields.keys() == saved.keys()
    for col, value in fields.items():
        assert str(value) == saved[col], col


def priority(energy, rows, k, keys):
    lo, hi, order, scores = keys
    n, depth = len(rows), len(energy) - 1
    w, o = (scores[i] for i in order[k-1:k+1])
    fields = dict(queries=depth, direct=n*depth, winner_mask=sum(1 << i for i in order[:k]),
                  wins_positive=int(w > 0), both_positive=int(o > 0),
                  equal=int(o == w), gap_zero=int(o <= 0 <= w))
    for tag, sign in [('up', 1), ('down', -1)]:
        selected = order[:k] if sign > 0 else order[k:][::-1]
        others = order[k:] if sign > 0 else order[:k]
        upper, lower = (hi, lo) if sign > 0 else (lo, hi)
        cut = sign * upper[selected[-1]][-1]
        # A global sort of the eligible prefixes gives the interleaving offline.
        # Each row's keys decrease in this order. A proper prefix buys one step.
        eligible = [(sign*u, i) for i in range(n) for u in upper[i][:-1] if sign*u >= cut]
        path = [i for _, i in sorted(eligible, reverse=True)]
        purchases = Counter(path)
        h = [purchases[i] for i in range(n)]
        assert all(h[i] == depth for i in selected)
        assert all(sign * upper[i][h[i]] < cut for i in others)
        brackets = [max(sign * endpoints[i][h[i]] for i in others)
                    for endpoints in (lower, upper)]
        assert brackets[0] <= max(sign * lower[i][-1] for i in others) <= brackets[1] < cut
        def other_price(level):
            return depth*len(others) + sum(sign*x <= level for i in selected for x in lower[i])
        bounds = tuple(map(other_price, brackets))
        calls = []
        seen = [-1]*n
        def read(i, j):
            assert j == seen[i]+1
            calls.append(i)
            seen[i] = j
            return rows[i][j]
        answer = front(n, k, energy, read, sign)
        assert calls == list(range(n)) + path and seen == h
        assert answer == dict(ordered=selected, winners=sorted(order[:k]),
                              path=path, depths=h, opposite=bounds)
        fields.update({tag: len(path), tag+'_full': h.count(depth),
                       tag+'_path': sha256(bytes(path)).hexdigest()[:16],
                       tag+'_restart': sum(sum(range(1, a+1)) for a in h),
                       tag+'_lo': bounds[0], tag+'_hi': bounds[1],
                       tag+'_self': int(len(path) <= bounds[0])})
    assert fields['up_lo'] <= fields['down'] <= fields['up_hi']
    assert fields['down_lo'] <= fields['up'] <= fields['down_hi']
    return dict(fields, optimal=min(fields['up'], fields['down']))


def run_reader(hi, expected, method):
    """Demand the same row and depth on every callback, with no shared cache."""
    calls = []
    def read(i, h):
        calls.append((i, h))
        return hi[i][h]
    result = method(read)
    assert calls == expected
    return result


def chunk(hi, order, k, width, screened=False):
    n, depth = len(hi), len(hi[0])-1
    seen, path, costs = [], [], []
    checks = padded = dense = 0
    for start in range(0, n, width):
        group = order[start:start+width]
        counts = []
        for i in group:
            # Compare to the kth true score in all previous chunks, including
            # the hidden truths of discarded rows. They cannot change that cut.
            used = depth if start < k else sum(u >= seen[-k] for u in hi[i][:-1])
            if start >= k:
                checks += min(used+1, depth)
            path.extend((i, h) for h in range(used+1))
            counts.append(used)
        costs.extend(counts)
        dense += max(counts) * len(group)
        padded += len(group) * (max(counts) == depth)
        for i in group:
            insort(seen, hi[i][-1])
    eligible = sorted(i for i in order if hi[i][-1] >= seen[-k])
    out = run_reader(hi, path, lambda read: cutoff_stream(order, k, depth, read, width, screened))
    assert out == dict(ids=eligible, visits=sum(costs), full=costs.count(depth), dense=dense,
                       checks=checks, forwards=n+(n-costs.count(0) if screened else 0))
    out.pop('ids')
    return out, padded


@cache
def advance_chance(n, k, blockers):
    # Condition on the number of predecessors. Count all subsets containing
    # fewer than k strict blockers and average over all n arrival positions.
    other = n - 1 - blockers
    prob = sum(Fraction(sum(comb(blockers, j)*comb(other, m-j)
                            for j in range(min(m+1, k, blockers+1))), comb(n-1, m))
               for m in range(n)) / n
    assert prob == min(1, Fraction(k, 1+blockers))
    return prob


def uniform(hi, k):
    scores = [row[-1] for row in hi]
    def price(ranks):
        counts = Counter(sum(s > u for s in scores) for u in ranks)
        return sum(count*advance_chance(len(hi), k, j) for j, count in counts.items())
    return price(u for row in hi for u in row[:-1]), price(row[-2] for row in hi)


def wave(hi, k, cut, winners):
    n, depth = len(hi), len(hi[0])-1
    path = [(i, 0) for i in range(n)]
    ranks = sorted([(r[0], i, 0) for i, r in enumerate(hi)])
    widths = []
    while True:
        active = [r for r in reversed(ranks[-k:]) if r[2] < depth]
        if not active:
            break
        widths.append(len({h for _, _, h in active}))
        for event in active:
            ranks.remove(event)
            u, i, h = event
            assert u >= cut
            insort(ranks, (hi[i][h+1], i, h+1))
            path.append((i, h+1))
    out = run_reader(hi, path, lambda read: waves(n, k, depth, read))
    assert out == dict(ids=winners, visits=sum(u >= cut for row in hi for u in row[:-1]),
                       full=sum(row[-2] >= cut for row in hi), rounds=len(widths),
                       groups=sum(widths), peak=max(widths))
    out.pop('ids')
    return out


def fixed(hi, k, cut, winners, h):
    n, depth = len(hi), len(hi[0])-1
    survivors = [] if h == depth else sorted(
        [i for i in range(n) if hi[i][h] >= cut], key=lambda i: -hi[i][h])
    path = [(i, h) for i in range(n)] + [(i, depth) for i in survivors]
    out = run_reader(hi, path, lambda read: once(n, k, depth, read, h))
    visits = sum(depth if i in survivors else h for i in range(n))
    assert out == dict(ids=winners, visits=visits, start=h, forwards=n+len(survivors),
                       restart=visits+h*len(survivors), full=n if h == depth else len(survivors))
    out.pop('ids')
    return out


def streams(energy, keys, k, best):
    _, hi, order, _ = keys
    ids = list(range(len(hi)))
    winners = sorted(order[:k])
    cut = hi[order[k-1]][-1]
    mean, full = uniform(hi, k)
    fields = dict(optimum=best, direct=len(hi)*(len(energy)-1), mean=mean, mean_full=full)
    padded = {}
    head = sorted(ids, key=lambda i: -hi[i][0])
    for tag, perm, size in [('id', ids, 1), ('reverse', ids[::-1], 1), ('ordered', head, 1),
                            ('chunk4', ids, 4), ('chunk8', ids, 8), ('chunk16', ids, 16)]:
        result, padded[tag] = chunk(hi, perm, k, size, tag == 'ordered')
        fields.update({tag+'_'+name: v for name, v in result.items()})
    modes = {'waves': wave(hi, k, cut, winners)}
    for label, num, den in [('head', 0, 1), ('p90', 9, 10), ('p15', 15, 16)]:
        h = sum(v*den < num*energy[-1] for v in energy)
        modes[label] = fixed(hi, k, cut, winners, h)
    for tag, result in modes.items():
        fields.update({tag+'_'+name: v for name, v in result.items()})
    return fields, padded


def controls():
    # Query (1,1,1). The open upper score of row 0 equals the cut at k=2.
    # Rows 1 and 2 tie at that cut with distinct IDs.
    vecs = [(-1,1,1), (1,0,1), (1,1,0), (1,-1,-1), (-1,-1,-1), (1,1,1)]
    rows = [[(sum(v[:z]), sum(x*x for x in v[:z])) for z in (1,2,3)] for v in vecs]
    energy = [1,2,3]
    keys = rank_keys(energy, rows)
    _, hi, order, scores = keys
    assert order == [5,1,2,0,3,4] and scores[1] == scores[2] == 2
    assert hi[0][0] < hi[1][-1]
    for k in range(1, 6):
        p = priority(energy, rows, k, keys)
        stream, _ = streams(energy, keys, k, p['optimal'])
        assert stream['waves_visits'] == p['up']
        for h in range(3):
            fixed(hi, k, hi[order[k-1]][-1], sorted(order[:k]), h)
        pay = Counter()
        for perm in permutations(order):
            for width in [1,2,4,6]:
                out, _ = chunk(hi, perm, k, width)
                if width == 1:
                    pay.update(out)
        assert [Fraction(pay[z], factorial(6)) for z in ('visits', 'full')] == [
            stream['mean'], stream['mean_full']]
    print('Six rows, five cuts, 720 orders each, four chunk widths and all three screens')
    # At the census dimensions every early head can still beat a zero cut.
    rows = [[(-1, 1), (0, 2)]]*48 + [[(1, 1), (2, 2)]]*16
    keys = rank_keys([1, 2], rows)
    p = priority([1, 2], rows, 16, keys)
    s, _ = streams([1, 2], keys, 16, p['optimal'])
    assert p['optimal'] == s['reverse_visits'] == 16 and s['id_visits'] == 64
    assert s['mean'] == 64 - Fraction(48, 17)
    print('Late winners, ID 64, reverse 16, optimum 16, uniform', s['mean'])


def run():
    exact, stream = ledger('exact-set'), ledger('stream')
    counts, summary, shortcuts = Counter(), {}, Counter()
    for group, task, depth, source, ref, key in sources():
        grams = prefixes(task, depth, source)
        counts[group] += 1
        counts['components'] += 2*depth + 3
        records = json.loads((SRC / 'results' / (ref + '.json')).read_bytes())['rows']
        for j, view in enumerate(VIEWS):
            energy, rows = data(grams, view)
            keys = rank_keys(energy, rows)
            if j in (0, 14):
                tag = 'single' if j == 0 else 'average'
                assert keys[2][:16] == records[tag][key]['methods']['chosen']['reference']
                counts['references'] += 1
            base = dict(group=group, task=task, query=j, layers=depth)
            lookup = group, task, j
            p = priority(energy, rows, 16, keys)
            compare(exact.pop(lookup), base | p)
            assert p['both_positive'] and not p['equal'] and p['up_self']
            assert p['down'] == p['direct'] and p['up'] == p['optimal']
            _, hi, order, scores = keys
            cut = hi[order[15]][-1]
            # Only a paid outsider whose final score has been seen can witness
            # the second shortcut. Its last proper upper key caused the purchase.
            simple = p['up'] <= 48 * depth
            seen = any(hi[i][-2] >= cut and scores[i] >= 0 for i in order[16:])
            shortcut = 'floor' if simple else 'observed' if seen else 'bracket'
            shortcuts['all', shortcut] += 1
            if j == 0:
                shortcuts['first', shortcut] += 1
            s, padded = streams(energy, keys, 16, p['optimal'])
            compare(stream.pop(lookup), base | s)
            assert s['waves_visits'] == p['up'] and s['waves_full'] == p['up_full']
            visits = [s[z+'_visits'] for z in ['id', 'reverse', 'ordered']]
            assert all(p['optimal'] <= z <= p['direct'] for z in visits)
            metrics = dict(calls=1, batches=depth, query_examples=len(view)*depth,
                           direct=p['direct'], up=p['up'], full=p['up_full'], restart=p['up_restart'],
                           save=int(p['up'] < p['direct']), self=p['up_self'], reverse=p['down'],
                           single=s['id_visits'], single_full=s['id_full'], backward=s['reverse_visits'],
                           expected=s['mean'], expected_full=s['mean_full'],
                           **{f'dense_full{b}': padded[f'chunk{b}'] for b in (4, 8, 16)})
            for band in ['all'] + (['first', group] if j == 0 else ['mean'] if j == 14 else []):
                summary.setdefault(band, Counter()).update(metrics)
    assert not exact and not stream
    assert counts == dict(primary=64, extra=8, paired=32, components=1800, references=208)
    print('104 panels, 1800 strict component checks, 208 archived top-16 lists')
    print('1560 calls, both priority paths, both self-checks and all ten stream routes')
    for band in ['first', 'all']:
        print(band, 'self-check via 48L, observed outsider, other',
              *(shortcuts[band, z] for z in ('floor', 'observed', 'bracket')))
    print('cohort', *metrics)
    for band in ['primary', 'extra', 'paired', 'first', 'mean', 'all']:
        print(band, *(round(float(v), 3) if isinstance(v, Fraction) else v
                       for v in summary[band].values()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    controls()
    run()
