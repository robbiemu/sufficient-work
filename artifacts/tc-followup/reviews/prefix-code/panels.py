"""Recover the required dyadic entries from the raw triangular Grams."""
from collections import Counter
from itertools import combinations
import gzip
import json

from check import X, field, menu


def source(p):
    name = p['task']
    if p['group'] == 'primary':
        return X/'selection/grams'/(name+'.json.gz')
    if name[-1].isdigit():
        return X/'selection/transfer'/(name+'.json.gz')
    return X/'selection/fresh'/(name+'-reference-reference.json.gz')


def stages(raw, layers):
    assert raw['ids'] == list(range(68))
    assert raw['groups'] == ['head', 'embedding', 'final'] + [
        name+str(j) for j in range(layers) for name in ('attn', 'mlp')]
    assert len(raw['grams']) == len(raw['groups'])

    def value(arr, i, j):
        i, j = min(i, j), max(i, j)
        num, den = arr[68*i-i*(i-1)//2+j-i].as_integer_ratio()
        assert (1 << 192) % den == 0
        return num*((1 << 192)//den)

    ids = range(64, 68)
    subsets = [s for n in range(1, 5) for s in combinations(ids, n)]
    groups = {}
    for name, a in zip(raw['groups'], raw['grams']):
        assert len(a) == 68*69//2
        diagonal = [value(a, i, i) for i in range(64)]
        first = [value(a, i, 64) for i in range(64)]
        gram = {(i, j): value(a, i, j) for i in ids for j in ids}
        powers = [sum(gram[i, j] for i in s for j in s) for s in subsets]
        groups[name] = diagonal + first + powers
    current = groups.pop('head')
    yield current
    for layer in reversed(range(layers)):
        names = ['attn'+str(layer), 'mlp'+str(layer)]
        if layer == layers-1:
            names.append('final')
        if layer == 0:
            names.append('embedding')
        for name in names:
            current = list(map(sum, zip(current, groups.pop(name))))
        yield current
    assert not groups


def verify(p):
    layers = p['layers']
    raw = json.loads(gzip.decompress(source(p).read_bytes()))
    if p['group'] == 'primary':
        assert raw['key']+'-'+raw['loss'] == p['task']
    else:
        assert raw['model']+'-'+raw['key'] == p['task']
    *parts, full = stages(raw, layers)
    assert len(p['batch']) == 15
    requests = [next(d for d, a in enumerate(parts) if 10*a[t] >= 9*full[t])
                for t in range(128, 143)]
    assert requests == [b['d90'] for b in p['batch']]

    q = full[128]
    masks = [0]*layers
    for i in range(64):
        ds = [a[i] for a in parts]
        expected = tuple(field(d, full[i]) for d in ds)
        label = menu.encode(ds, full[i])
        got = tuple(menu.decode(layers, ds, label))
        assert got == expected
        for j in requests:
            assert got[j] == expected[j]
        for j, a in enumerate(parts):
            if 16*(max(0, a[i+64])**2 + (q-a[128])*a[i]) > q*a[i]:
                masks[j] |= 1 << i
    assert masks == p['batch'][0]['plain'][0]
    size = 64*layers
    costs = [64*j + layers*m.bit_count() for j, m in enumerate(masks)] + [size]
    winners = [j for j, cost in enumerate(costs) if cost == min(costs)]
    depth = winners[0]
    assert depth < layers
    n = masks[depth].bit_count()
    if len(winners) > 1:
        assert winners == [0, layers] and n == 64
    return Counter(panels=1, candidates=64, fields=size, lookups=64*len(requests),
                   prefix_steps=64*sum(j+1 for j in requests), improved=min(costs) < size,
                   full=n, resume=depth*(64-n)+layers*n, restart=costs[depth], checks=64,
                   tied=len(winners)>1, direct_first_checks=64*(layers not in winners))


def main():
    saved = (X/'progressive/paths.json.gz').read_bytes()
    assert saved == (X/'progressive-first/paths.json.gz').read_bytes()
    paths = json.loads(gzip.decompress(saved))
    assert len(set(map(source, paths))) == len(paths) == 104
    assert Counter(p['layers'] for p in paths) == {6:84, 12:20}
    totals = sum((verify(p) for p in paths), Counter())
    assert totals == Counter(panels=104, candidates=6656, fields=47616, lookups=99840,
                             prefix_steps=393984, improved=94, full=1731, resume=30409,
                             restart=33320, checks=6656, tied=10, direct_first_checks=6016)
    print('archived panels and first-query hindsight', dict(totals))


if __name__ == '__main__':
    assert __debug__
    main()
