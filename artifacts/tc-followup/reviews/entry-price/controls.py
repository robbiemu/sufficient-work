"""Boundary regressions and small exhaustive comparisons with depth credits."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path
import sys
from traceback import extract_tb

X = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(X/'entry-direction'), str(X/'entry-lower')]
from replay import aggregates, decision
from bounds import check, price
from conflict import Pair, branch
from rank import Fourth


def boundaries():
    old = run_path(str(X/'entry-lower-first'/'bounds.py'))['check']
    for energies, function, expected in [([1, 2], 'entry_break', 17),
                                          ([4, 4, 5], 'check', 32)]:
        # Signed unit heads, zero candidate tails, two coordinates per block.
        head = [1]*17+[-1]*47+[len(energies)-1]
        g = [[a*b for b in head] for a in head]
        parts = [g]*(len(energies)-1)+[[row[:] for row in g]]
        parts[-1][-1][-1] += 1
        data = (parts, (64,), 0, energies, aggregates(parts), expected, 64*(len(parts)-1))
        try:
            old(*data)
        except AssertionError as exc:
            top = extract_tb(exc.__traceback__)[-1]
            assert top.name == function and top.filename.endswith('entry-lower-first/bounds.py')
        else:
            raise RuntimeError('old guard unexpectedly accepted the boundary')
        for add in (None, Pair(), Fourth()):
            assert check(*data, add=add)[:3] == (expected, expected, 1)
        print('energy', *energies, 'old assertion in', function, 'corrected price', expected)


def two_challengers():
    # The hidden block has two coordinates. Units are 1/6900 per candidate.
    k = 6900
    rows = [(138, 69, 0)]*14+[(k, 0, 0)]*4+[(-474, 0, 0)]*46
    query = (2, 1, 0)
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y, strict=True))
    data = rows+[query]
    g = [[[dot(u[:n], w[:n]) for u in data] for w in data] for n in (1, 3)]
    moments = aggregates(g)
    args = (g, (64,), 0, (4, 5), moments, 16, 17)
    assert check(*args)[1] == 16
    for method in (Pair(), Fourth()):
        assert check(*args, add=method)[1] == 17 and method.constraints == 1
    out = decision(0, (4, 5), lambda i, h: (g[h][i][64], g[h][i][i]),
                   lambda i, j, h: g[h][i][j], moments)
    assert out['cost'] == 17 and out['cases'] == 2
    assert out['depths'] == '1'*17+'0'*47

    changed = rows[:]
    changed[16:19] = [(k, k, 0), (k, k, 0), (-474, 121*k//50, 0)]
    def shift(team):
        return tuple(sum((3 if i in team else -1)*x for i, x in enumerate(coord))
                     for coord in zip(*changed))
    def key(i):
        v = changed[i]
        d = dot(v, query)
        return Fraction(d*abs(d), dot(v, v))
    winners = sorted(range(64), key=key, reverse=True)[:16]
    assert winners == list(range(14))+[16, 17]
    x, y = shift(range(16)), shift(winners)
    assert x == (8*k, -4*k, 0) and y == (8*k, 4*k, 0)
    assert 5*dot(x, y) == 3*dot(x, x) == 3*dot(y, y)
    print('two challengers single 16 paired 17 fourth 17 paid 17 sets 2 adverse cosine 3/5')


def small():
    rng = Random(48175)
    pool = set(range(7))
    comparisons = refunds = 0
    for case in range(120):
        r = rng.randint(1, 3)
        end = r + rng.randint(1, 2)
        common = set(rng.sample(sorted(pool), rng.randint(4, 7)))
        active = set(range(7, rng.randint(19, 24))) | {i for i in pool if rng.randrange(2)}
        base = [rng.randint(0, r) for _ in pool]+[end]*57
        start = [rng.choice((r, r, r, r+1, end)) for _ in pool]+[end]*57
        if case >= 60:
            designated = set(rng.sample(sorted(common), 4))
            for i in designated:
                start[i] = r
            active.update(range(7, 22))
            active.update(pool-designated)
        free = [i for i in pool if start[i] < end]
        edges = []
        for _ in range(9 if len(free) > 1 else 0):
            i, j = rng.sample(free, 2)
            if case >= 60 and i in designated and j in designated:
                continue
            edges.append((i, rng.randint(start[i]+1, end), j, rng.randint(start[j]+1, end)))
        cost = {k: 64*end for k in product((False, True), (2, 3), (False, True))}
        credited = 64*end
        for sample in product(*(range(x, end+1) for x in start[:7])):
            p = list(sample)+[end]*57
            if sum(p[i] == end for i in active) < 16:
                continue
            n = sum(p[i] == r for i in common)
            ok = all(p[i] >= a or p[j] >= b for i, a, j, b in edges)
            for cap in (2, 3):
                for use in range(1+ok):
                    k = (n <= cap, cap, bool(use))
                    cost[k] = min(cost[k], sum(p))
            if ok and n >= 4:
                # Undo possible forced lifts. Try every choice of three
                # shallow common rows and return every other allowed credit.
                outsiders = [i for i in common if p[i] == r]
                for choice in combinations(outsiders, 3):
                    v = sum(base[i] if p[i] == r and (i in choice or i not in common)
                            else p[i] for i in range(64))
                    credited = min(credited, v)
        for (few, cap, use), target in cost.items():
            def charge(d):
                return price(d, common, active, r, end, few, cap)
            test = edges if use else []
            assert branch(start, test, charge, 64*end)[0] == target
            for limit in (0, 2):
                assert branch(start, test, charge, 64*end, limit)[0] <= target
            comparisons += 1
        def charge(d):
            return Fourth().qualifying(d, common, active, r, end, base)
        for limit in (0, 2, 500):
            assert branch(start, edges, charge, 64*end, limit)[0] <= credited
        refunds += credited < 64*end
    print('seven-row minima', comparisons, 'fourth-depth cases', 120, 'feasible', refunds)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    boundaries()
    two_challengers()
    small()
