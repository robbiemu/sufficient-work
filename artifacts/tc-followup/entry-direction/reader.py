"""Prospective approval from paid prefixes only. Fixed 16 of 64."""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
import sys

from ellipsoid import difference
X = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(X/'exact-set'), str(X/'ordered-direction')]
from scan import high, exact
from extremes import certificate

IDS = range(64)
K = 16


def menu(f, unseen, keys):
    """List possible substitutions at a positive cut, up to 256 sets."""
    out = []
    count = 1
    for m in range(1, min(K, len(unseen))+1):
        threshold = keys[f[-m]]
        options = tuple(i for i in unseen if keys[i] > threshold)
        if len(options) < m:
            break
        count += comb(len(options), m)
        if count > 256:
            return None
        out.append((m, threshold[0], options))
    return count, out


def decision(start, energy, observe, gram, moments, breadth=False, wait=False):
    l = len(energy)-1
    assert l >= 1 and 0 <= start <= l and energy[start] > 0
    assert all(0 <= a <= b for a, b in zip(energy, energy[1:]))
    assert energy[-2] < energy[-1]
    depths = [-1]*64
    keys = [None]*64
    nums = [[] for _ in IDS]
    full, unseen = set(), set(IDS)
    tests = lists = excess = alternatives = 0
    largest = released = 0

    def advance(i, h):
        if depths[i] < 0:
            assert h == start
            first = start
        else:
            first = depths[i]+1
        assert first <= h <= l
        for b in range(first, h+1):
            a, d = observe(i, b)
            nums[i].append(a)
            assert a*a <= d*energy[b] and d > 0
        old = keys[i]
        if h == l:
            full.add(i)
            unseen.remove(i)
            keys[i] = exact(a, d, i, 1)
        else:
            keys[i] = high(a, d, energy[-1]-energy[h], i, 1)
        assert old is None or keys[i] <= old
        depths[i] = h

    def dot(i, h):
        assert start <= h <= depths[i]
        return nums[i][h-start]

    for i in IDS:
        advance(i, start)
    s = tuple(sorted(sorted(IDS, key=lambda i: exact(dot(i, start), gram(i, i, start), i, 1),
                            reverse=True)[:K]))
    if start < l:
        for i in s:
            advance(i, l)

    @lru_cache(maxsize=256)
    def test_known(h, winning):
        nonlocal tests
        tests += 1
        assert h == min(depths) and all(depths[i] == l for i in winning)
        a, b, c = moments(s, winning, h)
        if min(a, b) <= 0:
            return False
        return certificate(a, b, c, difference(s, winning, h, depths, gram,
                                               dot, energy, None), True)

    def all_good(f, h, proposals):
        nonlocal tests, lists, largest, alternatives
        size, options = proposals
        lists += 1
        largest = max(largest, size)
        for m, t, pool in options:
            for sel in combinations(pool, m):
                winning = tuple(sorted(f[:-m]+sel))
                a, b, c = moments(s, winning, h)
                alternatives += 1
                tests += 1
                if min(a, b) <= 0:
                    return False
                d = difference(s, winning, h, depths, gram, dot, energy, t)
                if not certificate(a, b, c, d, True):
                    return False
        return True

    while unseen:
        f = tuple(sorted(full, key=keys.__getitem__, reverse=True)[:K])
        assert len(f) == K
        cut = keys[f[-1]]
        h = min(depths)
        best = max(unseen, key=keys.__getitem__)
        if keys[best] < cut:
            if test_known(h, tuple(sorted(f))):
                released = 1
                break
            for i in IDS:
                if depths[i] == h:
                    advance(i, h+1)
            continue
        if cut[0] > energy[-1]-energy[h]:
            if not wait and test_known(h, tuple(sorted(f))):
                proposals = menu(f, unseen, keys)
                if proposals is None:
                    excess += 1
                elif all_good(f, h, proposals):
                    released = proposals[0]
                    break
        elif breadth:
            best = max((i for i in unseen if depths[i] == h), key=keys.__getitem__)
        advance(best, depths[best]+1)

    cost = sum(depths)
    restart = sum(start+(j*(j+1)-start*(start+1))//2 for j in depths)
    assert bool(released) == (cost < 64*l)
    return dict(cost=cost, full=len(full), restart=restart, tests=tests, menus=lists,
                too_many=excess, alternatives=alternatives, largest=largest, cases=released,
                depths=''.join(format(z, 'x') for z in depths))
