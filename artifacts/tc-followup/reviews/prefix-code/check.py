"""Audit table coverage, strict endpoints, and the integer separating families."""
from bisect import bisect_left
from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from runpy import run_path
import sys

from clique import families, certify, field

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X/'angle-menu'))
import menu


# Independent basis (a + b*r + (c + d*r)*s)/h, r=sqrt(2), s=sqrt(2+r).
ONE = (1, 0, 0, 0, 1)
COS2 = [ONE, (2, 0, 1, 0, 4), (2, 1, 0, 0, 4), (2, 0, -1, 1, 4),
        (1, 0, 0, 0, 2), (2, 0, 1, -1, 4), (2, -1, 0, 0, 4), (2, 0, -1, 0, 4)]


def read(value):
    a, b, c, d = value.n
    assert value.d > 0
    return a+2*c, c, b+2*d, d, value.d


def product(x, y):
    a, b, c, d, h = x
    e, f, g, i, k = y
    u, v = c*g+2*d*i, c*i+d*g
    return (a*e+2*b*f+2*u+2*v, a*f+b*e+u+2*v,
            a*g+2*b*i+c*e+2*d*f, a*i+b*g+c*f+d*e, h*k)


def sign(x):
    return (x > 0) - (x < 0)


def quadratic(a, b):
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a-2*b*b)


def compare(x, y):
    a, b, c, d = (u*y[4]-v*x[4] for u, v in zip(x[:4], y[:4]))
    p, q = quadratic(a, b), quadratic(c, d)
    if p*q >= 0:
        return sign(p+q)
    # Opposite signs. Decide by A^2 - (2+r)B^2 in the quadratic field.
    u, v = c*c+2*d*d, 2*c*d
    return p*quadratic(a*a+2*b*b-2*u-2*v, 2*a*b-u-2*v)


def audit_tables():
    edges = list(map(read, menu.E))
    caps = [product(COS2[k], edges[k+1]) for k in range(7)]
    for k, c in enumerate(COS2):
        assert compare(read(menu.C[k]), c) == compare(product(c, edges[k]), ONE) == 0
        if k < 7:
            assert compare(read(menu.D[k]), caps[k]) == 0 and compare(caps[k], ONE) > 0
    assert menu.D[7] is None

    stats, unique = Counter(), set()
    for r in range(12):
        rows = [[(read(t), n) for t, n in row] for row in menu.tables(r)]
        assert len(rows) == 8
        for k, parent in enumerate(rows):
            counts = [n for _, n in parent]
            assert compare(parent[0][0], ONE) == 0 and counts[0] >= 1
            assert all(compare(x, y) < 0 and i < j
                       for (x, i), (y, j) in zip(parent, parent[1:]))
            assert k == 7 or compare(parent[-1][0], caps[k]) < 0
            # Equality at a threshold must still select the preceding count.
            front = menu.tables(r)[k]
            for t, (raw, n) in enumerate(front):
                unique.add((raw.n, raw.d))
                assert n < 1 << 16
                assert menu.count(front, (1, menu.ONE), (1, raw)) == (counts[t-1] if t else 0)
                stats['thresholds'] += 1
            if r == 0:
                assert counts == [1]
                continue

            supported = set()

            def cover(threshold, n, attainable):
                if k < 7 and compare(threshold, caps[k]) >= 0:
                    stats['out of range'] += 1
                    return
                t = bisect_left(counts, n)
                assert t < len(parent) and compare(parent[t][0], threshold) <= 0
                if attainable and counts[t] == n and compare(parent[t][0], threshold) == 0:
                    supported.add(t)

            # Each lower or equal child could be a singleton. To prove a
            # matching witness, only use literal repetitions or true splits.
            for j in range(k+1):
                for y, n in prev[j]:
                    stats['singletons'] += 1
                    cover(y, n, j == k)
                for i in range(j):
                    gap = product(COS2[i+1], edges[j])
                    mid = sum(prev[h][-1][1] for h in range(i+1, j))
                    for x, m in prev[i]:
                        for y, n in prev[j]:
                            stats['splits'] += 1
                            cover(product(product(x, y), gap), m+mid+n, True)
            assert len(supported) == len(parent)
        prev = rows
    magnitude = max(abs(v).bit_length() for nums, den in unique for v in (*nums, den))
    packed = 5*8*len(unique) + 2*2*stats['thresholds']
    assert (len(unique), magnitude, packed) == (975, 49, 48100)
    print('coverage', dict(stats), 'distinct', len(unique), 'magnitude bits', magnitude, 'bytes', packed)


def check_edges():
    # Find the two adjacent integer ratios straddling each of seven edges.
    trials = 0
    for bits in (64, 251, 601):
        total = 1 << bits
        for j in range(1, 8):
            lo, hi = 1, total
            while hi-lo > 1:
                x = (hi+lo)//2
                if field(x, total) >= j:
                    lo = x
                else:
                    hi = x
            ds = [lo-1, lo, hi, hi+1]
            expected = (j, j, j-1, j-1)
            assert tuple(field(d, total) for d in ds) == expected
            assert tuple(menu.decode(4, ds, menu.encode(ds, total))) == expected
            trials += 1
    print('strict edge probes', trials)


def regression():
    assert (X/'angle-menu-first/scale.py').read_bytes() == (X/'angle-menu/scale.py').read_bytes()
    old = run_path(str(X/'angle-menu-first/menu.py'))
    failures = 0
    for f in (.9619397662556435, .6913417161825449, .30865828381745514,
              .14644660940672624, .038060233744356624):
        a, b = f.as_integer_ratio()
        j = field(a, b)
        assert old['encode']([f], 1.0) == j+1
        assert old['encode']([a], b) == menu.encode([a], b) == j
        assert list(menu.decode(1, [a], j)) == [j]
        for call in (lambda: menu.encode([f], 1.0), lambda: menu.encode([a], float(b)),
                     lambda: list(menu.decode(1, [f], j))):
            try:
                call()
            except ValueError:
                continue
            raise AssertionError('unguarded binary64 input')
        failures += 1
    print('original float failures reproduced and guarded', failures)


def test_codes():
    from replay import rank, recover

    # Same head and number, different future symbols. Same current norm
    # and number, different earlier boundaries and current symbols.
    for a, b, u, v, label in [(([60, 60], 100), ([60, 100], 100), 3, 0, 6),
                             (([1, 2], 2), ([2, 2], 4), 0, 4, 9)]:
        assert menu.encode(*a) == menu.encode(*b) == label
        assert (field(a[0][1], a[1]), field(b[0][1], b[1])) == (u, v)

    for layers, rows in families():
        certify(layers, rows)
        labels = set()
        for ds, total in rows:
            label = menu.encode(ds, total)
            labels.add(label)
            arrived = []
            answers = menu.decode(layers, iter(arrived), label)
            for d in ds:
                arrived.append(d)
                assert next(answers) == field(d, total)
            assert next(answers, None) is None
        n, w = len(rows), comb(layers+7, 7)
        assert labels == set(range(n)) and n == menu.capacity(layers)
        percents = [100, 90, 80, 60, 40, 25, 10, 2]
        for i, word in enumerate(combinations_with_replacement(range(7, -1, -1), layers)):
            scale = 3600//percents[word[0]]
            assert scale*percents[word[0]] == 3600
            assert tuple(field(scale*percents[j], 100*scale) for j in word) == word
            assert rank(word) == w-1-i and recover(w-1-i, layers) == word
        assert i+1 == w
        bits = [(t-1).bit_length() for t in (n, n**64, w, w**64)]
        assert bits == {6:[10, 591, 11, 688], 12:[14, 870, 16, 1000]}[layers]
        print('labels all used', layers, n, 'whole words', w, 'row and joint bits', bits)


if __name__ == '__main__':
    assert __debug__
    regression()
    audit_tables()
    check_edges()
    test_codes()
