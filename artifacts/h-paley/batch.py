"""Compare many candidate panels with one dephased observation, using CRT."""
from collections import Counter
from itertools import combinations
from math import prod
from random import Random

from decode import TripleIndex
from rigidity import check


def candidates(index, masks):
    """Enumerate all normalized explanations of the triple counts."""
    target = {(i, j, z): (masks[i] & masks[j] & masks[z]).bit_count()
              for i, j, z in combinations(range(len(masks)), 3)}
    for u in (1, index.q-1):
        lists = [index.labels[u, target[0, 1, k]] for k in range(2, len(masks))]
        for a in lists[0]:
            live = [(0, u, a)]
            for k, choices in enumerate(lists[1:], 3):
                small = [z for z in choices if z != a
                         and index.count(0, a, z) == target[0, 2, k]
                         and index.count(u, a, z) == target[1, 2, k]]
                live = [p+(z,) for p in live for z in small if z not in p
                        and all(index.count(p[i], p[j], z) == target[i, j, k]
                                for j in range(3, k) for i in range(j))]
                if not live:
                    break
            yield from live


def moduli(n, bound):
    """Small fixtures use trial division. No modular inverse is needed."""
    found = []
    p = 1
    while len(found) < n:
        p += 1
        if all(p % d for d in found):
            found.append(p)
            m = p
            while m < bound:
                m *= m
            yield m


def bits(masks, j):
    return sum(((row >> j) & 1) << r for r, row in enumerate(masks))


def compare(index, masks, panels):
    """Direct sparse sums replace circuit calls. Python % replaces the remainder tree."""
    q, k = index.q, len(masks)
    base = q+1
    observed = sum(base**bits(masks, j) for j in range(q))
    mods = list(moduli(len(panels), base**(1 << k)))
    total = prod(mods)
    cofactor = [total//m for m in mods]
    scale = sum(cofactor)
    packed = [1]*q
    for r in range(k):
        # One sparse vector in place of the input to the transpose.
        inputs = Counter()
        for b, panel in zip(cofactor, panels):
            inputs[panel[r]] += b
        power = base**(1 << r)
        for j in range(q):
            u = sum(v for x, v in inputs.items() if (j-x) % q in index.squares)
            packed[j] *= scale+(power-1)*u
    diff = sum(packed) - observed * scale**k
    return [diff % m == 0 for m in mods]


def replay(q, labels, seed):
    index = TripleIndex(q)
    columns = list(range(q))
    Random(seed).shuffle(columns)

    def panel(rows, order):
        return [sum(1 << j for j, col in enumerate(order)
                    if (col-r) % q in index.squares) for r in rows]

    def histogram(masks):
        return Counter(bits(masks, j) for j in range(q))

    observed = panel(labels, columns)
    options = list(candidates(index, observed))
    check(len(options) == len(set(options)) == 2, "fixture width")
    passes = compare(index, observed, options)
    actual = histogram(observed)
    check(passes == [histogram(panel(p, range(q))) == actual for p in options], "CRT decision")
    check(labels in options and passes[options.index(labels)], "lost correct labels")
    print("core", q, "rows", len(labels), "by triples", len(options), "by patterns", sum(passes))
    return len(options), sum(passes)


if __name__ == "__main__":
    check(replay(127, (0, 1, 2, 47, 77, 108, 119), 11) == (2, 1), "false triple match")
    check(replay(127, (0, 1, 8, 19, 107, 25, 94), 17) == (2, 2), "reflection")
    check(replay(8191, (0, 1, 355, 1761, 4007, 4772), 23) == (2, 2), "transposition")
    check(replay(8191, (0, 1, 144, 3381, 6565, 7145, 7961), 29) == (2, 1), "seven")
