"""Test the two six-row formulas using only physical columns in prime fields."""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt
import sys

from five import require

INDICES = range(1, 7)
TRIPLES = tuple(combinations(INDICES, 3))
EXTRA = ("145", "256", "134 135 245", "245 246 356", "135 145", "246 256")


def entries(a):
    while a:
        b = a & -a
        yield b.bit_length() - 1
        a -= b


def syndrome(t):
    # Use the outer pair 16 to fix the middle contribution, then compare
    # all possible middles with the first one for each outer pair.
    return tuple(t[i, j, h] ^ t[i, i+1, h] ^ t[1, j, 6] ^ t[1, i+1, 6]
                 for i, h in combinations(INDICES, 2) for j in range(i+2, h))


def exceptions():
    lookup = defaultdict(list)
    for z, desc in enumerate(EXTRA, 1):
        t = {tr: int("".join(map(str, tr)) in desc.split()) for tr in TRIPLES}
        a = 6 if z % 2 else 1
        rest = sorted(set(INDICES)-{a, z})
        lookup[syndrome(t)].append((z, a, *rest))
    require((0,)*7 not in lookup and len(lookup) == 6, "exceptional classes")
    return lookup


def fixed(panel, z, p):
    labels = panel[1:z]+panel[z+1:]
    inv = pow(labels[1]-labels[0], -1, p)
    return tuple((x-labels[0])*inv % p for x in labels[2:]+(panel[z],))


def boundaries(lookup):
    for p, pair, expected in (
            (127, ((0, 1, 18, 50, 100, 122), (0, 1, 16, 17, 42, 104)), (1, 2)),
            (211, ((0, 1, 6, 59, 65, 84), (0, 1, 6, 59, 65, 179)), (5, 4)),
            (227, ((0, 1, 90, 76, 160, 10), (0, 1, 90, 76, 160, 77)), (4, 5))):
        squares = {x*x % p for x in range(1, p)}
        parity = []
        for side, panel in enumerate(pair):
            require(all((b-a) % p in squares for a, b in combinations(panel, 2)), panel)
            rows = [{p} | {(x+a) % p for x in squares} for a in panel]

            def count(t):
                return len(set.intersection(*(rows[i-1] for i in t)))

            require(count(INDICES) == expected[side], panel)
            parity.append(["".join(str(count(t) % 2) for t in combinations(INDICES, i))
                           for i in (3, 4, 5)])
            if p == 127:
                require(parity[-1] == ["11101000011010010001", "011101000101111", "110111"],
                        panel)
                continue
            sig = syndrome({t: count(t) % 2 for t in TRIPLES})
            z, a, i, j, k, l = lookup[sig][0]
            require(z == (6 if p == 211 else 4), panel)
            triples = [(z, u, v) for u in (i, j) for v in (k, l)]
            qt = [count((a,)+t) for t in triples], [count(t) for t in triples]
            if p == 211:
                require(qt == (([13, 13, 13, 15], [26, 24, 26, 28]),
                               ([13, 13, 15, 11], [26, 28, 26, 24]))[side], qt)
            else:
                require(qt == ([16, 15, 13, 13], [32, 31-4*side, 27, 27]), qt)
        require(parity[0] == parity[1], pair)


def census(p, lookup, witness):
    squares = {x*x % p for x in range(1, p)}
    row = [(1 << p) + sum(1 << ((x+b) % p) for x in squares) for b in range(p)]
    a, b = row[:2]
    stats = Counter()
    old = {}
    choices = (a & b) ^ (1 << p)
    for c in entries(choices):
        rem = choices & row[c]
        for d in entries(rem):
            left = rem & row[d]
            for e in entries(left):
                for f in entries(left & row[e]):
                    panel = (None, 0, 1, c, d, e, f)
                    r = (None, a, b, row[c], row[d], row[e], row[f])
                    n = (a & b & r[3] & r[4] & r[5] & r[6]).bit_count()
                    t = {(i, j, h): (r[i] & r[j] & r[h]).bit_count() % 2
                         for i, j, h in TRIPLES}
                    sig = syndrome(t)
                    stats["panels"] += 1
                    if not any(sig):
                        value = (p+1)//4 + sum(t[i, i+1, 6] for i in range(1, 5))
                        require((value-n) % 2 == 0, (p, panel))
                        stats["global"] += 1
                    for z, x, i, j, k, l in lookup.get(sig, ()):
                        stats["local"] += 1
                        term = n
                        for u in (i, j):
                            for v in (k, l):
                                three = r[u] & r[v] & r[z]
                                term += (three & r[x]).bit_count()//2
                                if z % 2 == 0:
                                    term += three.bit_count()//2
                        h = fixed(panel, z, p)
                        key = z, h[:3], tuple(t.values())
                        bit, prev, count = old.setdefault(key, (term % 2, h[3], n))
                        require(bit == term % 2, (p, panel, z, prev))
                        if prev != h[3]:
                            stats["comparisons"] += 1
                            if (count-n) % 2:
                                stats["flips"] += 1
                                witness.setdefault(z, (p, h[:3], prev, h[3], count, n))
    return stats


if __name__ == "__main__":
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 211
    lookup = exceptions()
    boundaries(lookup)
    total = Counter()
    examples = {}
    for prime in range(7, limit + 1, 4):
        if all(prime % d for d in range(2, isqrt(prime)+1)):
            total.update(census(prime, lookup, examples))
    if limit >= 211:
        require(sorted(examples) == list(INDICES), examples)
        require(examples[6] == (211, (6, 59, 65), 84, 179, 5, 4), examples[6])
    if limit in (211, 307):
        expected = (418767, 1546, 14700, 24, 12) if limit == 211 else (
                    2328782, 10669, 87276, 264, 72)
        require(tuple(total[s] for s in ("panels", "global", "local", "comparisons", "flips"))
                == expected, total)
    print("prime fields through", limit, sorted(total.items()))
    for position, data in sorted(examples.items()):
        print("moving", position, data)
