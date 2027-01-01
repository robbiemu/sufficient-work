"""Check every three-face survivor by restoring physical Paley rows."""
from collections import Counter, defaultdict
from functools import cache, reduce
from itertools import combinations, permutations
from math import isqrt
from operator import xor
import sys

from certificate import HERE, require


def physical(p, tuples):
    squares = {x*x % p for x in range(1, (p+1)//2)}
    raw = bytearray((p+7)//8)
    for x in range(p):
        if x not in squares:
            raw[x//8] |= 1 << (x % 8)
    base = int.from_bytes(raw, "little")

    @cache
    def row(x):
        return ((base << x) | (base >> (p-x))) & ((1 << p)-1)

    def moment(*points):
        return p+1-2*reduce(xor, map(row, points)).bit_count()

    def div(x, y):
        return x*pow(y, -1, p) % p

    def det(x, y):
        return 1 if x is None else -1 if y is None else x-y

    def cross(i, j, k, x):
        return div(det(x, j)*det(k, i), det(x, i)*det(k, j))

    def canon(triple):
        return min((cross(i, j, k, x), cross(i, j, k, y))
                   for i, j, k, x, y in permutations((None, 0, *triple)))

    for a, b, c, t, h in tuples:
        pts = (1, a, b, c)
        require(all(x in squares for x in pts), pts)
        require(all((y-x) % p in squares and moment(0, x, y) == t
                    for x, y in combinations(pts, 2)), (p, pts))
        checks = [(moment(*v), moment(0, *v)) for v in combinations(pts, 3)]
        require(checks[:3] == [(h, -h)]*3, (p, pts))
        if checks[-1] != (h, -h):
            if p == 1471:
                require(checks[-1] == (32, 0), checks)
            yield "rejected"
            continue
        ratios = {div(x, y) for x, y in permutations(pts, 2)}
        orbits = {canon(v) for v in combinations(pts, 3)}
        lists = {(0, 1, div(j, i), div(k, i), div(l, i)) for i, j, k, l in permutations(pts)}
        lists |= {(0, 1, div(1, x), div(1, y), div(1, z)) for _, _, x, y, z in lists}
        edges = {(x, y) for _, _, x, y, z in lists}
        for x, y in edges:
            require((moment(0, 1, x, y), moment(1, x, y), moment(0, x, y),
                     moment(0, 1, y), moment(0, 1, x)) == (-h, h, t, t, t), (p, x, y))
        all5 = {tuple(moment(*s) for r in (3, 4, 5) for s in combinations(v, r)) for v in lists}
        require(len(all5) == 1, (p, pts))
        if t or h:
            require(c == a*b % p and len(orbits) == 2 and len(lists) == 24, (p, pts))
            expect = (6, 18) if b == a*a % p else (8, 24)
            require((len(ratios), len(edges)) == expect, (p, pts))
            yield expect
        elif len(ratios) == 12:
            require(len(edges) == 48 and len(orbits) in (2, 3), (p, pts))
            yield "balanced distinct"
        else:
            yield "balanced"


def main():
    table = defaultdict(set)
    for line in (HERE / "faces.txt").read_text().splitlines():
        p, *rest = map(int, line.split())
        table[p].add(tuple(rest))
    results = {}
    for p, rows in table.items():
        results[p] = Counter(physical(p, rows))
    total = sum(results.values(), Counter())
    require(total == {"balanced": 61, "balanced distinct": 10, "rejected": 3,
                      (6, 18): 11, (8, 24): 10}, total)
    require([p for p, v in results.items() if v["rejected"]] == [1471, 9791, 23039], total)
    if "--survey" in sys.argv:
        expect = [p for p in range(7, 200000, 4)
                  if all(p % i for i in range(3, isqrt(p)+1, 2))]
        records = [line.split() for line in sys.stdin]
        require([int(s[1]) for s in records if s[0] == "faces"] == expect, "sweep coverage")
        numbers = [list(map(int, s[2:])) for s in records]
        require([sum(c) for c in zip(*numbers, strict=True)] ==
                [23952385765, 206943126, 2390872, 2127, 95, 92, 21, 0], "sweep totals")
        for p, counts in zip(expect, numbers, strict=True):
            v = results.get(p, Counter())
            require(counts[4:] == [sum(v.values()), sum(v.values())-v["rejected"],
                                   v[6, 18]+v[8, 24], 0], (p, counts))
    print(total)


if __name__ == "__main__":
    main()
