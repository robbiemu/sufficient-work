"""Classify the seven-row results emitted by triples 8191 seven."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations
from operator import and_
import sys
from rigidity import check
from six import Q, SQUARES, normalize

pairs = list(combinations(range(7), 2))
mates = defaultdict(set)


def collect(x, y):
    images = [normalize(x, i, j) for i, j in pairs]
    first = min(tuple(sorted(u)) for u in images)
    for (i, j), u in zip(pairs, images):
        if tuple(sorted(u)) == first:
            v = normalize(y, i, j)
            mates[first].add(tuple(b for a, b in sorted(zip(u, v))))


def counts(x):
    rows = [sum(1 << ((r+s) % Q) for s in SQUARES) for r in x]
    return [[reduce(and_, t).bit_count() for t in combinations(rows, k)]
            for k in (3, 4, 5, 6, 7)]

total = 0
for line in sys.stdin:
    if line.startswith("seven "):
        labels = list(map(int, line.split()[1:]))
        x, y = labels[::2], labels[1::2]
        check(len(labels) == 14 and all(0 <= r < Q for r in labels), "labels")
        check(len(set(x)) == len(set(y)) == 7, "distinct rows")
        check(x[:2] == [0, 1] and sorted(y[:2]) == [0, 1] and x[:3] != y[:3], "start")
        check(counts(x)[0] == counts(y)[0], "raw triples")
        collect(x, y)
        collect(y, x)
        total += 1
check(total == 66 and len(mates) == 42, "seven-row census")

stats = Counter()
cycle = {frozenset((i+j) % 7 for j in range(5)) for i in range(7)}
groups = [c for k in range(4, 8) for c in combinations(range(7), k)]
hard = set()
for x, options in mates.items():
    y, = options
    t, f, g, r, s = counts(x)
    u, h, j, v6, v7 = counts(y)
    check(t == u and g != j, "triple and five-way counts")
    diff = [c for c, a, b in zip(groups, f+g+r+s, h+j+v6+v7) if a != b]
    for perm in permutations(range(7)):
        case = frozenset(frozenset(perm[i] for i in c) for c in diff)
        check(cycle & case, "fixed counts")
        if r == v6 and s == v7:
            hard.add(case)
    swaps = set()
    for i, k in pairs:
        v = normalize(y, i, k)
        if sorted(v) == list(x):
            p = dict(zip(x, v))
            check(all(p[p[a]] == a for a in x), "involution")
            swaps.add(sum(a < p[a] for a in x))
    images = {tuple(sorted(normalize(x, i, k))) for i, k in pairs}
    stats[tuple(sorted(swaps)), f == h, len(images)] += 1
print(stats)


def cover(cases, k):
    if not cases:
        return True
    return k > 0 and any(cover([c for c in cases if q not in c], k-1)
                         for q in cases[0])

print(len(hard))
check(len(hard) == 1078 and not cover(sorted(hard, key=len), 6), "lower bound")
check(stats == {((1,), False, 21): 34, ((3,), False, 21): 4,
                ((3,), True, 7): 2, ((), False, 21): 2}, "classes")

a = (1, 90, 8100)
b = (5977, 4890, 5515)
x, y = (0, *a, *b), (0, *b, *a)
t, f, g, r, s = counts(x)
u, h, j, v6, v7 = counts(y)
pos = list(combinations(range(7), 5)).index((1, 2, 3, 4, 5))
check(t == u and f == h and (g[pos], j[pos]) == (262, 260), "cycle exchange")

# Three witnesses suffice for the graph proof of the lower bound.
def omissions(x, y):
    different = set()
    for k, (u, v) in enumerate(zip(counts(x), counts(y)), 3):
        for c, a, b in zip(combinations(range(7), k), u, v):
            if a != b:
                different.add(frozenset(range(7)).difference(c))
    return different


left = (0, 3, 163, 270, 1549, 6479, 7918)
right = (0, 163, 3, 1549, 270, 7918, 6479)
check(omissions(left, right) == {frozenset((0, j)) for j in range(1, 7)}, "star")
for tail, u, v in [((3398, 4056, 4199, 5353, 7674), 3, (2, 5)),
                   ((1933, 5797, 5926, 6951, 8098), 5, (3, 5))]:
    expected = {frozenset((i, *rest)) for i in (0, 1) for size in (1, 2)
                for rest in combinations(range(2, 7), size) if rest not in ((u,), v)}
    check(omissions((0, 1, *tail), (1, 0, *tail)) == expected, "exceptional omissions")
