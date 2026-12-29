"""Check the one-ratio test on actual Paley columns and on a synthetic set."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import sys

from five import require
from levels import Field

FIELDS = (31, 127, 191, 1031, 4091, 8191, 131071, 524287)


def pair(f, x, y):
    p = f.q
    if f.T(x, y) < 0:
        x, y = y, x
    l = y*pow(x, -1, p) % p
    m = (y-1)*pow(x-1, -1, p) % p
    return l, m, m*pow(l, -1, p) % p


def physical(p):
    f = Field(p)
    groups = defaultdict(list)
    g = {x: x*pow(x-1, -1, p) % p for x in range(2, p)
         if f.T(0, x) == f.T(1, x) == 1}
    for x in g:
        groups[f.W((p, 0, 1, x))].append(x)
    if p == 4091:
        powers = [pow(3, i, p) for i in range((p-1)//2)]
        require(len(set(powers)) == (p-1)//2 and f.T(0, 3) == 1, "generator")
        w = set(powers[:491])
        labels = [x for x in w if x-1 in w]
        require(len(labels) == 64 and set(labels) <= set(g), "positive labels")
        edges = [pair(f, x, y) for x, y in combinations(labels, 2)]
        require(len(edges) == 2016 and [len(set(s)) for s in zip(*edges)] == [426, 441, 584],
                "supports")
        ts = Counter(f.W((p, 0, 1, x)) for x in labels)
        require(len(ts) > 1, "synthetic list is an actual level")
        print("synthetic", len(ts), "levels, largest part", max(ts.values()))

    data = []
    for t, labels in sorted(groups.items()):
        require({g[x] for x in labels} == set(groups[-t]), (p, t))
        degrees = Counter(y*pow(x, -1, p) % p for x, y in permutations(labels, 2))
        for x, y in combinations(labels, 2):
            require(pair(f, g[x], g[y]) == pair(f, x, y)[::-1], (x, y))
        data.append((p, t, len(labels), len(degrees), max(degrees.values(), default=0),
                     *(sum(d**j for d in degrees.values()) for j in range(1, 5))))
    return data


if __name__ == "__main__":
    test = []
    for p in FIELDS[:-2]:
        test.extend(physical(p))
    if len(sys.argv) == 2:
        entries = [tuple(map(int, l.split())) for l in Path(sys.argv[1]).read_text().splitlines()]
        require(entries[:len(test)] == test, "physical counts")
        require(len(entries) == 653 and {e[0] for e in entries} == set(FIELDS), "field rows")
        test = entries
    for p in sorted({e[0] for e in test}):
        group = [e for e in test if e[0] == p]
        best = [max(group, key=lambda x: x[h]) for h in (7, 8)]
        print(p, [(v[1], v[h]) for h, v in enumerate(best, 7)])
