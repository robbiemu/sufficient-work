"""Classify the six-row failures emitted by joint 8191 six."""
from collections import Counter
from itertools import permutations
import sys

from rigidity import check

Q = 8191
SQUARES = {i*i % Q for i in range(1, Q)}


def normalize(rows, i, j):
    """Send the indicated unordered pair to {0,1} by the unique allowed map."""
    x, y = rows[i], rows[j]
    a = pow(y-x, -1, Q)
    if a not in SQUARES:
        a, x = -a, y
    return tuple(a*(v-x) % Q for v in rows)


def forms(pairs):
    """All representations in the join, and normalized same-set matchings."""
    joint, same = set(), set()
    for side in (pairs, tuple((y, x) for x, y in pairs)):
        p, r = zip(*side)
        for i, j in permutations(range(6), 2):
            a, b = normalize(p, i, j), normalize(r, i, j)
            if a[i] != 0:
                continue
            if set(a) == set(b):
                same.add(tuple(sorted(zip(a, b))))
            for k in range(6):
                if k in (i, j) or a[k] > b[k] or (a[k] == b[k] and not b[i]):
                    continue
                rest = sorted((a[t], b[t]) for t in range(6) if t not in (i, j, k))
                joint.add(((0, b[i]), (1, b[j]), (a[k], b[k]), *rest))
    return joint, same


def histogram(rows):
    return Counter(tuple((j-r) % Q in SQUARES for r in rows) for j in range(Q))


def classify(lines):
    raw = []
    for line in lines:
        if line.startswith("six "):
            labels = list(map(int, line.split()[1:]))
            check(len(labels) == 12 and all(0 <= x < Q for x in labels), "labels")
            x, y = labels[::2], labels[1::2]
            check(len(set(x)) == len(set(y)) == 6, "distinct rows")
            raw.append(tuple(zip(x[:3], y[:3])) + tuple(sorted(zip(x[3:], y[3:]))))
    pending = set(raw)
    check(len(pending) == len(raw) == 694, "raw census")
    check(sum(1+(p[2][0] != p[2][1]) for p in raw) == 1152, "weighted census")

    types, seen = Counter(), set()
    while pending:
        orbit, same = forms(min(pending))
        check(orbit and orbit <= pending and same, "matching orbit")
        pending -= orbit
        tau = dict(min(same))
        a, b = zip(*tau.items())
        check(histogram(a) == histogram(b), "full six-row histogram")
        check(all(tau[y] == x for x, y in tau.items()), "involution")
        swaps = sum(x < y for x, y in tau.items())

        # Each normalized image of this set has multiplicity equal to its
        # number of square-affine symmetries.
        images = Counter(tuple(sorted(normalize(a, i, j)))
                         for i in range(6) for j in range(i+1, 6))
        check(len(set(images.values())) == 1, "stabilizer")
        h = images[min(images)]
        check(min(images) not in seen, "two classes on the same row set")
        seen.add(min(images))
        weight = sum(1+(p[2][0] != p[2][1]) for p in orbit)
        if h == 5:
            center = sum(a)*pow(6, -1, Q) % Q
            subgroup = {v for v in range(1, Q) if pow(v, 5, Q) == 1}
            s = next(x-center for x in a if x != center)
            check(tau.get(center) == center and
                  {(center+s*t) % Q for t in subgroup} == set(a)-{center}, "pentagon")
            check(len({(x-center)*(tau[x]-center) % Q for x in a if x != center}) == 1,
                  "reflection")
        types[swaps, h, weight] += 1
        print("swaps", swaps, "stabilizer", h, "weight", weight, tuple(tau.items()))
    check(types == {(1, 1, 48): 6, (2, 1, 60): 14, (2, 5, 12): 2}, "classification")
    print("six-row classes", sum(types.values()), sorted(types.items()))


if __name__ == "__main__":
    classify(sys.stdin)
