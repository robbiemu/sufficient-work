"""Physical intersections and deletion coordinates for the projective census."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import isqrt
from pathlib import Path
import subprocess
import sys

from orbits.boundary import canonical

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint-search"))
from separated import Field, check
from whole import slots


def history(field, edge):
    c, z = edge
    q = field.q
    bits = ''.join('+' if pow(i, q//2, q) == 1 else '-'
                   for i in (c, c-1, z, z-1, z-c))
    key = field.key(c, z)
    return bits, tuple(8*x+7-q for x in key[:4]) + (key[4]+1,)


def project(q, anchors, point):
    # Homogeneous determinants, with None at infinity.
    a, b, c = anchors

    def det(i, j):
        if i is None:
            return 1
        return -1 if j is None else i-j

    return det(point, b)*det(c, a)*pow(det(point, a)*det(c, b), -1, q) % q


def views(q, edge):
    marks = (None, 0, 1, *edge)
    out = []
    for i in reversed(range(5)):
        *anchors, last = marks[:i]+marks[i+1:]
        out.append((project(q, anchors, last), project(q, anchors, marks[i])))
    return out


def separated(q, a, u, v):
    return u != v and len(set(slots(q, a, (u, v)).values())) == 15


def peel(q, group, parts, minimum=2, distinct=False):
    data = {e: views(q, e) for e in group}
    live = set(group)
    while True:
        before = len(live)
        for i in reversed(range(parts)):
            star = defaultdict(dict)
            for e in live:
                a, u = data[e][i]
                star[a][e] = u
            for a, local in star.items():
                for e, u in local.items():
                    if len(local) < minimum or (distinct and
                            not any(separated(q, a, u, v) for v in local.values())):
                        live.remove(e)
        if before == len(live):
            return live


def census(q):
    field = Field(q)
    classes = defaultdict(set)
    for e in permutations(range(2, q), 2):
        classes[history(field, e)].add(e)
    ties = whole = 0
    rows = set()
    kept = [set() for _ in range(7)]
    outside = [0]*7
    for (_, moments), group in classes.items():
        by_left = defaultdict(set)
        for a, z in group:
            by_left[a].add(z)
        for a, Z in by_left.items():
            if len(Z) < 2:
                continue
            rows.update((a, z) for z in Z)
            for x, y in combinations(Z, 2):
                ties += 1
                whole += separated(q, a, x, y)
        if len(group) < 4:
            continue
        for j, parts in enumerate((2, 4, 5, 2, 4, 5, 5)):
            k = peel(q, group, parts, 3 if j == 6 else 2, 3 <= j <= 5)
            kept[j].update(k)
            if any(moments):
                outside[j] += len(k)
    return rows, kept, [(q-2)*(q-3), len(rows), ties, whole, *map(len, kept), *outside]


def compare(exe):
    primes = [q for q in range(7, 152, 4)
              if all(q % n for n in range(2, isqrt(q)+1))]
    run = subprocess.check_output([exe, "--details", *map(str, primes)], text=True)
    rows = set()
    kept = [set() for _ in range(7)]
    index = 0
    for line in run.splitlines():
        kind, *values = line.split()
        q, *args = map(int, values)
        check(q == primes[index], "prime order")
        if kind == "edge":
            check(tuple(args) not in rows, "duplicate")
            rows.add(tuple(args))
        elif kind == "kept":
            j, *e = args
            check(0 <= j < 7 and tuple(e) not in kept[j], "kept")
            kept[j].add(tuple(e))
        else:
            check(kind == "survey" and census(q) == (rows, kept, args), ("survey", q))
            rows = set()
            kept = [set() for _ in range(7)]
            index += 1
    check(index == len(primes), "incomplete")
    print("direct census", len(primes), "fields through", primes[-1])


def check_border():
    for q, first, second, expected in [
            (31, (2, 7), (20, 28), [(15, 2), (15, 19)]),
            (151, (12, 83), (89, 57), [(119, 56), (119, 140)])]:
        field = Field(q)
        key = history(field, first)
        check(key == history(field, second), "border history")
        coords = [views(q, e)[4] for e in (first, second)]
        check(coords == expected, ("old border", coords))
        print("old border", q, coords, key)


def check_boundaries():
    # Keep all five restored moments, even if the slice only tests three.
    for q, e, signs, moments, common in [
            (47, (4, 21), "+++-+", (0, 0, 0, 16, 0), 4),
            (200087, (2, 8483), "+++++", (0, 0, 0, -296, 0), 12487),
            (383, (196, 87), "+++++", (8, 8, 8, 8, 32), 28),
            (479, (70, 393), "+++++", (-24, 40, -24, -24, 0), 28),
            (31, (12, 9), "--+++", (0, -8, 8, 0, 0), 2),
            (31, (12, 20), "--+++", (0, 0, 0, 0, 0), 2),
            (11, (4, 7), "++--+", (4, 4, 4, 4, 4), 2),
            (11, (5, 8), "++--+", (-4, -4, 4, 4, 4), 1)]:
        field = Field(q)
        check(history(field, e) == (signs, moments), (q, e, "history"))
        a, b, c, z = (field.row(i) for i in (0, 1, *e))
        check((a & b & c & z).bit_count() + 1 == common, (q, e, "cell"))
        if q in (47, 200087):
            check(history(field, e[::-1])[1] == moments, "reversal")
    check(views(11, (4, 7))[4][0] == views(11, (5, 8))[4][0] == 9,
          "fifth deletion")


def check_orbits():
    q = 743
    f = Field(q)
    marks = [None, 0, 1, 3, 478]
    group = set()
    for step, first in product((1, -1), range(5)):
        p = [marks[(first+step*i) % 5] for i in range(5)]
        group.add(tuple(project(q, p[:3], x) for x in p[3:]))
    check(len(group) == 10 and {history(f, e) for e in group} ==
          {("+++++", (24, -24, 24, -24, 24))}, "dihedral orbit")
    check(peel(q, group, 5) == group and not peel(q, group, 5, distinct=True),
          "dihedral partners")
    print("dihedral", q, len(group))

    q = 3299
    f = Field(q)
    group = set()
    for a, z in [(426, 930), (426, 1738), (510, 1913)]:
        for _ in range(3):
            group.update(((a, z), (q+1-z, q+1-a)))
            a, z = pow(1-a, -1, q), pow(1-z, -1, q)
    orbits = Counter(canonical(q, *e) for e in group)
    check(sorted(orbits.values()) == [6]*3, "three orbits")
    check(len({history(f, e) for e in group}) == 1, "one signed history")
    check(all(len(set(slots(q, a, (z,)).values())) == 5 for a, z in group),
          "five invariants")
    check(peel(q, group, 5) == group and not peel(q, group, 5, distinct=True),
          "three-orbit partners")
    print("three orbits", q, sorted(orbits.items()), history(f, (426, 930)))


def check_cycles(kept=None):
    expected = set()
    for q, left, count in [(4663, (2452, 4617, 4628), 64),
                           (31667, (7487, 15386, 17733), 66),
                           (41023, (12020, 17483, 34163), 66)]:
        f = Field(q)
        right = [x*pow(x-1, -1, q) % q for x in left]
        group = {(a, y) for i, a in enumerate(left) for j, y in enumerate(right) if i != j}
        histories = set()
        for _ in range(3):
            for edges in (group, {(z, a) for a, z in group}):
                key, = {history(f, e) for e in edges}
                histories.add(key)
                check(peel(q, edges, 2, distinct=True) == edges and not peel(q, edges, 4),
                      "cycle")
                reps = Counter(canonical(q, *e) for e in edges)
                check(sorted(reps.values()) == [2]*3, "repeated orbits")
                a, *rest = sorted({x for e in edges for x in e})
                vals = slots(q, a, rest)
                check(len(vals) == 126 and len(set(vals.values())) == count, "whole cycle")
                expected.update((q, x, y) for x, y in edges)
            group = {((1-pow(x, -1, q)) % q, (1-pow(y, -1, q)) % q) for x, y in group}
        check(len(histories) == 6, "history count")
        print("cycle", q, left, right, count, history(f, (left[0], right[1])))
    if kept is not None:
        actual = set()
        for line in kept:
            kind, q, mode, c, z = line.split()
            row = int(q), int(c), int(z)
            check(kind == "kept" and mode == "3" and row not in actual, "kept cycle")
            actual.add(row)
        check(actual == expected, "cycle classification")


if __name__ == "__main__":
    check_border()
    check_boundaries()
    check_orbits()
    if len(sys.argv) == 2 and sys.argv[1] == "--cycles":
        check_cycles(sys.stdin)
    else:
        check_cycles()
        if len(sys.argv) == 2:
            compare(sys.argv[1])
