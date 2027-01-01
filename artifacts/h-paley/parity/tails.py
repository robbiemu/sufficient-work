"""Dyadic multiplicities and full separation at selected extremal ratios."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint-search"))
from whole import check, phi2, phi3_zero, root_signs, slots


# Select one attaining level per raw maximum in moments.md, using both ties at 4091.
TARGETS = {
    31: {0: (6, 6)}, 127: {8: (176, 380)}, 191: {0: (1152, 3820)},
    1031: {0: (12878, 50070)}, 4091: {60: (59484, 265836), -60: (58632, 267564)},
    8191: {-8: (60672, 226644)}, 131071: {40: (2748444, 13701632)},
    524287: {232: (55208484, 420973516)},
}


def levels(p, targets):
    squares = {x*x % p for x in range(1, (p+1)//2)}
    positive = sorted(x for x in squares if x-1 in squares)
    check(len(positive) == (p-3)//4, "positive intersection")
    # Pack from bytes to avoid quadratic work allocating the initial masks.
    def packed(labels):
        raw = bytearray((p+7)//8)
        for v in labels:
            raw[v//8] |= 1 << (v % 8)
        return int.from_bytes(raw, "little")

    mask = packed(positive)
    base = packed(squares)
    doubled = (base << p) | base
    result = {t: [] for t in targets}
    for x in positive:
        t = 8*(mask & (doubled >> (p-x))).bit_count() + 7 - p
        if t in targets:
            result[t].append(x)
    return result, squares


def filters(p, r, leaves, h):
    simple = 0
    through_three = None
    for group in combinations(leaves, h):
        values = list(slots(p, r, group).values())
        if len(set(values)) != comb(h+4, 4):
            continue
        simple += 1
        if through_three is None and all(phi2(x, y) % p and not phi3_zero(p, x, y)
                                         for x, y in combinations(values, 2)):
            through_three = group
    print("separation", h, comb(len(leaves), h), simple, through_three)


def tail(p, t, labels, squares):
    # Count both directions, then choose the least peak ratio with r-1 square.
    degrees = Counter()
    for x in labels:
        a = pow(x, -1, p)
        degrees.update((a*y) % p for y in labels if y != x)
    peak = max(degrees.values())
    check(tuple(sum(d**h for d in degrees.values()) for h in (3, 4))
          == TARGETS[p][t], (p, t))
    tails = [sum(d >= 1 << i for d in degrees.values()) for i in range(peak.bit_length())]
    r = min(u for u, d in degrees.items() if d == peak and u-1 in squares)
    level = set(labels)
    leaves = sorted(pow(x, -1, p) for x in labels if x*r % p in level)
    check(len(leaves) == peak and all(root_signs(p, r, a) == (1, -1, -1)
                                     for a in leaves), (r, leaves))
    print("tail", p, t, len(labels), tails, peak, r, leaves, flush=True)
    for h in (3, 4):
        filters(p, r, leaves, h)


if __name__ == "__main__":
    for prime, targets in TARGETS.items():
        if prime > 8191 and "--large" not in sys.argv:
            continue
        groups, square = levels(prime, targets)
        for value, group in groups.items():
            tail(prime, value, group, square)
