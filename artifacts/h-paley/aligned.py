"""Test all five-anchor ties emitted by cliques.cpp, using exact row signs."""
from collections import defaultdict
from itertools import combinations
import sys

from rigidity import check


def verify(q, witnesses):
    expected = {127: 5, 8191: 34, 131071: 36, 524287: 45}
    check(len(witnesses) == len(set(witnesses)) == expected[q], "census size")
    flags = bytearray((q+7)//8)
    for i in range(1, q):
        t = i*i % q
        flags[t//8] |= 1 << (t % 8)
    word = int.from_bytes(flags, "little")
    mask = (1 << q)-1

    def row(x):
        return ((word << x) & mask) | (word >> (q-x))

    x, y = row(0), row(1)
    images = set()
    for anchors in witnesses:
        check(len(set(anchors)) == len(anchors) == 5 and
              1 < min(anchors) <= max(anchors) < q, "anchors")
        rows = [row(j) for j in anchors]
        for a, b in combinations(rows, 2):
            check((x & a & b).bit_count() == (y & a & b).bit_count(), "triple tie")
        check(any((x & a & b & c).bit_count() != (y & a & b & c).bit_count()
                  for a, b, c in combinations(rows, 3)), "four-way tie")

        for a, b in combinations(anchors, 2):
            if not word & (1 << ((b-a) % q)):
                a, b = b, a
            slope = pow(b-a, -1, q)
            image = tuple(sorted((j-a)*slope % q for j in anchors))
            check(image not in images, "two distinct pairs tied at the same anchors")
            images.add(image)
    print("core", q, "five-anchor sets containing 0,1 with a tie", len(images))


groups = defaultdict(list)
for line in sys.stdin:
    if line.startswith("five "):
        q, *witness = map(int, line.split()[1:])
        groups[q].append(tuple(witness))
limit = int(sys.argv[1]) if len(sys.argv) == 2 else 8191
check(limit in (8191, 131071, 524287), "expected last prime")
check(set(groups) == {q for q in (127, 8191, 131071, 524287) if q <= limit}, "missing census")
for prime, sets in groups.items():
    verify(prime, sets)
