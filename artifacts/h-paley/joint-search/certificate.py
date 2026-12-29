"""Input-specific four-anchor sign checks, using direct lists on small test panels."""
from functools import reduce
from itertools import combinations
from math import prod
from operator import and_
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from inversion import correlations
from rigidity import check


class Test:
    def __init__(self, q):
        self.q = q
        squares = {x*x % q for x in range(1, q)}
        self.c = [0]+[1 if x in squares else -1 for x in range(1, q)]
        self.inv = [0]+[pow(x, -1, q) for x in range(1, q)]
        self.I = correlations(q, squares, 0, 1)
        self.bins = {}
        for i in range(2, q):
            self.bins.setdefault(self.I[i], []).append(i)
        raw = bytearray((q+7)//8)
        for x in squares:
            raw[x//8] |= 1 << (x % 8)
        self.word = int.from_bytes(raw, "little")
        self.mask = (1 << q)-1

    def row(self, r):
        return (self.word << r) & self.mask | (self.word >> (self.q-r))

    def frame(self, a, b):
        if self.c[b-a] < 0:
            a, b = b, a
        return a, b-a

    def normalize(self, rows):
        a, d = self.frame(*rows[:2])
        return tuple((x-a)*self.inv[d] % self.q for x in rows)

    def triple(self, a, b, z):
        u, d = self.frame(a, b)
        return self.I[(z-u)*self.inv[d] % self.q]

    def stats(self, rows):
        return {s: reduce(and_, (rows[i] for i in s)).bit_count()
                for k in (3, 4) for s in combinations(range(len(rows)), k)}

    def decode(self, observed):
        # Only the physical row words enter the observed counts.
        q = self.q
        h = self.stats(observed)

        def extend(prefix, pos, j):
            i0, i1 = pos[:2]
            rest = tuple(combinations(pos, 2))[1:]
            u, d = self.frame(prefix[i0], prefix[i1])
            for x in self.bins[h[i0, i1, j]]:
                z = (u+d*x) % q
                if any(z == prefix[i] for i in pos):
                    continue
                if any(self.triple(prefix[a], prefix[b], z) != h[a, b, j]
                       for a, b in rest):
                    continue
                if all((self.row(prefix[a]) & self.row(prefix[b]) &
                        self.row(prefix[c]) & self.row(z)).bit_count() == h[a, b, c, j]
                       for a, b, c in combinations(pos, 3)):
                    yield z

        live = [(0, 1), (1, 0)]
        widths = []
        for j in (2, 3, 4):
            following = []
            for r in live:
                choices = list(extend(r, tuple(range(j)), j))
                if j == 4 and not self.separated(r, choices):
                    return widths, None
                following.extend(r+(z,) for z in choices)
            live = following
            widths.append(len(live))
        for j in range(5, len(observed)):
            following = []
            for r in live:
                candidates = None
                for pos in combinations(range(5), 4):
                    choices = list(extend(r, pos, j))
                    if not self.separated([r[i] for i in pos], choices):
                        return widths, None
                    candidates = set(choices) if candidates is None else candidates.intersection(choices)
                check(len(candidates) <= 1, "five-subset sign contradiction")
                for z in candidates:
                    if z in r:
                        continue
                    other = self.stats([self.row(x) for x in r+(z,)])
                    if all(value == h[p] for p, value in other.items()):
                        following.append(r+(z,))
            live = following
            widths.append(len(live))
        return widths, live

    def separated(self, anchors, choices):
        return len({prod(self.c[a-z] for a in anchors) for z in choices}) == len(choices)


PANELS = {
    31: (3, 20, 28, 29, 0, 1, 2, 4),
    47: (4, 30, 34, 35, 0, 1, 2),
    127: (2, 8, 68, 89, 0, 1, 3, 4),
    8191: (355, 1761, 4007, 4772, 0, 1, 2),
    131071: (404, 24834, 25187, 90017, 0, 1, 2),
    524287: (42961, 279905, 288816, 470739, 0, 1, 2),
}


def example(q):
    rows = PANELS[q]
    core = Test(q)
    # A fixed permutation of columns. The check of labels is separate.
    physical = []
    for r in rows:
        bits = bytearray((q+7)//8)
        for j in range(q):
            if core.c[(3*j+5-r) % q] > 0:
                bits[j//8] |= 1 << (j % 8)
        physical.append(int.from_bytes(bits, "little"))
    widths, solutions = core.decode(physical)
    print(q, widths, "same sign" if solutions is None else len(solutions), flush=True)
    if q == 47:
        check(solutions is None, "a full tie can have the same sign")
    else:
        check(solutions == [core.normalize(rows)], "unique labeling in this example")
        check(widths[3] >= 2, "six-row quartic tie")


if __name__ == "__main__":
    for size in PANELS:
        if size <= 8191 or "--large" in sys.argv:
            example(size)
