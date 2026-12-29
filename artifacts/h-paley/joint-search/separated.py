"""Group full three-anchor fibers by history and check the level-one exclusions.

Input is fibers.cpp output. Explicit cores include triples. A sweep only emits
fibers of size at least four, so analyze only four-sets with --sweep.
"""
from collections import Counter
from itertools import combinations
from math import comb
import sys


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def j(q, t):
    r = t*(t-1) % q
    return 256 * pow(r+1, 3, q) * pow(r, -2, q) % q


def invariants(q, a, z):
    # The last curve uses the same inversion as arithmetic.md.
    args = (z, z*pow(a, -1, q), (z-1)*pow(a-1, -1, q),
            (1-a)*z*pow(z-a, -1, q))
    return {j(q, x) for x in args}


def images(q, a, z):
    # The three nonidentity double transpositions of infinity, 0, 1, a.
    u = (z-a)*pow(z-1, -1, q) % q
    return a*pow(z, -1, q) % q, u, a*pow(u, -1, q) % q


class Field:
    def __init__(self, q):
        self.q = q
        data = bytearray((q+7)//8)
        for x in range(1, (q+1)//2):
            y = x*x % q
            data[y//8] |= 1 << (y % 8)
        self.bits = int.from_bytes(data, 'little')
        self.mask = (1 << q) - 1

    def row(self, x):
        return ((self.bits << x) & self.mask) | (self.bits >> (self.q-x))

    def key(self, a, z):
        # All five four-row coordinates directly, in physical column order.
        u, v, w, x = map(self.row, (0, 1, a, z))
        return ((u & v & w).bit_count(), (u & v & x).bit_count(),
                (u & w & x).bit_count(), (v & w & x).bit_count(),
                self.q - 2*(u ^ v ^ w ^ x).bit_count())


def classify(q, fibers, summary, sweep):
    orders = (4,) if sweep else (3, 4)
    expected = {3: summary[2], 4: summary[3]}
    field = None
    counts = Counter()
    same = Counter()
    by_history = Counter()
    types = Counter()
    witness = None
    for a, zs in fibers:
        check(1 < a < q and list(zs) == sorted(set(zs))
              and all(1 < z < q and z != a for z in zs), "invalid labels")
        signs = {z: tuple(pow(z-b, q//2, q) == 1 for b in (0, 1, a)) for z in zs}
        js = {z: invariants(q, a, z) for z in zs}
        if not sweep:
            if field is None:
                field = Field(q)
            key = field.key(a, zs[0])
            check(all(field.key(a, z) == key for z in zs[1:]), "spurious fiber")
        for h in orders:
            counts[h, "total"] += comb(len(zs), h)
            for chosen in combinations(zs, h):
                if not sweep and h == 4:
                    targets = [images(q, a, z) for z in chosen]
                    partition = Counter(min(z, *row) for z, row in zip(chosen, targets))
                    shape = tuple(sorted(partition.values(), reverse=True))
                    swaps = sum(all(t in chosen and t != z for z, t in zip(chosen, col))
                                for col in zip(*targets))
                    types[shape, swaps] += 1
                if len(set().union(*(js[z] for z in chosen))) != 4*h:
                    continue
                counts[h, "separated"] += 1
                if len({signs[z] for z in chosen}) > 1:
                    continue
                if sweep:
                    if field is None:
                        field = Field(q)
                    key = field.key(a, chosen[0])
                    check(all(field.key(a, z) == key for z in chosen[1:]), "bad control")
                counts[h, "signed"] += 1
                same[h, key, signs[chosen[0]]] += 1
                by_history[h, key] += 1
                if h == 4 and witness is None:
                    witness = a, chosen, key
    for h in orders:
        check(counts[h, "total"] == expected[h], "incomplete file")
        counts[h, "peak"] = max((v for (r, _), v in by_history.items() if r == h), default=0)
        counts[h, "peak_stratum"] = max((v for (r, _, _), v in same.items() if r == h), default=0)
        if not sweep:
            print("count", q, h, *(counts[h, k] for k in
                  ("total", "separated", "signed", "peak", "peak_stratum")))
    if not sweep:
        print("orbits", q, sorted(types.items()))
    if witness:
        print("witness", q, *witness, counts[4, "signed"], counts[4, "peak"],
              counts[4, "peak_stratum"])
    return counts


def main(stream, sweep):
    fibers, results = set(), {}
    current = None
    for line in stream:
        tag, *values = line.split()
        q, *rest = map(int, values)
        check(current in (None, q) and q not in results, "bad field order")
        if tag == "fiber":
            current = q
            entry = rest[0], tuple(rest[1:])
            check(entry not in fibers, "repeated fiber")
            fibers.add(entry)
        else:
            check(tag == "summary" and len(rest) == 5, "bad summary")
            results[q] = classify(q, sorted(fibers), rest, sweep)
            fibers.clear()
            current = None
    check(results and not fibers, "missing summary")
    if sweep:
        for lower, upper, moduli in ((19, 4000, (3, 7)), (4000, 10000, (7,)),
                                      (min(results), max(results)+1, (3,)),
                                      (min(results), max(results)+1, (7,))):
            group = [r for q, r in results.items() if lower <= q < upper and q % 8 in moduli]
            if group:
                print("range", lower, upper, moduli, len(group),
                      sum(r[4, "separated"] > 0 for r in group),
                      sum(r[4, "signed"] > 0 for r in group),
                      max(r[4, "peak"] for r in group))


if __name__ == "__main__":
    main(sys.stdin, "--sweep" in sys.argv)
