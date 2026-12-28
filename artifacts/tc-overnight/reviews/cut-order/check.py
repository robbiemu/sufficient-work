"""Run from the project root with Python 3.11. No random choices or network."""
from collections import defaultdict
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path

# The independent oracles below use this implementation only for comparison.
spec = spec_from_file_location("cut_order", Path("artifacts/tc-overnight/t/theory/cut_order.py"))
target = module_from_spec(spec)
spec.loader.exec_module(target)


def capacity():
    # A decision tree may choose a new batch size on each branch.
    last = [1] * 66
    at64 = []
    for r in range(1, 10):
        cap = [max((m + 1) * last[k - m] for m in range(k + 1)) for k in range(66)]
        for k, v in enumerate(cap):
            q, j = divmod(k, r)
            assert v == (q + 1) ** (r - j) * (q + 2) ** j
        for n in range(1, 66):
            least = next(k for k, v in enumerate(cap) if v > n)
            assert sum(target.rounds(n, r)) == least
            if n == 64:
                at64.append(least)
        last = cap
    print("Adaptive leaf recurrence   R=1..9, budget 0..65, caps at 64", at64)


def compatible(kinds, first):
    # At each first answer choose any second ID whose answers determine all labels.
    branches = defaultdict(list)
    for cases in kinds:
        for rows, labels in cases:
            branches[rows[first]].append((rows, labels))
    return all(any(len({(rows[i], labels) for rows, labels in seq}) ==
                   len({rows[i] for rows, labels in seq}) for i in range(3))
               for seq in branches.values())


def three_rows():
    # After thinning, a packet for a given order and signs must serve all cuts.
    # Each observation here is the full (a,b) pair. Use t=1/2.
    kinds = []
    by_code = defaultdict(list)
    for ranks in permutations((1, 2, 3)):
        for signs in product((-1, 1), repeat=3):
            cases = []
            codes = set()
            for p in range(4):
                rows = tuple((-s * F(i + 3 * (i > p), 7), s)
                             for i, s in zip(ranks, signs))
                labels = tuple(2 * a + b > 0 for a, b in rows)
                cases.append((rows, labels))
                codes.add(target.compress(target.build(rows)))
            assert len(codes) == 1
            by_code[codes.pop()].append(cases)
            kinds.append(cases)
    for root in range(3):
        eligible = [c for c in kinds if compatible([c], root)]
        assert len(eligible) == 16
        assert any(compatible(batch, root) for batch in combinations(eligible, 4))
        assert not any(compatible(batch, root) for batch in combinations(eligible, 5))
    assert len(by_code) == 12
    for batch in by_code.values():
        assert len(batch) == 4 and any(compatible(batch, i) for i in range(3))
    print("Three rows   48 order/sign choices, at most 4 per packet, 12 codes")
    print("Fixed width   3 bits give 8 states, free lengths 0..3 give", sum(2**i for i in range(4)))


def perfect_tree():
    # Descending ID order maximizes the permutation index. Flip all except
    # ranks 1,2,4,..., the leftmost median on each level, to maximize the code.
    n = 63
    rows = []
    for i in range(n, 0, -1):
        s = -1 if i & (i - 1) else 1
        rows.append((-s * (2 * i - 1), s * 2 * n))
    packet = target.build(rows)
    code = target.compress(packet)
    assert code + 1 == factorial(n) * 2 ** (n - 6)
    assert code.bit_length() == 347
    for u in range(2 * n + 1):
        calls = []

        def probe(j):
            calls.append(j)
            a, b = rows[j]
            return a * (2 * n) + b * u > 0, b < 0

        got, path = target.perfect_search(n, code, probe)
        expected = sum(1 << i for i, (a, b) in enumerate(rows)
                       if a + b * F(u, 2 * n) > 0)
        assert got == expected and path == calls and len(set(calls)) == len(calls) == 6
    print("Perfect tree   largest code uses 347 bits, 127 requests including all 63 roots")


def words_and_buckets():
    for m in range(2, 7):
        signatures = {tuple(tuple(2 * x < 2 * j + 1 for x in word) for j in range(1, m))
                      for word in product(range(1, m + 1), repeat=4)}
        assert len(signatures) == m**4
    total = 0
    for n in (23, 64, 101):
        d = n.bit_length()
        for k in range(2 * d, n):
            width = k // 2
            buckets = [range(a, min(a + width, n)) for a in range(0, n, width)]
            for p in range(n + 1):
                bits = [i < p for i in range(n)]
                lo, hi, spent = 0, len(buckets), 0
                while lo < hi:
                    mid = (lo + hi) // 2
                    if bits[buckets[mid][-1]]:
                        lo = mid + 1
                    else:
                        hi = mid
                    spent += 1
                assert spent <= d
                inferred = [True] * n
                if lo < len(buckets):
                    block = buckets[lo]
                    spent += len(block)
                    inferred[block.start:block.stop] = [bits[i] for i in block]
                    inferred[block.stop:] = [False] * (n - block.stop)
                assert inferred == bits and spent <= k
                total += 1
    print("Words of length 4   separated for m=2..6, bucket replays", total)


def cosine():
    # q=(1,x,0), with x affine on each segment. Exact strict signed comparison.
    def direct(g, x, sign):
        dot = sign * (g[0] + g[1] * x)
        delta = (13 * dot)**2 - 144 * sum(a*a for a in g) * (1 + x*x)
        if sign > 0:
            return dot > 0 and delta > 0
        return dot >= 0 or delta < 0

    # Dot products of the first three vectors reach the 12/13 cutoff after
    # normalization at consecutive rational slopes. The fourth just touches.
    a, b = F(5, 12), F(2035, 828)
    vectors = [(119, -120, 0), (1, 0, 0), (119, 120, 0), (12, 0, 5)]
    intervals = [(-b, -a), (-a, a), (a, b), (F(0), F(0))]
    total = 0
    for sign in (1, -1):
        n = 3 if sign > 0 else 4
        for left, right in [(-3, 3), (-a, a), (0, a), (-b, 0), (a, b)]:
            events = []
            for i, (lo, hi) in enumerate(intervals[:n]):
                # At equality, a change at the root precedes one just after.
                for x, after in [(lo, sign > 0), (hi, sign < 0)]:
                    interior = left <= x < right if after else left < x <= right
                    if interior:
                        events.append((x, after, i))
            events.sort()
            assert len(events) <= 2 * n
            if left == -3:
                assert len(events) == 2 * n
            points = sorted({F(left), F(right)} | {x for x, _, _ in events})
            for t in points + [(x+y)/2 for x, y in zip(points, points[1:])]:
                bits = [direct(g, left, sign) for g in vectors[:n]]
                lo, hi, calls = 0, len(events), 0
                while lo < hi:
                    mid = (lo + hi) // 2
                    x, after, i = events[mid]
                    assert x == intervals[i][int(after != (sign > 0))]
                    if t > x or (t == x and not after):
                        lo = mid + 1
                    else:
                        hi = mid
                    calls += 1
                for _, _, i in events[:lo]:
                    bits[i] = not bits[i]
                assert calls <= (2 * n).bit_length()
                assert bits == [direct(g, t, sign) for g in vectors[:n]]
                total += 1
    print("Cosine   6/6 and 8/8 events, tied roots and singleton, requests", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    capacity()
    three_rows()
    perfect_tree()
    words_and_buckets()
    cosine()
