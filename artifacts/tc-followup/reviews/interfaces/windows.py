"""Count detectable decisions by inserting one price rank at a time."""
from itertools import accumulate, permutations, product
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "price"))
import counts


def weighted(n, extended):
    # F[b,c] sums 2^K over permutations with final ranks b,c. For consecutive
    # windows H restricts the preceding rank a to a < min(b,c).
    f, h = [[0, 1], [1, 0]], [[0, 0], [0, 0]]
    for m in range(2, n):
        x = [[0] * (m + 1) for _ in range(m + 1)]
        y = [[0] * (m + 1) for _ in range(m + 1)]
        for c in range(m):
            a = list(accumulate((row[c] for row in f), initial=0))
            z = list(accumulate((row[c] for row in h), initial=0))
            for d in range(m + 1):
                # Insert rank d. The old c maps to r, and b survives below
                # both final ranks iff b < min(c,d). Sum over b by prefixes.
                r = c + int(d <= c)
                if extended:
                    x[r][d] = a[m] + (a[d] - a[1] if d > c > 0 else 0)
                else:
                    x[r][d] = a[m] + (z[d] if d > c else 0)
                    y[r][d] = a[min(c, d)] + (z[c] if d > c else 0)
        f, h = x, y
    return sum(map(sum, f))


def sums(items):
    v = [0]
    for a in items:
        v += [w + a for w in v]
    return v


def verify(n, extended):
    total = decisions = 0
    for p in permutations(range(n)):
        cost = sums(10000 + x for x in p)
        tests = {}
        for j in range(3, n):
            if p[j] <= max(p[j-2:j]):
                continue
            for i in range(j-3, -1 if extended else j-4, -1):
                if p[i] < min(p[j-2:j]):
                    tests[j] = i
                    break
        for bits in product((False, True), repeat=len(tests)):
            large = dict(zip(tests, bits, strict=True))
            a = [0]
            for j in range(1, n):
                gap = a[-1] + 1 if large.get(j) else n + 1 - j
                a.append(a[-1] + gap)
            gain = sums(10000 + x for x in a)
            for j, i in tests.items():
                higher = (1 << n) - (1 << (j+1))
                x = higher + (1 << i) + (1 << j)
                y = higher + (3 << (j-2))
                budget = max(cost[x], cost[y])
                winner = x if large[j] else y
                assert gain[winner] > max(v for m, v in enumerate(gain)
                                          if m != winner and cost[m] <= budget)
                decisions += 1
            total += 1
    assert weighted(n, extended) == total
    print("Seven tiles, weighted count and forced decisions", total, decisions)


if __name__ == "__main__":
    assert __debug__
    g = 76
    assert g * (1 << (g-1)) < counts.alphabet(counts.F(1, 16))
    n2 = counts.expanded_counts()[0][1]
    jensen = (n2 * factorial(g))**12 << (g-3)
    assert 1 << (12*8339) < jensen < 1 << (12*8340)
    for extended, bits in ((False, 8342), (True, 8358)):
        print("Rightmost cheaper tile" if extended else "Consecutive windows")
        verify(7, extended)
        w = weighted(g, extended)
        assert 1 << (bits-1) < n2*w <= 1 << bits
        print("76 tiles, weighted count", w)
        print("Necessary bits from this construction", bits)
