"""Exact uniform-pilot bound using the maximum sampled inversion degree."""
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt


def hinge_rows(nmax, mmax, size, radius):
    """B(n,m,size,radius) in pilot_kendall.md, one population at a time."""
    prev = {}
    zero = (0,) * (radius + 1)
    for n in range(nmax + 1):
        cur = {}
        for j in range(max(0, size + n - nmax), min(n, size) + 1):
            clean = tuple(comb(n, j) * t for t in range(radius + 1))
            for m in range(min(mmax, comb(n, 2)) + 1):
                if not m or j < 2:
                    value = clean
                elif j == n:
                    value = tuple(max(0, t - m) for t in range(radius + 1))
                else:
                    a = b = zero
                    if m <= comb(n - 1, 2):
                        x, y = prev[j, m], prev[j - 1, m]
                        a = tuple(i + h for i, h in zip(x, y))
                    if m >= n - 1:
                        x, y = prev[j, m - n + 1], prev[j - 1, m - n + 1]
                        b = tuple(i + h for i, h in zip(x, (0,) * (j - 1) + y))
                    value = tuple(map(max, a, b))
                cur[j, m] = value
        prev = cur
        if n >= size:
            yield [cur[size, m][radius] for m in range(min(mmax, comb(n, 2)) + 1)]


def count_cap(total, var_num, a, b):
    """Largest integer p allowed by a*p-b <= 2*sqrt(var_num*p*(total-p))."""
    if a * total <= b:
        return total
    s = a * a + 4 * var_num
    t = 2 * a * b + 4 * var_num * total
    p = (t + isqrt(t * t - 4 * s * b * b)) // (2 * s)
    assert a * p <= b or (a * p - b)**2 <= 4 * var_num * p * (total - p)
    assert a * (p + 1) > b and (a * (p + 1) - b)**2 > 4 * var_num * (p + 1) * (total - p - 1)
    return p


def bounds(nmax, mmax, size, degree, left, radius):
    """Upper bounds on pass counts for each population edge count through mmax."""
    assert 4 <= size <= nmax and 1 <= degree < size
    assert 0 <= left < degree and radius > left
    assert 2 * (size - 1 + left) <= size * (degree - 1)
    prev = []
    hinges = hinge_rows(nmax - 1, mmax, size - 1, radius)
    for n in range(size, nmax + 1):
        hinge = next(hinges)
        total = comb(n, size)
        c2, c3, c4 = [comb(n - j, size - j) for j in (2, 3, 4)]

        def at(d, h):
            return comb(d, h) * comb(n - 1 - d, size - 1 - h)

        low = [sum(at(d, h) for h in range(degree + 1)) for d in range(n)]
        at_cap = n * max(at(d, degree) for d in range(n))
        cur = []
        for m in range(min(mmax, comb(n, 2)) + 1):
            first = m * c2
            base = first + m * (m - 1) * c4
            best = 0
            lo = max((2 * m + n - 1) // n, m - comb(n - 1, 2))
            for d in range(lo, min(m, n - 1) + 1):
                # Remove a maximum-degree vertex. A sampled row with more
                # than 'degree' errors must leave at most 'left' other edges.
                omit = prev[m - d] if n > size else 0
                use = low[d] + hinge[m - d] // (radius - left)
                cap = min(total, omit + use)
                if cap <= best:
                    continue
                a, rem = divmod(2 * m, d) if d else (0, 0)
                wedges = a * d * (d - 1) + rem * (rem - 1)
                second = base + wedges * (c3 - c4)
                var_num = total * second - first * first
                assert var_num >= 0
                cap = min(cap, count_cap(total, var_num, 2 * first - size * degree * total, 0))
                cap = min(cap, count_cap(total, var_num, 2 * first - size * (degree - 1) * total,
                                         at_cap * total))
                best = max(best, cap)
            cur.append(best)
        prev = cur
    return prev


def allowed(edges, degree=5, left=4):
    d = {}
    for u, v in edges:
        d[u] = d.get(u, 0) + 1
        d[v] = d.get(v, 0) + 1
    high = max(d.values(), default=0)
    return high <= degree or len(edges) - high <= left


def exhaustive():
    n, size, degree, left, radius = 6, 5, 3, 1, 3
    pairs = list(combinations(range(n), 2))
    upper = bounds(n, len(pairs), size, degree, left, radius)
    actual = [0] * len(upper)
    for mask in range(1 << len(pairs)):
        edges = [e for i, e in enumerate(pairs) if mask >> i & 1]
        passes = sum(allowed([e for e in edges if v not in e], degree, left) for v in range(n))
        actual[len(edges)] = max(actual[len(edges)], passes)
    assert all(a <= b for a, b in zip(actual, upper))
    print("graphs", 1 << len(pairs), "subsets per graph", comb(n, size))
    print("observed maxima", *actual)
    print("upper bounds   ", *upper)


def occupancy(parts, cap):
    """Selections of 32 using up to cap rows per block and no other rows."""
    p = [1] + [0] * 32
    for size in parts:
        p = [sum(comb(size, i) * p[j - i] for i in range(min(cap, j) + 1))
             for j in range(33)]
    return p[32]


def inversions(order):
    assert sorted(order) == list(range(len(order)))
    return [(x, y) for x, y in combinations(order, 2) if x > y]


def audit():
    total = comb(64, 32)
    upper = bounds(64, 505, 32, 5, 4, 14)[505]
    risk = Fraction(upper, total)
    assert upper == 89928547421271608 and risk < Fraction(1, 20)
    print("risk upper", upper, "/", total, f"{float(risk):.10f}")

    # Two reversed sixes and two exchanges of consecutive fives.
    order = [*range(5, -1, -1), *range(11, 5, -1)]
    for i in (12, 22):
        order.extend([*range(i + 5, i + 10), *range(i, i + 5)])
    assert len(order) == 32 and len(inversions(order)) == 80 and allowed(inversions(order))

    assert allowed(inversions([31, 1, 0, 3, 2, 5, 4, 7, 6, *range(8, 31)]))
    assert not allowed(inversions([31, 1, 0, 3, 2, 5, 4, 7, 6, 9, 8, *range(10, 31)]))

    # Eight reversed blocks. The total-count test needs exactly four per block.
    spread = inversions([8 * i + j for i in range(8) for j in reversed(range(8))])
    assert len(spread) == 224
    new = Fraction(occupancy([8] * 8, 6), total)
    old = Fraction(comb(8, 4)**8, total)
    print("eight eights", new, old, f"{float(new):.10f}", f"{float(old):.10f}")

    # Exchange an initial pair and the next 24 rows as intact blocks.
    twin = inversions([*range(2, 26), 0, 1, *range(26, 64)])
    assert len(twin) == 48
    miss = Fraction(sum(comb(24, i) * comb(38, 30 - i) for i in range(6, 25)), total)
    print("two by 24", 1 - miss, f"{float(1 - miss):.10f}", "old 1")

    # Four universal rows and six reversed tens.
    hard = inversions([63, 62, 61, 60] + [10 * i + j for i in range(6) for j in reversed(range(10))])
    assert len(hard) == 516
    lower = Fraction(occupancy([10] * 6, 8), total)
    assert lower > Fraction(1, 20)
    print("degree seven lower", lower, f"{float(lower):.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions enabled")
    exhaustive()
    audit()
