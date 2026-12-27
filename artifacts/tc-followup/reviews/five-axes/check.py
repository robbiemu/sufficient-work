"""Independent integer checks and a complete decoder for the six-row example."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path


def determinant(a, b):
    return a[0] * b[1] - a[1] * b[0]


def cut_example():
    h = ((6, 0), (4, 1), (2, 1), (0, 1), (-3, 1), (-4, 1))
    squared = [sum(determinant(v, w)**2 for w in h) for v in h]
    assert (sum(squared[::2]), sum(squared[1::2])) == (405, 403)
    values = []
    for sign in (-1, 1):
        w = tuple(a - b + sign*c for a, b, c in zip(h[2], h[4], h[0]))
        values.append(determinant(h[1], w))
    assert values == [1, -11]
    dep = [-determinant(h[3], v) for v in h]
    assert dep == [6, 4, 2, 0, -3, -4] and squared[3] == 81
    assert sum(map(abs, dep[1:])) == 13 < 9 + dep[0]
    print("first odd contribution with and without flipping", *values)


def census():
    types = set()
    signed = 0
    for rows in combinations_with_replacement(product((-1, 0, 1), repeat=2), 6):
        if not any(determinant(*pair) for pair in combinations(rows, 2)):
            continue
        signed += 1
        types.add(tuple(sorted(max((x, y), (-x, -y)) for x, y in rows)))
        # Some nonzero perpendicular has support at most four.
        choices = [[determinant(i, j) for j in rows] for i in rows if any(i)]
        v = max(choices, key=lambda w: w.count(0))
        a = list(map(abs, v))
        assert v.count(0) >= 2 and 0 < max(a)
        assert sum(a) - 2 * max(a) <= isqrt(sum(x*x for x in a))
    assert len(types) == 185
    print("rank-two ternary multisets, signed and projective", signed, len(types))

    slopes = sorted({F(i, j) for i in range(-3, 4) for j in (1, 2, 3)})
    lines = [(u.denominator, u.numerator) for u in slopes] + [(0, 1)]
    counts = Counter()
    cuts = forced = failures = ties = 0
    for rows in combinations(lines, 6):
        xx = sum(x*x for x, y in rows)
        xy = sum(x*y for x, y in rows)
        yy = sum(y*y for x, y in rows)
        den = xx*yy - xy*xy
        leverage = [yy*x*x - 2*xy*x*y + xx*y*y for x, y in rows]
        assert sum(leverage) == 2*den
        ties += sum(leverage[::2]) == den
        pivot = []
        passed = 0
        for i, v in enumerate(rows):
            a = [abs(determinant(v, w)) for w in rows]
            assert sum(x*x for x in a) == leverage[i]
            threshold = sum(a) - isqrt(leverage[i])
            pivot.append(2*a[(i+3) % 6] >= threshold)
            passed += 2*max(a) >= threshold
        counts[passed] += 1
        failures += not pivot[0]
        forced += sum(pivot[int(sum(leverage[::2]) > den)::2]) == 1

        for r in range(6):
            h = rows[r:] + tuple((-x, -y) for x, y in rows[:r])
            w = tuple(a - b + c for a, b, c in zip(*h[1::2]))
            alternating = 0
            for i in (0, 2, 4):
                odd = sum(abs(determinant(h[i], v)) for v in h[1::2])
                odd -= 2 * abs(determinant(h[i], h[(i+3) % 6]))
                assert odd == (-1 if i == 2 else 1) * determinant(h[i], w)
                b, c = (v for j, v in enumerate(h[::2]) if 2*j != i)
                weight = determinant(b, c)
                assert weight > 0
                alternating += weight * odd
            assert alternating == 0
            if sum(leverage[r % 2::2]) <= den:
                assert any(pivot[r % 2::2])
            cuts += 1
    assert counts == {4: 104, 5: 1282, 6: 6622}
    assert (cuts, forced, failures) == (6 * 8008, 714, 3763)
    print("six-line cases by passing count", sorted(counts.items()))
    print("cyclic lifts, unique in selected triple, zero fails, ties",
          cuts, forced, failures, ties)


def triangles():
    # Homogeneity permits t=1. Degree at most seven in each free variable.
    for u, v in product(range(8), repeat=2):
        x, y, z = 1 + u, 1 + v, 1
        a, b, c = y + z, z + x, x + y
        s, q = x + y + z, x*y*z
        diff = s*(a*b*c)**2 - 4*q*((a*b)**2 + (b*c)**2 + (c*a)**2)
        U, V = u + v, u*v
        rhs = (V**2*U**3 + V**2*(15*U**2 - 4*V) + 4*V*U*(3*U**2 + 7*V)
               + 8*(U**2 + V)**2 + 32*U*(U**2 - 2*V) + 32*(U**2 - 3*V))
        assert diff == rhs
    count = equal = 0
    for c in range(1, 51):
        for b in range(c//2 + 1, c+1):
            for a in range(c-b+1, b+1):
                # Double the integer sides, so all contact lengths are integers.
                x, y, z = b+c-a, c+a-b, a+b-c
                s, q = a+b+c, x*y*z
                lhs = s*(a*b*c)**2
                rhs = q*((a*b)**2 + (b*c)**2 + (c*a)**2)
                assert lhs >= rhs and (lhs == rhs) == (a == c)
                count += 1
                equal += lhs == rhs
    assert (count, equal) == (11375, 50)
    print("polynomial grid, integer triangles, equality", 64, count, equal)


def transpose(a):
    return tuple(zip(*a, strict=True))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col, strict=True))
                       for col in transpose(b)) for row in a)


def flat(a):
    return tuple(x for row in a for x in row)


def decoder():
    unit = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    a = ((-1, -2, -3, -7), (-1,)*4) + unit
    h = (1, 0, 1, 2, 3, 15)
    turn = tuple(tuple(int(i == j) - F(x*y, 120) for j, y in enumerate(h))
                 for i, x in enumerate(h))
    centers = tuple(tuple(b/16 for b in row) for row in mul(turn, a))
    assert all(isinstance(t, F) for t in flat(centers))
    x = tuple(F(v, 40) for v in (7, -33, -26, -19))

    def weight(row):
        return unit[:1] + (row,) + unit[1:] + ((0,)*4,)

    y = centers[:1] + centers[2:5]
    assert mul(weight(x), y) == centers
    assert mul(turn, centers) == tuple(tuple(F(v, 16) for v in r) for r in a)
    law = Path(__file__).resolve().parents[2] / "axes" / "hyperplane" / "law.py"
    atoms = run_path(str(law))["rounds"](x, transpose(y))
    words, shared = set(), set()
    targets = flat(weight(x)) + flat(y) + flat(centers)
    totals = [defaultdict(F) for _ in range(1 + len(targets) + 2)]
    for u, cols, mass in atoms:
        # Enclose each square root independently, without using the sampler's
        # comparison, normalization or addition operations.
        lower = F(0)
        for q, coef in mass.v.items():
            n = isqrt((q.numerator << 192) // q.denominator)
            lower += coef * F(n + int(coef < 0), 1 << 96)
        assert lower > 0
        U, V = weight(u), transpose(cols)
        fields = flat(U) + flat(V)
        assert len(fields) == 40 and set(fields) <= {-1, 0, 1}
        # Two-bit offset binary for each transmitted field.
        bits = "".join(format(v + 1, "02b") for v in fields)
        assert len(bits) == 80 and bits not in words
        words.add(bits)
        shared.add(bits[:48])
        rows = tuple(tuple(int(bits[i+j:i+j+2], 2)-1 for j in range(0, 8, 2))
                     for i in range(0, 80, 8))
        z = mul(rows[:6], rows[6:])
        values = fields + flat(z)
        assert all(floor(t) <= p <= ceil(t) for p, t in zip(values, targets, strict=True))
        restored = mul(turn, z)
        losses = tuple(sum((row[j] - F(orig[j], 16))**2
                           for row, orig in zip(restored, a) for j in pair)
                       for pair in ((0, 1), (2, 3)))
        for acc, v in zip(totals, (1,) + values + losses, strict=True):
            for q, coef in mass.v.items():
                acc[q] += coef * v
    expected = (1,) + targets + (F(103, 256), F(1151, 1920))
    for acc, t in zip(totals, expected, strict=True):
        assert acc[1] == t and all(q == 1 or v == 0 for q, v in acc.items())
    assert (len(words), len(shared)) == (30, 16)
    print("distinct 80-bit words, shared matrices, scalar means, product means",
          len(words), len(shared), len(fields), len(flat(z)))
    print("restored losses", *expected[-2:])


if __name__ == "__main__":
    assert __debug__
    cut_example()
    census()
    triangles()
    decoder()
