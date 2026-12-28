"""Independent exact checks for bit-allocation.md. Requires assertions."""
from fractions import Fraction as Q
from itertools import product


def edge_test():
    # For binary labels, fitted SSE is (zero mass)(one mass)/(total mass).
    labels = ((0, 0, 1), (0, 1, 1))
    budget = Q(1, 9)

    def losses(w):
        groups = (w, tuple(1 - x for x in w))
        return tuple(sum(Q(m * (sum(g) - m), 3 * sum(g))
                         for g in groups if sum(g)
                         for m in [sum(x * y for x, y in zip(g, row))])
                     for row in labels)

    vertices = [losses(w) for w in product(range(2), repeat=3)]
    assert min(x for x, y in vertices if y <= budget) == Q(1, 6)
    hits, halves = [], 0
    for i, a, b in product(range(3), range(2), range(2)):
        vals = []
        for u in (0, Q(1, 2), 1):
            w = [a, b]
            w.insert(i, u)
            vals.append(losses(w))
        # On each open half an objective strictly exceeds the threshold,
        # by concavity and a strict inequality at one of the two ends.
        for left, right in zip(vals, vals[1:]):
            assert any(min(x, y) >= budget and max(x, y) > budget
                       for x, y in zip(left, right))
            halves += 1
        if max(vals[1]) <= budget:
            assert vals[1] == (budget, budget)
            hits.append((i, a, b))
    assert hits == [(1, 0, 1), (1, 1, 0)]
    print("Joint optimum 1/9 vs deterministic 1/6")
    print("Open half-edges excluded", halves, "midpoint hits", hits)


def layouts(bits):
    p, M = 2 ** (bits - 2), 2 ** bits
    splits = compatible = 0
    coeffs, multiple = set(), set()
    # L and the highs use rows 0,...,p-1. High f1,f2 occupy columns 0,1.
    # Enumerate every remaining first index choice including unused words.
    for r in range(p, M + 1):
        for h in range(2, M // r + 1):
            for q in range(1, M // (r * h) + 1):
                splits += 1
                for j, l2, j1 in product(range(r), range(h), range(h)):
                    table = {(i, k): (i, k) for i in range(1, p) for k in range(2)}
                    lows = ((0, 0), (0, l2), (j, j1), (j, 1))
                    if any(table.setdefault(cell, (0, k % 2)) != (0, k % 2)
                           for k, cell in enumerate(lows)):
                        continue
                    compatible += 1
                    if q > 1:
                        multiple.add((r, h, q, j, l2, j1))
                        continue
                    if j == 0:
                        # The two basis directions both go onto the low line.
                        assert table[0, 0] == (0, 0) and table[0, 1] == (0, 1)
                        continue
                    assert j >= p and h <= 3
                    # Each possible invertible low row forces the third word.
                    # Solve for the other matrix's scalar row on the g line.
                    for which, slot in enumerate((l2, j1)):
                        if slot < 2:
                            continue
                        words = [(1, 0), (0, 1), ((2, 0), (0, Q(1, 2)))[which]]
                        u, v = ((j1, 1), (0, l2))[which]
                        (a, b), (c, d) = words[u], words[v]
                        det = a * d - b * c
                        assert det
                        m, n = Q(d - 2 * b, det), Q(2 * a - c, det)
                        coeffs.add((m, n - 2 * m))  # x*m + y*n in (t,y)
    assert multiple == {(p, 2, 2, 0, 1, 0)}
    expected = {(1, 0), (Q(1, 2), 1), (1, 2)} if 3 * (p + 1) <= M else set()
    assert coeffs == expected
    print("Bits", bits, "candidate splits", splits, "compatible first maps", compatible)


def cap_test():
    # Use the actual capped entries, with the change of basis expanded out.
    count = 0
    for A, u, shift in product((Q(10), Q(47, 4), Q(101)),
                               (Q(0), Q(1, 2), Q(449, 450)),
                               (Q(0), Q(1, 400), Q(31, 3200))):
        beta = (1 - u) / (A * A - 18)
        U = [(A * (Q(1, 2) - Q(37, 10) * beta * c),
              A * (-Q(1, 2) + Q(57, 10) * beta * c))
             for c in (-Q(1, 2), Q(1, 2))]
        H = [(A * (Q(3, 4) + shift / 2), A * (Q(1, 4) - shift / 2)), (A, A)]
        v = [(Q(9, 2) / A, Q(5, 2) / A), (12 / A, 8 / A)]
        w = (A - Q(9, 10) / A, A - Q(69, 10) / A)
        z = (90 / A, 90 / A)
        assert max(abs(x) for row in U + H + v + [w, z] for x in row) == A

        def apply(rows, t):
            return tuple(a * t[0] + b * t[1] for a, b in rows)

        assert [apply(H, t) for t in v + [z]] == [
            (4 + shift, 7), (11 + 2 * shift, 20), (90, 180)]
        assert apply(U, w) == (2 + u, 4 - u)
        d1 = sum((x - j)**2 for j, t in enumerate(v, 1) for x in apply(U, t)) / 4
        y = [b - a for a, b in (apply(U, t) for t in v)]
        assert sum(x*x for x in y) / 8 == d1 == Q(9, 10) * beta**2
        count += 1
    print("Expanded cap checks", count, "coefficient 9/10")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    edge_test()
    for b in range(3, 8):
        layouts(b)
    cap_test()
