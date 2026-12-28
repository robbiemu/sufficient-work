"""Independent small rational checks for the omission review and boundaries."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, floor


RISKS = (Q(0), Q(1, 20), Q(2, 3), Q(1))
APPROVALS = (Q(0), Q(1, 40), Q(1, 20), Q(1, 8), Q(2, 3), Q(1))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def key(q, row):
    a = dot(q, row)
    return Q(a * abs(a), dot(row, row))


def passes(x, y, z):
    return min(x, y, z) > 0 and 25 * z * z >= 16 * x * y


def panel(q, rows, k=1, visible=1):
    def select(keys):
        order = sorted(range(len(rows)), key=lambda i: (-keys[i], i))
        return frozenset(order[:k])

    def contrast(chosen):
        # Sum of all winner-minus-loser differences equals n times the update.
        rest = set(range(len(rows))) - chosen
        return tuple(sum(col[i] - col[j] for i in chosen for j in rest)
                     for col in zip(*rows, strict=True))

    head = [key(q[:visible], g[:visible]) for g in rows]
    full = [key(q, g) for g in rows]
    s, f = select(head), select(full)
    x, y = contrast(s), contrast(f)
    return s, f, (dot(x, x), dot(y, y), dot(x, y)), head, full


def minimal(sets):
    return {d for d in sets if not any(e < d for e in sets)}


def uniform(side, count):
    chance = Q(1, comb(len(side), count))
    return [(frozenset(ids), chance) for ids in combinations(side, count)]


def check_sampling(n, side, misses):
    m = len(side)
    for a, p in product(RISKS, APPROVALS):
        mean = m * (1 - min(1, a / p)) if p else Q(0)
        lo = floor(mean)
        law = []
        for count, w in [(lo, 1 - mean + lo), (lo + 1, mean - lo)]:
            if w and p:
                law.extend((s, p * w * v) for s, v in uniform(side, count))
        assert sum(w for _, w in law) == p
        for bad in misses:
            assert sum(w for s, w in law if s.isdisjoint(bad)) <= a
        for i in side:
            assert sum(w for s, w in law if i not in s) == min(p, a)
        saved = sum((n - len(s)) * w for s, w in law)
        assert saved == min(n * p, a * m + (n - m) * p)
        for b in range(m + 1):
            assert all(len(s) <= b for s, _ in law) == ((m - b) * p <= a * m)


def gap(q, heads, grid):
    n = len(heads)
    positive = frozenset(i for i, h in enumerate(heads) if h > 0)
    negative = frozenset(range(n)) - positive
    k = len(positive)
    side = positive if 2 * k <= n else negative
    bad, misses = set(), set()
    for factors in product(grid, repeat=n):
        rows = [(h, abs(h) * j) for h, j in zip(heads, factors, strict=True)]
        s, f, gram, _, keys = panel(q, rows, k)
        assert s == positive
        if not any(factors):
            assert s == f and passes(*gram)
            assert min(keys[i] for i in s) >= 1
            assert max(keys[i] for i in negative) <= -1
        if not passes(*gram):
            bad.add(frozenset(i for i, j in enumerate(factors) if j))
            sign = 1 if side == positive else -1
            violations = frozenset(i for i in side if sign * keys[i] < 1)
            assert violations
            misses.add(violations)
    pairs = {frozenset((i, j)) for i in positive for j in negative}
    assert minimal(bad) == pairs
    check_sampling(n, side, misses)
    print("gap", n, k, "draws", len(grid)**n, "minimal pairs", len(pairs),
          "distinct test failures", len(misses))


def boundaries():
    # At threshold B=1, the positive visible dot reaches equality then crosses.
    q = (1, 0, 1)
    assert key(q, (1, 2, 2)) == 1 < key(q, (1, 2, 3))
    rows = [(1, 0, 0), (1, 2, 2)]
    assert passes(*panel(q, rows, visible=2)[2])
    assert not passes(*panel(q, rows[::-1], visible=2)[2])
    for t in (-10**6, 0, 10**6):
        assert key(q, (0, 1, t)) < 1
        assert key(q, (0, 1, t)) > -1
        assert passes(*panel((1, 0), [(1, t), (-1, -t)])[2])
    assert not passes(*panel((1, 1), [(1, 0), (1, 0)])[2])
    assert passes(1, 25, 4)
    print("endpoint priority, zero visible dot, B=0, undefined and equality passed")


def cones():
    q = (1, 0, Q(1, 8), 0)
    base = [(1, 0, -1, 6), (1, 1, 1, 6)]
    expected = {
        (6, 0): (122, 53, 65), (-6, 0): (50, 125, 65),
        (0, -6): (158, 161, 137), (0, 6): (14, 17, -7),
    }
    for u, target in expected.items():
        s, f, gram, _, keys = panel(q, base + [(-1, 0) + u], visible=2)
        assert s == {0} and f == {1} and keys[2] < 0
        assert gram == target and passes(*gram) == (u != (0, 6))
        if u[0] == 0:
            assert keys[2] == Q(-1, 37)
    for u in (-7, 7):
        g = [row[:-1] for row in base] + [(-1, 0, u)]
        gram = panel(q[:-1], g, visible=2)[2]
        assert gram == (63 + 6 * u, 66 - 6 * u, 42) and passes(*gram)
    assert not passes(63, 66, 42)
    print("pinned axial misses and one-dimensional spurious ball failure passed")

    # The two-dimensional cap first admits row 2 at a strictly positive y.
    q = (1, 0, Q(17, 50))
    g1, g3 = (1, Q(-1, 3), 1), (Q(-67, 15), Q(-5, 3), 1)
    h = Q(71, 30)
    y, z = Q(400, 40001), Q(39999, 40001)
    assert y * y + z * z == 1
    assert key(q, g3) < 0 < h * h / (h * h + 1) < key(q, g1)
    assert key(q, g1) < (h + q[2] * y)**2 / (h * h + 1)
    c, d = Q(1981, 100), Q(1581, 100)
    assert -4 * c + 16 < 0 and 25 * d**2 > 16 * (c**2 - 4)
    for x, b in [(1, 0), (0, 1), (Q(3, 5), Q(4, 5)), (Q(-4, 5), Q(3, 5))]:
        s, f, gram, _, _ = panel(q, [g1, (h, x, b), g3])
        assert s == {0} and passes(*gram)
        if b:
            assert f == {1}
            assert gram == (c - 2*b - 2*x, 4*(c - 2*b + 2*x), 2*(d + 2*b))
    # In a free third dimension the former ball point becomes a real failure.
    rows = [g1 + (0,), (h, 0, y, z), g3 + (0,)]
    s, f, gram, _, _ = panel(q + (0,), rows)
    assert s == {0} and f == {1} and not passes(*gram)
    assert gram == (c - 2*y, 4*(c - 2*y), 2*(d + 2*y))
    print("rank two, planar guarantee, lifted failure cosine", (d + 2*y)/(c - 2*y))


def strict_orders():
    total = swaps = singles = 0
    positions = [0, 0, 0]
    q = (4, 0, 1)
    for n in range(2, 9):
        for k in range(1, n // 2 + 1):
            for r in range(min(k, n-k-1) + 1):
                scale, big = 20 * n, 50 * n
                rows = [(scale, 2*i, 0 if i <= k else scale//4)
                        if i <= k+r else (-scale*big, 2*i*big, 5*scale*big if i == n else 0)
                        for i in range(1, n+1)]
                s, f, gram, head, keys = panel(q, rows, k, 2)
                assert len(set(head)) == len(set(keys)) == n
                assert s == set(range(k)) and len(f-s) == r and passes(*gram)
                assert min(keys[i] for i in s) > 9 and sorted(keys, reverse=True)[k] > 0
                lower = Q(k*(n-k-r)*(big+1), n)
                assert (5*r)**2 < Q(9, 25) * lower**2
                negq = tuple(-a for a in q)
                t, g, mirrored, _, _ = panel(negq, rows[::-1], n-k, 2)
                assert len(g-t) == r and mirrored == gram
                for i in s:
                    alt = rows.copy()
                    length = 100*n*n*big*scale
                    alt[i] = rows[i][:2] + (-length,)
                    assert not passes(*panel(q, alt, k, 2)[2])
                    assert not passes(*panel(negq, alt[::-1], n-k, 2)[2])
                    singles += 2
                    for j in range(k, n):
                        alt[i] = rows[i][:2] + (-length,)
                        alt[j] = rows[j][:2] + (length,)
                        before = panel(q, alt, k, 2)[1]
                        count = len(before & {i, j})
                        assert i not in before or j in before
                        if count == 0:
                            alt[i] = rows[i][:2] + (-2*length,)
                        if count == 2:
                            alt[j] = rows[j][:2] + (2*length,)
                        _, after, failed, _, _ = panel(q, alt, k, 2)
                        assert before == after and not passes(*failed)
                        assert not passes(*panel(negq, alt[::-1], n-k, 2)[2])
                        positions[count] += 1
                        positions[2-count] += 1
                        alt[j] = rows[j]
                total += 2
                swaps += 2 * (r > 0)
    print("strict panels including complements", total, "with swaps", swaps,
          "singletons witnessed", singles)
    assert min(positions) > 0
    print("cross-pair failures with zero, one or two changed winners", positions)


def omission_law(k, ell, t, a, p):
    z = min(Q(1), a / p)
    budget = z * comb(ell, t)
    j = max(i for i in range(ell+1) if comb(i, t) <= budget)
    h = j + (budget - comb(j, t)) / comb(j, t-1)
    x = k*z
    cuts = sorted({0, 1, 1 - x % 1, h % 1})
    law = {}
    for left, right in zip(cuts, cuts[1:]):
        v = Q(left + right, 2)
        first = uniform(range(k), floor(x + v))
        second = uniform(range(k, k+ell), floor(h + 1 - v))
        for (ids, u), (other, w) in product(first, second):
            o = ids | other
            law[o] = law.get(o, 0) + p * (right-left) * u * w
    assert sum(law.values()) == p
    assert sum(len(o) * w for o, w in law.items()) == p * (x + h)
    for b in range(k+ell+1):
        assert all(k+ell-len(o) <= b for o in law) == (x+h >= k+ell-b)
    return law


def residual(k, ell, t):
    n, scale = k+ell, 60
    heads = [scale] * n
    heads[k-t] *= 50*n
    initial = [15] * (k-t) + [0] * (n-k+t)
    bad = set()
    for hidden in product((-10**8, 0, 15, 32), repeat=n):
        rows = list(zip(heads, hidden, strict=True))
        if not passes(*panel((4, 1), rows, k)[2]):
            bad.add(frozenset(i for i in range(n) if hidden[i] != initial[i]))
    forced = {frozenset([i]) for i in range(k)}
    other = {frozenset(c) for c in combinations(range(k, n), t)}
    assert minimal(bad) == forced | other
    for a, p in product(RISKS, APPROVALS[1:]):
        law = omission_law(k, ell, t, a, p)
        assert all(sum(w for o, w in law.items() if d <= o) <= a for d in bad)
    law = omission_law(k, ell, t, Q(1, 20), Q(1))
    paid = n - sum(len(o) * w for o, w in law.items())
    if (n, k, t) == (5, 2, 2):
        assert Q(19, 20) * (k + Q(ell, t)) == Q(133, 40) < paid == Q(15, 4)
    print("residual n k t", n, k, t, "draws", 4**n,
          "minimal supports", len(forced | other), "paid at 1/20", paid)


if __name__ == "__main__":
    assert __debug__
    boundaries()
    cones()
    for query, visible in [
        ((1, 1), (-7, 5, -2, 11, -3)),
        ((1, 1), (7, -5, 2, -11, 3)),
        ((4, 1), (5, -2, 7, -3)),
    ]:
        gap(query, visible, (-64, -1, 0, 1, 64))
    gap((1, 1), (2, -3, 4, -5, 6, -7), (-64, 0, 64))
    strict_orders()
    residual(2, 3, 2)
    residual(3, 3, 2)
    residual(3, 3, 3)
