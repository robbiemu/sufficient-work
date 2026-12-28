"""Independent, exact finite checks for the six joint budget regimes."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product


def splits_and_messages():
    for p in (2, 4, 8, 16, 32, 64):
        for modes in (1, 3):
            cap = p * (modes + 1)
            atoms = 1 + modes * (p - 1)
            # Enumerate every split with at least two first words after separation.
            candidates = {(a, h, q) for a in range(1, cap + 1)
                          for h in range(2, cap // a + 1)
                          for q in range(1, cap // (a * h) + 1)
                          if a * h >= p and a * q >= atoms}
            if modes == 1:
                assert candidates == {(p, 2, 1), (p // 2, 2, 2)}
                assert not any(q >= 2 and a >= max(2, p - 1)
                               for a, h, q in candidates)
            elif p > 2:
                assert not candidates
            else:
                assert candidates == {(1, 2, 4), (2, 2, 2), (4, 2, 1)}
    print("all splits after target counts, p = 2 through 64 by doubling, both mode counts")

    # One low followed by three highs, all second cells distinct. Count
    # necessary conditions on messages, without assuming decoder feasibility.
    for wide in (False, True):
        totals = []
        for shared in (1, 2, 4):
            cells = product(range(shared), range(4 // shared))
            kept = repeated = exclusive = 0
            for order in permutations(cells):
                mixed = any(a == order[0][0] for a, _ in order[1:])
                if mixed and wide:
                    continue
                for first in product(range(2), repeat=4):
                    only_low = first[0] not in first[1:]
                    if mixed and not only_low:  # mixed U must be injective
                        continue
                    kept += 1
                    exclusive += only_low
                    pairs = {(first[j], order[j][1]) for j in (1, 2, 3)}
                    repeated += len(pairs) < 3
            totals.append((kept, repeated, exclusive))
        small = [(0, 0, 0)] * 2 if wide else [(48, 0, 48), (48, 48, 48)]
        assert totals == small + [(384, 384, 48)]
        print("a = 1, 2, 4   kept / repeated high pair / low-only first label",
              "2c > k" if wide else "2c = k", totals)


delta = Q(1, 10**18)


def mat(*rows):
    return [list(map(Q, row)) for row in rows]


def const(m, n, value=0):
    return [[Q(value)] * n for _ in range(m)]


def eye(n):
    return mat(*([int(i == j) for j in range(n)] for i in range(n)))


def tr(a):
    return [list(row) for row in zip(*a, strict=True)]


def block(*blocks):
    return [sum(row, []) for row in zip(*blocks, strict=True)]


def scale(a, t):
    return [[x * t for x in row] for row in a]


def plus(a, b, t=1):
    return [[x + t * y for x, y in zip(r, s, strict=True)]
            for r, s in zip(a, b, strict=True)]


def mul(a, *blocks):
    for b in blocks:
        assert len(a[0]) == len(b)
        cols = tr(b)
        a = [[sum(x * y for x, y in zip(r, s)) for s in cols] for r in a]
    return a


def sq_norm(a):
    return sum(x * x for row in a for x in row)


def positive(*blocks):
    assert all(x > 0 for b in blocks for row in b for x in row)


def inv(a):
    n = len(a)
    u = block(a, eye(n))
    for j in range(n):
        i = next(i for i in range(j, n) if u[i][j])
        u[i], u[j] = u[j], u[i]
        u[j] = [x / u[j][j] for x in u[j]]
        for i in range(n):
            if i != j:
                u[i] = [x - u[i][j] * y for x, y in zip(u[i], u[j])]
    out = [row[n:] for row in u]
    assert mul(a, out) == eye(n)
    return out


def right(a):
    return mul(tr(a), inv(mul(a, tr(a))))


def above(a, t=0):
    """Certify a symmetric matrix exceeds t times the identity by Schur complements."""
    assert tr(a) == a
    s = plus(a, eye(len(a)), -t)
    while s:
        assert s[0][0] > 0
        s = [[x - row[0] * y / s[0][0] for x, y in zip(row[1:], s[0][1:])]
             for row in s[1:]]


def nodes(n, start):
    return mat(*([x**j for j in range(n)] for x in (start, start + 1)))


def reduced(rows):
    # Last two perpendicular directions, rescaled to largest magnitude one.
    basis = []
    for row in rows:
        x = [row]
        for v in basis:
            x = plus(x, v, -mul(x, tr(v))[0][0] / sq_norm(v))
        basis.append(scale(x, 1 / max(map(abs, x[0]))))
    return basis[-2][0], basis[-1][0]


def group(b, c, r, t, d, v, g):
    """Use the source, the one-word approach and its endpoint separately."""
    k = len(r) + len(t)
    assert sq_norm(mul(tr(b), c)) == sq_norm(mul(r, tr(t))) == 0
    f, a, z = mul(b, d), mul(b, r), mul(c, t)
    y = plus(a, z, delta)
    above(mul(tr(block(b, c)), block(b, c)))
    above(mul(r + t, tr(r + t)))
    above(mul(r, plus(mul(tr(a), a), eye(len(a[0])), -delta**2 * sq_norm(z)), tr(r)))

    width, s = len(r), len(t)
    eta = Q(1, 10**4)
    e = mul(block(eye(width), const(width, s, -1)) + block(const(s, width), eye(s)),
            block(eye(width), const(width, s)) + block(const(s, width, Q(1, 10**5)), eye(s)))
    x = mul(block(b, scale(c, eta)), inv(e))
    d0 = d + const(s, len(d[0]))
    priv = mul(e, d0)
    sec = mul(e, r + scale(t, delta / eta))
    positive(x, priv, sec)
    assert mul(x, priv) == f and mul(x, sec) == y

    gv = mul(g, v)
    assert len(gv) == k and gv[:width] == d
    for eps in (Q(0), Q(1, 7)):
        u = mul(block(b, scale(c, eps)), g)
        w = mul(inv(g), r + scale(t, delta / eps if eps else 0))
        assert mul(u, v) == plus(f, mul(c, gv[width:]), eps)
        assert mul(u, w) == (y if eps else a)
    return f, a, z, y


def separations(groups, modes):
    draws = [(0, 1)] + [(1, lam) for lam in modes]
    nominal = [scale(groups[i][1], lam) for i, lam in draws]
    cost = delta**2 * sum(lam**2 * sq_norm(groups[i][2]) for i, lam in draws)
    assert min(sq_norm(plus(x, y, -1)) for x, y in combinations(nominal, 2)) > 16 * cost
    return cost


def balanced(n, gamma):
    # A vector perpendicular to all four Vandermonde columns in dimension five.
    outside = scale(mat([24, -50, 35, -10, 1]), Q(1, 50))
    basis = nodes(5, 1) + nodes(5, 3)
    u = tr(basis)
    left = tr(right(basis))
    assert sq_norm(mul(basis, tr(outside))) == 0
    v = nodes(4, 1) + nodes(4, 3)
    w = nodes(n, 1) + nodes(n, 3)
    row_cost = col_cost = 0
    gram = const(n, n)
    groups = []
    modes = (1,) if n == 5 else (1, 3, 5)
    for start in (0, 2):
        col = basis[start:] + basis[:start]
        rows = w[start:] + w[:start]
        d = v[start:start + 2]
        x, y = reduced(col)
        c = tr([x] + plus([y], outside, gamma))
        r = rows[:2]
        t = outside + [x] if n == 5 else list(reduced(rows))
        change = eye(4)[start:] + eye(4)[:start]
        g = group(tr(col[:2]), c, r, t, d, v, change)
        groups.append(g)
        f, a, z, target = g
        assert mul(u, left, f) == f
        for lam in ((1,) if start == 0 else modes):
            pred = mul(u, left, scale(target, lam))
            col_cost += sq_norm(plus(pred, target, -lam))
        if n == 5:
            ui = mul(target, right(w))
            vi = mul(w, right(r), d)
            assert mul(ui, vi) == f
            row_cost += sq_norm(plus(mul(ui, w), target, -1))
            gram = plus(gram, mul(tr(target), target))
    rank_cost = separations(groups, modes)
    assert 0 < col_cost <= rank_cost
    if n == 5:
        assert sq_norm(mul(w, gram, tr(outside))) == 0
        val = mul(outside, gram, tr(outside))[0][0] / sq_norm(outside)
        above(mul(w, plus(gram, eye(n), -val), tr(w)))
        assert 0 < row_cost < rank_cost
        assert col_cost == gamma**2 * row_cost
        print("m n k = 5 5 4   gamma", gamma, "  Bcol / Brow", col_cost / row_cost)
    else:
        assert col_cost < 2 * delta**2 * sq_norm(groups[1][2])
        print("m n k = 5 4 4   Bcol strictly below the repeated-pair bound")


def rank_cut(n):
    # r = 2, s = 1. The same example activates two different rank exclusions.
    v = nodes(3, 1) + [[Q(1), Q(3), Q(9)]]
    groups = []
    for i, tail in enumerate(([2, -3, 1], [12, -7, 1])):
        b = tr(nodes(4, 1 + 2 * i))
        c = tr(mat(tail + [0]))
        r = nodes(n, 1 + 2 * i)
        t = mat(tail + [0] * (n - 3))
        g = [eye(3)[j] for j in (0, 1 + i, 2 - i)]
        groups.append(group(b, c, r, t, [v[0], v[1 + i]], v, g))
    cost = separations(groups, (1,) if n == 4 else (1, 3, 5))
    a, h = (g[1] for g in groups)
    above(plus(mul(a, tr(a)), mul(h, tr(h))), 16 * cost)
    if n == 4:
        above(plus(mul(tr(a), a), mul(tr(h), h)), 16 * cost)
    else:
        # Smallest high mode difference is 2. Restrict to its two-dimensional row space.
        r = nodes(3, 3)
        above(mul(r, plus(scale(mul(tr(h), h), 4), eye(3), -16 * cost), tr(r)))
    print("m n k = 4", n, "3   strict nominal rank exclusions")


def open_cut():
    v = mat([1, 1], [1, 2], [0, 0])
    groups = []
    for i, tail in enumerate(([2, -3, 1], [12, -7, 1])):
        b = tr(nodes(4, 1 + 2 * i))
        c = scale(tr(mat(tail + [0])), 128 if i == 0 else 1)
        r = nodes(3, 1 + 2 * i)
        t = mat(tail)
        d = [v[i], v[i]]
        g = [eye(3)[i], [Q(1 - i), Q(i), Q(1)], eye(3)[1 - i]]
        groups.append(group(b, c, r, t, d, v, g))
    rank_cost = separations(groups, (1, 3, 5))
    f0, a0, z0, y0 = groups[0]
    f, a, z, y = groups[1]
    above(plus(mul(a0, tr(a0)), mul(a, tr(a))), 16 * rank_cost)
    high = 35 * delta**2 * sq_norm(z)
    assert delta**2 * sq_norm(z0) > high
    assert mul(y0, right(nodes(3, 1)), [v[0], v[0]]) == f0
    r, t = nodes(3, 3), mat([12, -7, 1])
    h = tr([tr(f)[0]])
    p = scale(mul(h, tr(h)), 1 / sq_norm(h))
    gram = mul(tr(y), plus(scale(eye(4), 35), p, -27), y)
    assert mul(gram, tr(t)) == scale(tr(t), high)
    assert sq_norm(mul(p, y, tr(t))) == 0
    above(mul(r, plus(gram, eye(3), -high), tr(r)))
    assert sq_norm(h) and mul(h, [v[1]]) == f
    print("m n k = 4 3 3   low norm squared", sq_norm(z0), "  35 * high norm squared", high / delta**2)
    for eps in (delta / 2, delta / 4):
        private = scale(mul(right(t), [v[1]]), 1 / eps)
        cost = 0
        for lam in (1, 3, 5):
            shared = plus(scale(a, lam), mul(h, t), eps)
            assert mul(shared, private) == f
            cost += sq_norm(plus(shared, y, -lam))
        assert cost - high == 3 * eps**2 * sq_norm(mul(h, t)) > 0
        print("eps / delta", eps / delta, "  excess sum / delta^2", (cost - high) / delta**2)


def lift(equal):
    # The projection vector has four nonzero entries. The two row spaces
    # either agree or sum to dimension four, strictly above k = 3.
    first = [scale(mat([1, 1, 1, 1]), Q(1, 4)), scale(mat([1, -1, 0, 0]), Q(1, 1000))]
    other = [scale(mat([1, 2, 3, 4]), Q(1, 10)), scale(mat([0, 0, 1, -1]), Q(1, 1000))]
    basis = first[0] + first[1]
    if not equal:
        basis += other[0] + other[1]
    above(mul(basis, tr(basis)))
    e = plus(eye(3), const(3, 3, Q(1, 30)))
    g, c, z = tr(mat([1, 1, 1])), tr(mat([-1, 1, 0])), tr(mat([1, 1, 2]))
    base = block(g, plus(scale(g, 2), c), z)
    t, w, j = mat([4, 3, 0]), mat([Q(-3, 5), Q(4, 5), 0]), mat([0, 0, 1])
    low = plus(t, w, -2 * delta) + scale(w, delta) + j
    change = mat([1, 2, 0], [1, 3, 0], [0, 0, 1])
    eps = Q(1, 17)
    high_draws = 0
    upgrade = set()
    cost = 0
    for index, (alpha, beta) in enumerate((first, first if equal else other)):
        def word(row):
            out = mul(tr([row]), alpha)
            out[2] = beta[0]
            assert mul(out, const(4, 1, 1)) == tr([row])
            return out

        old, new = word([1 + index, 0, 0]), word(tr(change)[index])
        extra = word(eye(3)[index])
        upgrade.update(tuple(map(tuple, u)) for u in (old, extra))
        assert mul(change, extra) == new
        positive(mul(base, inv(e)), mul(e, old), mul(e, new), mul(e, low))
        target = mul(base, old)
        approach = block(g, scale(c, eps), z)
        assert mul(approach, t + scale(w, delta / eps) + j) == mul(base, low)
        assert mul(approach, new) == plus(target, mul(c, alpha), eps * (1 + 2 * index))
        end = block(g, scale(c, 0), z)
        assert mul(end, new) == target
        cost += sq_norm(plus(mul(base, low), mul(end, t + const(1, 3) + j), -1))
        for i, lam in product((1, 2, 3), (1, 3, 5)):
            x = tr(mat([1, 1 + Q(i, 16), 1]))
            high = block(x, tr(mat([1, 2, 1])), plus(x, tr(j)))
            positive(mul(high, inv(e)), scale(e, lam))
            assert mul(high, change, extra) == mul(high, new)
            assert mul(high, change, scale(inv(change), lam)) == scale(high, lam)
            high_draws += 1
    assert high_draws == 18 and cost == 4 * delta**2 and len(upgrade) == 3
    print("lift m n k = 3 3 3   d =", len(basis), "  N = 20   endpoint / delta^2", cost / (20 * delta**2))


if __name__ == "__main__":
    splits_and_messages()
    rank_cut(4)
    rank_cut(3)
    for gamma in (2, 1, Q(1, 2)):
        balanced(5, gamma)
    balanced(4, Q(1, 100))
    open_cut()
    lift(True)
    lift(False)
