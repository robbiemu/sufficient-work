"""Exact small checks for normalized-query.md. Uses normalized.py and normalized_ratio.py."""

from fractions import Fraction as F
from itertools import product
from math import isqrt

from normalized import add, centered, dot, key, mv, order, probabilities, residual
from normalized import scale, signed_square, sq, sub
from normalized_ratio import poly, positive_signs, universal_pair


def cutoff_bounds(Q, n, a, E, T):
    def extreme(sign):
        points = set(product((F(0), E), (F(0), T)))
        if a:
            for u in (F(0), E):
                x = sign * u * n / a
                if 0 <= x <= T:
                    points.add((u, x))
            for x in (F(0), T):
                u = sign * x * Q / a
                if 0 <= u <= E:
                    points.add((u, x))
        values = [signed_square(a + sign * u * x) / ((Q + u*u) * (n + x*x))
                  for u, x in points]
        return min(values) if sign < 0 else max(values)

    return extreme(-1), extreme(1)


def check_query_and_cutoff():
    W = tuple(tuple((i == j) - F(1, 3) for j in range(3)) for i in range(3))
    # The true common unit feature is x / sqrt(2).
    x = (1, -1, 0)
    p = probabilities(mv(W, x))
    r = [residual(p, y) for y in range(3)]
    t = []
    for row in r:
        wh = mv(W, row)
        t.append(sub(wh, scale(dot(wh, x) / 2, x)))
    w = scale(F(1, 7), add(scale(5, r[0]), scale(2, r[1])))
    Q = sq(w)
    assert Q == F(6, 49) and t == [w, w, scale(-F(5, 2), w)]
    assert [sq(x) for x in r[:2]] == [F(14, 49), F(56, 49)]
    assert [dot(w, row) for row in r] == [Q, Q, -F(15, 49)]
    caps = (F(1), F(1), F(5, 2))
    bounds = [cutoff_bounds(F(1), sq(row) / Q, dot(w, row) / Q, F(1, 2), cap)
              for row, cap in zip(r, caps)]
    assert bounds[:2] == [(F(3, 50), F(27, 50)), (F(3, 155), F(27, 155))]
    assert bounds[2][1] < 0
    for m in range(6):
        offered = [0, 1, 2] + [0, 2] * m
        decided = sum(bounds[i][0] > F(1, 25) or bounds[i][1] <= F(1, 25)
                      for i in offered)
        assert decided == 2*m + 2
    # A shared unit column w / sqrt(Q) maps each tangent into one gate.
    # Isometrically embed that scalar along w / sqrt(Q) to keep rational entries.
    # The common head map r -> r h^T is isometric, so use r directly.
    reaches = [set() for _ in r]
    outcomes = {}
    for cv, polarity in product((F(1, 2), F(1), F(101, 100)), (-1, 1)):
        q = w + scale(polarity * cv, w)
        g = [row + scale(dot(w, v) / Q, w) for row, v in zip(r, t)]
        keys = [key(q, v) for v in g]
        if cv == F(1, 2):
            for i, k in enumerate(keys):
                assert bounds[i][0] <= k <= bounds[i][1]
                reaches[i].add(k)
        expected = 1 + polarity * cv
        assert (keys[0] > keys[1]) == (expected > 0)
        assert (keys[0] == keys[1]) == (expected == 0)
        chosen = order(keys[:2])[:1]
        cosine = key(centered(g[:2], [0]), centered(g[:2], chosen))
        assert cosine == (1 if expected >= 0 else -1)
        if polarity < 0:
            outcomes[cv] = cosine
    assert all(reaches[i] == set(bounds[i]) for i in (0, 1))
    print("strict cutoff squared endpoints", *(str(y) for pair in bounds[:2] for y in pair))
    print("centered cosine with first ID winning ties", *outcomes.values())

    # Three prompts with different gate directions. Rebuild their two totals
    # using the query coordinate and the Gram of the remaining contributions.
    dirs = [(-1, 0), (0, 1), (F(3, 5), F(4, 5))]
    rows = [row + scale(a, w) + scale(b, w) for a, b in dirs for row in r[:2]]
    q = w + scale(2, w) + (0, 0, 0)
    S = order([key(w, row[:3]) for row in rows])[:2]
    G = order([key(q, row) for row in rows])[:2]
    assert S != G
    coeff = [tuple(F(i in chosen, 2) - F(1, 6) for i in range(6)) for chosen in (S, G)]
    sums = [centered(rows, k) for k in (S, G)]
    beta = [sum(c[i] * dirs[i // 2][0] for i in range(6)) for c in coeff]
    tail = [F(0), F(0)]
    gram = [[F(0), F(0)], [F(0), F(0)]]
    for j, (_, b) in enumerate(dirs):
        term = [b * (c[2*j] + c[2*j+1]) for c in coeff]
        for i, l in product(range(2), repeat=2):
            gram[i][l] += Q * (term[i]*term[l] + term[i]*tail[l] + tail[i]*term[l])
        tail = add(tail, term)
    for i, l in product(range(2), repeat=2):
        visible = dot(sums[i][:3], sums[l][:3])
        assert dot(sums[i], sums[l]) == visible + Q * beta[i] * beta[l] + gram[i][l]
    print("three-prompt centered Gram reconstructed", S, G)


def rational_root(x):
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    root = F(a, b)
    return root if root**2 == x else None


def sign_test(Z, E2, U, V, L, B, strict):
    def ok(x):
        return x > 0 if strict else x >= 0

    if V == 0:
        return ok(Z) and ok(Z**2 - E2 * U)
    P = 2 * V * Z**2 - E2 * (U * V + L * B)
    return ok(Z) and ok(P) and ok(P**2 - E2**2 * (U * V - L**2) * (U * V - B**2))


def check_ratios():
    # Prescribe two tangent columns and a ratio. Reconstruct the maximizing
    # rank-one image whenever the root needed for the ball section is rational.
    vec = ((0, 0), (1, 0), (-1, 0), (0, 1), (1, 1), (1, -1))
    norms = (F(1), F(8, 5), F(2))
    ratios = (F(1, 2), F(1), F(3, 2), F(2))
    found = flat = signs = 0
    for x, y, n, m, s in product(vec, vec, norms, norms, ratios):
        u = sub(x, scale(s, y))
        v = add(x, scale(s, y))
        U, V, L = sq(u), sq(v), dot(u, v)
        g = s*s*m - n
        B = 2*g - L
        if U*V < B**2:
            continue
        if V == 0:
            assert g == 0
            w = u
            J = U
            flat += 1
        else:
            rad = (U*V - L**2) * (U*V - B**2)
            root = rational_root(rad)
            if root is None:
                continue
            J = (U*V + L*B + root) / (2*V)
            w = add(scale(F(1, 2), u), scale(B / (2*V), v))
            if U*V > L**2:
                tilt = root / (2 * (U*V - L**2))
                w = add(w, scale(tilt, sub(u, scale(L / V, v))))
        assert dot(w, u) == J and sq(w) <= J and dot(w, v) == g
        # The maximizing contraction has Gram ww^T / J, or zero at J = 0.
        dx = dot(w, x)**2 / J if J else 0
        dy = dot(w, y)**2 / J if J else 0
        assert n + dx == s*s*(m + dy)
        if (x, y, n, m, s) == ((1, 0), (0, 1), 1, F(8, 5), 1):
            assert w == (F(6, 5), -F(3, 5)) and J == F(9, 5)
        for Z, E2, strict in product((-1, 0, F(3, 5), 1), (0, F(1, 5), 1), (True, False)):
            direct = (Z > 0 and Z**2 > E2 * J) if strict else (Z >= 0 and Z**2 >= E2 * J)
            assert direct == sign_test(Z, E2, U, V, L, B, strict)
            signs += 1
        found += 1
    assert flat and found > 0
    print("rational support witnesses", found, "zero V", flat, "polynomial signs", signs)


def check_solver():
    # The positive roots of these polynomials include a double root at 1
    # and an irrational root at sqrt(2). A zero at the excluded origin is harmless.
    signs = set(positive_signs((poly(1, -2, 1), poly(0, 1), poly(0), poly(-2, 0, 1))))
    assert signs == {(1, 1, 0, -1), (0, 1, 0, -1), (1, 1, 0, 0), (1, 1, 0, 1)}
    assert set(positive_signs((poly(0, -1), poly(0), poly(2)))) == {(-1, 0, 1)}

    cases = []

    def add_case(data, strict, weak):
        cases.append((data, strict, weak))

    # The shared-input example has its sharp threshold at c_v c = 1.
    Q = F(6, 49)
    for cv in (F(0), F(1, 2), F(99, 100), F(1), F(101, 100)):
        add_case((F(14, 49), F(56, 49), Q, Q, Q, Q, Q, cv**2 * Q), cv < 1, cv <= 1)

    # Opposite tangents force s = 1, V = 0. Compare 1 against 2E.
    for E in (F(1, 3), F(1, 2), F(2, 3)):
        add_case((1, 1, F(1, 2), -F(1, 2), 1, 1, -1, E**2), 2 * E < 1, 2 * E <= 1)

    # Zero tangents force a single norm ratio, possibly irrational.
    add_case((2, 1, 1, 1, 0, 0, 0, 3), False, False)
    add_case((2, 1, 2, 1, 0, 0, 0, 3), True, True)
    add_case((4, 1, 2, 1, 0, 0, 0, 3), False, True)
    # Orthogonal columns. E = 1/5 passes even the independent bounds.
    # E = 1/2 fails at s = 1 with the explicit w = (6/5,-3/5) above.
    for E in (F(1, 5), F(1, 2)):
        add_case((1, F(8, 5), F(3, 5), 0, 1, 1, 0, E**2), E < F(1, 2), E < F(1, 2))

    # The radius test in normalized-order.md uses a radial validation gradient.
    for cap in (F(23, 2), F(12)):
        add_case((F(6, 7), F(8, 7), -3, -10,
                  cap * F(201, 245), cap * F(36, 49), -cap * F(6, 49), 0),
                 cap < 12, cap < 12)
    for args, strict, weak in cases:
        assert universal_pair(*args, strict=True) == strict
        assert universal_pair(*args, strict=False) == weak
    print("end-to-end rational pair tests", 2 * len(cases))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    check_query_and_cutoff()
    check_ratios()
    check_solver()
