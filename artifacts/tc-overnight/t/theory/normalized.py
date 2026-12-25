"""Exact small replays for the two normalized classifier notes."""

from fractions import Fraction as F
from itertools import combinations, product


def aligned(*xs):
    assert all(len(x) == len(xs[0]) for x in xs)
    return zip(*xs)


def scale(t, x):
    return tuple(t * a for a in x)


def add(*xs):
    return tuple(sum(col) for col in aligned(*xs))


def sub(x, y):
    return add(x, scale(-1, y))


def dot(x, y):
    return sum(a * b for a, b in aligned(x, y))


def sq(x):
    return dot(x, x)


def mean(xs):
    return scale(F(1, len(xs)), add(*xs))


def centered(xs, ids):
    return sub(mean([xs[i] for i in ids]), mean(xs))


def mv(m, x):
    return tuple(dot(row, x) for row in m)


def transpose(m):
    return tuple(aligned(*m))


def flat(m):
    return tuple(v for row in m for v in row)


def outer(a, b):
    return tuple(x * y for x in a for y in b)


def sign(a):
    return (a > 0) - (a < 0)


def signed_square(a):
    return a * abs(a)


def key(q, x):
    return F(signed_square(dot(q, x)), sq(q) * sq(x))


def order(scores):
    return sorted(range(len(scores)), key=lambda i: (-scores[i], i))


def probabilities(exponents):
    assert all(int(t) == t for t in exponents)
    weights = tuple(F(2) ** int(x) for x in exponents)
    return scale(1 / sum(weights), weights)


def residual(p, label):
    return tuple(a - (i == label) for i, a in enumerate(p))


def check_nonlinear():
    # Four simplex rows in dimension three. Use tau = 6 sqrt(3) log 2.
    signs = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    W = tuple(scale(F(1, 2), r) for r in signs)
    assert all(dot(a, b) == (a == b) - F(1, 4) for a, b in product(W, repeat=2))
    dW = ((1, 2, 0), (-2, 1, 3), (0, 1, 2), (1, 0, 0))
    dU1 = ((1, 2, 3), (1, 0, 0), (0, 1, 0))
    dU2 = ((1, 2, 1), (1, 0, -2), (3, 2, 1))

    def permute(x, first):
        assert first != 0
        return x if first > 0 else (x[0], x[2], x[1])

    def gradients(x, label):
        # Scale both gradient blocks by sqrt(3) to keep all entries rational.
        pre = scale(2, x)
        act = permute(pre, pre[0])
        z = scale(F(1, 2), act)
        assert sq(z) == 3
        p = probabilities(scale(6, mv(W, z)))
        r = residual(p, label)
        head = outer(r, z)

        def tangent(v):
            return sub(v, scale(F(dot(v, z), 3), z))

        dz = tangent(mv(transpose(W), r))
        g2 = outer(dz, act)
        g1 = outer(permute(scale(F(1, 2), dz), pre[0]), x)
        g = head + g1 + g2

        # Direct forward derivative with simultaneous changes in all three matrices.
        da = permute(mv(dU1, x), pre[0])
        delta = add(mv(dU2, act), scale(F(1, 2), da))
        dl = add(mv(dW, z), mv(W, tangent(delta)))
        assert dot(r, dl) == dot(g, flat(dW) + flat(dU1) + flat(dU2))
        return head, g, p, z

    query = [gradients(permute(z, z[0]), y) for y, z in enumerate(signs)]
    qh = mean([a[0] for a in query])
    q = mean([a[1] for a in query])
    assert key(scale(-1, flat(W)), qh) == 1 and sq(q[12:]) == 0
    heads, fulls = [], []
    prompts = subsets = 0
    for axis, eps in product(range(3), product((-1, 1), repeat=3)):
        x = tuple(F((5 if i == axis else 1) * e, 3) for i, e in enumerate(eps))
        rows = [gradients(x, label) for label in range(4)]
        hkeys = [key(qh, head) for head, _, _, _ in rows]
        fkeys = [key(q, g) for _, g, _, _ in rows]
        assert order(rows[0][2]) == order(hkeys) == order(fkeys)
        for i, (head, g, p, z) in enumerate(rows):
            r = residual(p, i)
            s2 = signed_square(-dot(r, mv(W, z))) / (3 * sq(r))
            assert 3 * hkeys[i] == s2
            assert 3 * fkeys[i] == s2 / (1 + F(17, 4) * (1 - abs(s2)))
            heads.append(hkeys[i])
            fulls.append(fkeys[i])
        for k in range(1, 4):
            ids = order(hkeys)[:k]
            p = centered([row[0] for row in rows], ids)
            assert sq(p) == 3 * (F(1, k) - F(1, 4))
            subsets += 1
        prompts += 1
    assert order(heads) == order(fulls)
    print("nonlinear prompts", prompts, "labels", len(heads), "proper top sets", subsets)


def check_linear():
    # In the binary simplex use the unit row contrast and divide gradients by sqrt(2).
    # Use tau = 145 log 2 / sqrt(2). The signed label is +1 or -1.
    def gradients(U, inverse, h, y):
        x = mv(inverse, h)
        z = mv(U, x)
        assert z == h and sq(z) == 1
        p = probabilities((145 * z[0], 0))
        e = p[0] - (y == 1)
        head = scale(e, h)
        dz = sub((e, 0), scale(e * z[0], z))
        return head, head + outer(dz, x), x

    def checked(U, inverse, candidates):
        query = [gradients(U, inverse, (y, 0), y) for y in (1, -1)]
        qh = mean([row[0] for row in query])
        q = mean([row[1] for row in query])
        assert key(qh, (-1, 0)) == 1 and sq(q[2:]) == 0
        head_scores, full_scores = [], []
        for h, y in candidates:
            head, g, x = gradients(U, inverse, h, y)
            s2 = signed_square(y * h[0])
            assert key(qh, head) == s2
            assert key(q, g) == F(s2, 1 + sq(x) * (1 - abs(s2)))
            head_scores.append(key(qh, head))
            full_scores.append(key(q, g))
        return head_scores, full_scores

    points = ((1, 0), (0, 1), (F(4, 5), F(3, 5)), (F(3, 5), F(4, 5)),
              (F(20, 29), F(21, 29)))
    cases = [((a * t, b * u), y)
             for (t, u), a, b, y in product(points, (-1, 1), (-1, 1), (-1, 1))]
    for a, b in ((3, 1), (1, 5), (2, 2)):
        H, G = checked(((F(1, a), 0), (0, F(1, b))), ((a, 0), (0, b)), cases)
        assert order(H) == order(G)
        assert all(sign(H[i] - H[j]) == sign(G[i] - G[j])
                   for i, j in combinations(range(len(G)), 2))
    cases = [((F(4, 5), F(3, 5)), 1), ((F(20, 29), -F(21, 29)), 1)]
    H, G = checked(((1, -1), (0, 1)), ((1, 1), (0, 1)), cases)
    assert G == [F(400, 1147), F(336400, 902203)]
    assert H[0] > H[1] and G[0] < G[1]
    print("linear axial panels", 3, "shear squared scores", *G)


def check_prompt_failure():
    W = tuple(tuple((i == j) - F(1, 3) for j in range(3)) for i in range(3))
    v = scale(F(1, 4), (1, -2, -14))
    a = (2, 1, 0)
    assert dot(v, a) == 0
    l = mv(W, a)
    p = probabilities(sub(l, (l[2],) * 3))
    qh = scale(-1, flat(W))
    q = qh + (0,) * 5
    heads, fulls = [], []
    for i in range(3):
        r = residual(p, i)
        head = outer(r, a)
        w = mv(transpose(W), r)
        dz = sub(w, scale(dot(w, a) / 5, a))
        # Five copies embed the scalar multiplied by sqrt(5) isometrically.
        heads.append(head)
        fulls.append(head + (dot(dz, v),) * 5)
    R = [2 * key(qh, x) for x in heads]
    G = [2 * key(q, x) for x in fulls]
    assert R[1:] == [-F(3, 70), -F(5, 14)] and G[1:] == [-F(3, 70), -F(20, 497)]
    assert order(R) == [0, 1, 2] and order(G) == [0, 2, 1]
    x = centered(fulls, order(R)[:2])
    y = centered(fulls, order(G)[:2])
    assert dot(x, y) / 5 == -F(1, 12) - F(27, 64)
    print("one gate orders", order(R), order(G), "centered dot", dot(x, y) / 5)


def check_shared_prompt():
    # The same prompt as the scalar failure with one shared derivative column.
    W = tuple(tuple((i == j) - F(1, 3) for j in range(3)) for i in range(3))
    x = (2, 1, 0)
    p = probabilities(x)
    r = [residual(p, y) for y in range(3)]
    logits = mv(W, x)
    w = [mv(transpose(W), row) for row in r]
    T = [sub(row, scale(dot(x, row) / 5, x)) for row in w]
    gram = [[dot(u, v) for v in T] for u in T]
    assert all(gram[i][j] == sq(p) - p[i] - p[j] + (i == j)
               - dot(logits, r[i]) * dot(logits, r[j]) / 5
               for i, j in product(range(3), repeat=2))
    assert sq(add(*(scale(a, t) for a, t in aligned(p, T)))) == 0
    assert (gram[1][1], gram[2][2], gram[1][2]) == (F(201, 245), F(36, 49), -F(6, 49))
    A, B, E = 49 * 9 * gram[2][2], 49 * 100 * gram[1][1], 49 * 30 * gram[1][2]
    assert A - B == -3696 and E**2 - A * B == -1270080
    assert 49 * (100 * sq(r[1]) - 9 * sq(r[2])) == 3696

    def polynomial(t):
        return t**2 - (A - B) * t + E**2 - A * B

    assert polynomial(316) < 0 < polynomial(317)
    cap = F(23, 2)
    assert 317 * cap < 3696 < A * cap
    m = scale(F(17, 70), (1, -2, -14))
    assert sq(m) < 12
    b = [dot(m, t) for t in T]
    assert 49 * (9 * b[2]**2 - 100 * b[1]**2) > 3696
    assert dot(p, b) == 0
    assert 49 * (9 * b[2]**2 - 100 * b[1]**2) <= sq(m) * 317
    print("one shared prompt certified at squared bound", cap, "strict failure at 12")


def compressed(ids, a, n, delta):
    outsiders = set(range(len(a))) - set(ids)
    for i, j in product(ids, outsiders):
        if sign(a[i]) < sign(a[j]) or a[i] == a[j] == 0 and i > j:
            return False
    for sigma in (-1, 1):
        ins = [i for i in ids if sign(a[i]) == sigma]
        outs = [i for i in outsiders if sign(a[i]) == sigma]
        if not ins or not outs:
            continue
        # On this grid the smallest nonzero transformed gap is at least 1/4.
        for eps in (0, F(1, 100)):
            def shifted(i):
                return sigma * F(n[i] + delta[i], a[i]**2) + eps * i

            if max(map(shifted, ins)) > min(map(shifted, outs)):
                return False
    return True


def check_order_constraints():
    a = (-1, 0, 1, 1, -2)
    n = (2, 1, 1, 1, 4)
    count = subsets = 0
    seen = set()
    for delta in product(range(3), repeat=len(a)):
        direct = [F(signed_square(t), u + v)
                  for t, u, v in aligned(a, n, delta)]
        for i, j in combinations(range(len(a)), 2):
            # Smaller ID i wins equality.
            if sign(a[i]) != sign(a[j]):
                wins = sign(a[i]) > sign(a[j])
            else:
                wins = sign(a[i]) * (a[i] ** 2 * (n[j] + delta[j])
                                      - a[j] ** 2 * (n[i] + delta[i])) >= 0
            assert wins == (direct[i] >= direct[j])
            count += 1
        for k in range(1, len(a)):
            winners = tuple(sorted(order(direct)[:k]))
            seen.add(winners)
            for ids in combinations(range(len(a)), k):
                assert compressed(ids, a, n, delta) == (ids == winners)
                subsets += 1
    for k in range(1, len(a)):
        for ids in combinations(range(len(a)), k):
            favorable = [0 if (i in ids) == (a[i] > 0) else 2 for i in range(len(a))]
            assert compressed(ids, a, n, favorable) == (ids in seen)
    print("affine pair comparisons", count, "threshold subset comparisons", subsets)


def check_blocks(body, ids, other):
    N, k = len(body), len(ids)
    coeff = F(1, k) - F(1, N)
    beta = F(1, N)
    zero = (0,) * len(body[0])
    u, v, w = zero, zero, zero

    def step(old, term):
        new = add(old, term)
        assert (sq(new) - sq(old) - sq(term))**2 <= 4 * sq(old) * sq(term)
        return new

    for i, x in enumerate(body):
        if i in ids and i not in other:
            v = step(v, x)
        elif i not in ids and i in other:
            w = step(w, x)
        else:
            u = step(u, scale(coeff if i in ids else -beta, x))
    x, y = centered(body, ids), centered(body, other)
    assert add(u, scale(coeff, v), scale(-beta, w)) == x
    assert add(u, scale(-beta, v), scale(coeff, w)) == y


def check_dimension():
    head = [(4, 0), (1, 0), (1, 1), (-4, 0)]
    S = order([key((1, 0), a) for a in head])[:2]
    assert S == [0, 1]

    def test(bodies):
        q = (1, 0) + (0,) * len(bodies[0])
        rows = [a + b for a, b in aligned(head, bodies)]
        full = order([key(q, x) for x in rows])[:2]
        assert full == [0, 2]
        check_blocks(bodies, S, full)
        return key(centered(rows, S), centered(rows, full))

    line = min(test(((i,), (2 * j,), (k,), (0,)))
               for i, j, k in product((-1, 1), repeat=3))
    plane = test(((0, 1), (2, 0), (-1, 0), (0, 0)))
    assert line == F(55**2, 5589)
    assert plane == F(11, 15)**2
    assert line > F(147, 200)**2 > plane
    print("one and two body dimensions signed squares", line, plane)


def check_centered():
    features = [scale(F(1, 5), x)
                for x in ((4, 3, 0, 0), (3, 4, 0, 0), (1, -4, 2, 2), (1, -4, 2, 2))]
    assert all(sq(h) == 1 for h in features)
    probs = [probabilities((5 * h[0], 0)) for h in features]
    heads = [scale(p[0] - 1, h) for p, h in aligned(probs, features)]
    qh = (-1, 0, 0, 0)
    q = qh + (0,) * 2
    assert order([key(qh, h) for h in heads])[0] == 0
    p, r = (centered(heads, [i]) for i in (0, 1))
    assert (sq(p), sq(r), dot(p, r)) == (F(131249, 4681800), F(7883, 173400),
                                          F(18269, 520200))
    assert F(16, 61) > F(1, 25)
    assert F(61032, 100000) ** 2 < F(149, 400) < F(61033, 100000) ** 2
    v, rho = F(17, 15), F(7399, 10000)
    D = F(6, 85) + F(61033, 900000)
    A = 2 - rho * (v + 1 / v)
    margin = 2 * dot(p, r) - rho * (v * sq(p) + sq(r) / v) - (1 - rho**2) * D**2 / A
    assert A > 0 and margin > 0
    print("uniform lower cosine", rho, "positive margin", margin)
    scores = []
    for flip in (-1, 1):
        gradients = []
        for h, prob, head, b in aligned(features, probs, heads,
                                     (F(6, 85), flip * F(2543, 37500),
                                      -F(1, 20), -F(1, 20))):
            w = sub((prob[0] - 1, 0, 0, 0), scale((prob[0] - 1) * h[0], h))
            M = tuple((c * b / sq(w), 0) for c in w)
            assert sq(flat(M)) <= 4
            z = add(h, mv(M, (0, 0)))
            assert z == h
            body = mv(transpose(M), w)
            assert body == (b, 0)
            gradients.append(head + body)
        keys = [key(q, g) for g in gradients]
        assert order(keys)[0] == 1
        scores.append(keys)
        check_blocks([g[4:] for g in gradients], [0], [1])
        x, y = (centered(gradients, [i]) for i in (0, 1))
        k = key(x, y)
        if flip < 0:
            assert k == F(121826580724721643824667, 222483666688852843824667)
            assert rho**2 < k < F(74, 100) ** 2
        else:
            assert k > F(98, 100) ** 2
        print("body sign", flip, "centered signed square", k)
    assert scores[0] == scores[1]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    check_nonlinear()
    check_linear()
    check_prompt_failure()
    check_shared_prompt()
    check_order_constraints()
    check_dimension()
    check_centered()
