"""Independent rational boundary checks for the normalized classifier notes."""

from fractions import Fraction as Q
from itertools import combinations, product


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def times(a, v):
    return tuple(a * x for x in v)


def combine(*rows):
    return tuple(map(sum, zip(*rows, strict=True)))


def signed_square(t):
    return t * abs(t)


def cosine_key(u, v):
    return Q(signed_square(dot(u, v)), dot(u, u) * dot(v, v))


def contrast(rows, ids):
    return combine(*(times(Q(i in ids, len(ids)) - Q(1, len(rows)), row)
                     for i, row in enumerate(rows)))


def classes(keys):
    levels = sorted(set(keys), reverse=True)
    return [levels.index(x) for x in keys]


def derivatives(W, h, label, log_scale, gain):
    # At z = m h and J = m gain I differentiate each normalized logit.
    assert dot(h, h) == 1
    logits = [dot(row, h) for row in W]
    powers = [log_scale * (t - min(logits)) for t in logits]
    assert all(int(t) == t for t in powers)
    masses = [Q(2)**int(t) for t in powers]
    r = [t / sum(masses) - (i == label) for i, t in enumerate(masses)]
    head = tuple(t * a for t in r for a in h)
    body = tuple(gain * sum(r[i] * (row[j] - h[j] * logits[i])
                            for i, row in enumerate(W)) for j in range(len(h)))
    return head + body, masses, Q(signed_square(-dot(r, logits)), dot(r, r))


def orders():
    W = [(1, 0, 0, 0), times(Q(1, 2), (-1, 1, 1, 1)),
         times(Q(1, 2), (-1, -1, -1, -1))]
    scale = Q(2, 3)
    q = combine(*(derivatives(W, h, i, 10, scale)[0] for i, h in enumerate(W)))
    assert q[12:] == (0,) * 4
    assert cosine_key(q[:12], times(-1, sum(W, ()))) == 1
    points = set(W + [times(-1, h) for h in W])
    for base in [(1, 2, 2, 4), (4, 3, 0, 0)]:
        for signs in product((-1, 1), repeat=4):
            points.add(tuple(Q(t * s, 5) for t, s in zip(base, signs, strict=True)))
    R, F = [], []
    for h in sorted(points):
        for y in range(3):
            g, masses, numerator = derivatives(W, h, y, 10, scale)
            R.append(cosine_key(q[:12], g[:12]))
            F.append(cosine_key(q, g))
            s2 = numerator * Q(2, 3)
            assert 2 * R[-1] == s2
            assert 2 * F[-1] == s2 / (1 + Q(2, 3) * (1 - abs(s2)))
        assert classes(R[-3:]) == classes(masses)
    assert classes(R) == classes(F)

    # Rectangular U = [I | 0] has a silent fifth input coordinate.
    h = times(Q(1, 5), (4, 3, 0, 0))
    g, _, _ = derivatives(W, h, 0, 10, 1)
    def full_at(t):
        return g[:12] + tuple(u * v for u in g[12:] for v in h + (t,))
    query = q[:12] + (0,) * 20
    assert 0 < cosine_key(query, full_at(1)) < cosine_key(query, full_at(0))
    print("Three classes, common gain, exact weak order", len(R), "rows")
    print("Rectangular linear map breaks a head tie")


def displaced_validation():
    W = [(1, 0), (-1, 0)]
    def g(x, y, label):
        return derivatives(W, times(Q(1, 5), (x, y)), label, Q(5, 2), 1)[0]
    # Both validation answers are correct. Only the first prototype moved.
    q = times(Q(1, 2), combine(g(3, 4, 0), g(-5, 0, 1)))
    a, b = g(3, -4, 0), g(3, -4, 1)
    assert b == times(-8, a)
    H, F = dot(q[:4], a[:4]), dot(q, a)
    assert (H, F) == (-Q(32, 22275), Q(1664, 556875))
    assert H**2 < dot(q[4:], q[4:]) * dot(a[4:], a[4:])
    x, y = [contrast([a, b], [i]) for i in (1, 0)]
    assert cosine_key(x, y) == -1
    print("Displaced validation, head and full dots", H, F, "centered cosine -1")


def radius():
    # On the three-class prompt check a spectral bound by positive minors.
    x = (2, 1, 0)
    p = times(Q(1, 7), (4, 2, 1))
    r = [tuple(t - (j == y) for j, t in enumerate(p)) for y in (1, 2)]
    u, v = [combine(a, times(-dot(a, x) / 5, x)) for a in r]
    threshold = 49 * (100 * dot(r[0], r[0]) - 9 * dot(r[1], r[1]))
    assert threshold == 3696
    M = [[49 * (9 * v[i] * v[j] - 100 * u[i] * u[j]) for j in range(3)]
         for i in range(3)]
    assert all(dot(row, x) == 0 for row in M)
    def minors(c):
        a, b, d = c - M[0][0], -M[0][1], -M[0][2]
        e, f, g = c - M[1][1], -M[1][2], c - M[2][2]
        return a, a * e - b*b, a*e*g + 2*b*d*f - a*f*f - e*d*d - g*b*b
    assert min(minors(317)) > 0 and minors(316)[-1] < 0
    cap = Q(23, 2)
    assert 317 * cap < threshold < 49 * 9 * dot(v, v) * cap
    j = times(Q(17, 70), (1, -2, -14))
    assert dot(j, j) < 12 and dot(j, [dot(row, j) for row in M]) > threshold
    print("Shared prompt, leading minors at 317", *minors(317))


def id_tests():
    a = (1, 0, -1, -2, 1, 0)
    ids = (17, 2, 25, 3, 31, 0)
    rows = set(range(len(a)))
    boxes = [(0, Q(1, 10000), 1) if x else (0,) for x in a]
    possibilities = [set() for _ in a]
    def key(i, d):
        return Q(signed_square(a[i]), max(1, a[i]**2) + d), -ids[i]

    def thresholds(S, d):
        # The nonzero d-values lie on the 1/40000 grid.
        # The actual ID shifts are strictly smaller than one grid step.
        def shifted(i):
            return d[i] + Q(ids[i], 10**7)
        for i, j in product(S, rows - S):
            if a[i] * a[j] <= 0 and key(i, 0) < key(j, 0):
                return False
        for sign in (-1, 1):
            V = {i for i in rows if sign * a[i] > 0}
            I, O = V & S, V - S
            if I and O:
                if max(map(d.get, I)) > min(map(d.get, O)):
                    return False
                if max(map(shifted, I)) > min(map(shifted, O)):
                    return False
        return True

    total = 0
    for delta in product(*boxes):
        ranked = sorted(rows, key=lambda i: key(i, delta[i]), reverse=True)
        d = {i: 1 / key(i, delta[i])[0] for i in rows if a[i]}
        for k in range(1, len(a)):
            winners = frozenset(ranked[:k])
            possibilities[k].add(winners)
            for proposed in combinations(rows, k):
                S = frozenset(proposed)
                assert thresholds(S, d) == (S == winners)
                total += 1
    lo = [min(key(i, d) for d in box) for i, box in enumerate(boxes)]
    hi = [max(key(i, d) for d in box) for i, box in enumerate(boxes)]
    for k, sets in enumerate(possibilities[1:], 1):
        for i in rows:
            forced = sum(hi[j] > lo[i] for j in rows - {i}) < k
            excluded = sum(lo[j] > hi[i] for j in rows - {i}) >= k
            assert forced == all(i in S for S in sets)
            assert excluded == all(i not in S for S in sets)
    print("Mixed signs, zeros and nonconsecutive IDs", total, "subset checks")


def inaccessible_zero():
    # The third row can win only with length strictly under two.
    def panel(t):
        return [(3, 5), (1, -1), (2, t)]
    def selected(gs):
        return max(range(3), key=lambda i: cosine_key((1, 0), gs[i]))
    for t in (Q(0), Q(1), Q(19999, 10000), Q(2)):
        gs = panel(t)
        i = selected(gs)
        assert i == (1 if t == 2 else 2)
        assert dot(contrast(gs, [i]), contrast(gs, [i])) > 0
    assert contrast(panel(2), [2]) == (0, 0)
    gs = [panel(2)[i] for i in (0, 2, 1)]
    assert selected(gs) == 1 and contrast(gs, [1]) == (0, 0)
    print("Excluded zero becomes feasible on swapping the tied row IDs")


def reduce_rank():
    # N = 5, k = 2 gives different positive and negative coefficient sizes.
    tests = []
    for row in ((7, -3, 0, 4), (7, -3, -4, 0)):
        gs = [(12, 10, 0, 0), (1, 1, 2, 0), row, (1, 0, 2, 0), (1, 0, -2, 0)]
        keys = [cosine_key((1, 0, 0, 0), g) for g in gs]
        assert set(sorted(range(5), key=keys.__getitem__, reverse=True)[:2]) == {0, 2}
        x, y = contrast(gs, [0, 1]), contrast(gs, [0, 2])
        tests.append((keys, dot(x, x), dot(y, y), dot(x, y), cosine_key(x, y)))
    original, planar = tests
    assert original[0] == planar[0]
    assert planar[1] - original[1] == planar[2] - original[2] == Q(24, 25)
    assert planar[3] - original[3] == -Q(26, 25)
    assert original[4] > Q(5, 8)**2 > planar[4]
    print("Three dimensions and planar reduction, squared cosines", original[4], planar[4])

    # Both local Grams are I. The free skew coordinate is 3/5.
    u, v = (1, 0, 0), (0, 1, 0)
    x, y = times(Q(1, 25), (16, -15, 12)), times(Q(1, 5), (3, 0, -4))
    assert dot(x, x) == dot(y, y) == 1 and dot(x, y) == 0
    a, b = combine(u, x), combine(v, y)
    assert (dot(a, a), dot(a, b), dot(b, b)) == (Q(82, 25), 0, 2)
    print("Shared Gram step in dimension three, diagonal", dot(a, a), dot(b, b))


def four_rows():
    # Work entirely with a centered Gram and the one-axis witness.
    data = ((4, 3, 0, 0), (3, 4, 0, 0), (1, -4, 2, 2), (1, -4, 2, 2))
    freq = [1 + 2**h[0] for h in data]
    gram = [[Q(dot(x, y), 25 * a * b) for y, b in zip(data, freq, strict=True)]
            for x, a in zip(data, freq, strict=True)]
    def centered(i, j):
        return gram[i][j] - (sum(gram[i]) + sum(gram[j])) / 4 + sum(map(sum, gram)) / 16
    P, R, C = centered(0, 0), centered(1, 1), centered(0, 1)
    assert P > 0 and R > 0
    head = [Q(x[0]**2, 25) for x in data]
    ratio = [4 * (1 - x) for x in head]
    lower = head[0] / (1 + ratio[0])
    assert max(head[2:]) < lower < head[1] < head[0]
    ceiling = head[1] / lower - 1
    assert ceiling == Q(149, 400)
    high = Q(61033, 100000)
    assert (high - Q(1, 100000))**2 < ceiling < high**2
    D = Q(6, 85) + high / freq[1]
    v, target = Q(17, 15), Q(7399, 10000)
    A = 2 - target * (v + 1 / v)
    # Check nonnegativity after clearing the free-center denominator.
    assert A > 0 and A * (2*C - target*(v*P + R/v)) > (1-target**2) * D**2
    results = []
    for sign in (-1, 1):
        b = [Q(6, 85), sign * Q(2543, 37500), -Q(1, 20), -Q(1, 20)]
        l2 = [(u * f)**2 for u, f in zip(b, freq, strict=True)]
        assert all(l <= cap for l, cap in zip(l2, ratio, strict=True))
        scores = [s / (1 + l) for s, l in zip(head, l2, strict=True)]
        assert max(scores) == scores[1] > scores[0]
        x, y = [t - sum(b) / 4 for t in b[:2]]
        results.append((scores, signed_square(C + x*y) / ((P + x*x) * (R + y*y))))
    assert results[0][0] == results[1][0]
    assert target**2 < results[0][1] < Q(74, 100)**2 < Q(98, 100)**2 < results[1][1]
    print("Four rows, certified target", target, "witness squared cosine", results[0][1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The independent checks require assertions")
    orders()
    displaced_validation()
    radius()
    id_tests()
    inaccessible_zero()
    reduce_rank()
    four_rows()
