"""Finite checks for a conditional residual-orientation model."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, sqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def panel(t, p, perturb):
    rows = [(t, t, t)] * 15 + [(-t, 0, 0)] * 47 + [(p, t, 0), (p, 0, t)]
    if perturb:
        changes = [F(i, 1000) for i in range(1, 16)]
        changes += [F(15 * j, 47000) for j in range(1, 48)] + [0, 0]
        rows = [(x, y + change * t, z) for (x, y, z), change in zip(rows, changes, strict=True)]
    cuts, updates, gaps = [], [], []
    for width in (2, 3):
        query = (1, 1, 2)[:width]
        keys = []
        for i, row in enumerate(rows):
            v = row[:width]
            length = dot(v, v) + (width == 3 and i >= 62)
            value = dot(v, query)
            keys.append(value * abs(value) / (length * dot(query, query)))
        if perturb:
            assert len(set(keys)) == 64
        order = sorted(range(64), key=keys.__getitem__, reverse=True)
        cuts.append(set(order[:16]))
        gaps.append(sqrt(keys[order[15]]) - sqrt(keys[order[16]]))
        w = [int(i in cuts[-1]) - F(1, 4) for i in range(64)]
        visible = tuple(dot(w, col) for col in zip(*rows, strict=True))
        updates.append((visible, w[-2:]))
    assert cuts == [set(range(15)) | {i} for i in (62, 63)]
    x = (p + 46 * t) / 2
    assert updates[0] == ((x, 12 * t, 11 * t), [F(3, 4), F(-1, 4)])
    assert updates[1] == ((x, 11 * t, 12 * t), [F(-1, 4), F(3, 4)])

    def cosine(s):
        def inner(first, second):
            v, (a, b) = first
            w, (c, e) = second
            return dot(v, w) + a * c + b * e + s * (a * e + b * c)
        X = inner(updates[0], updates[0])
        Y = inner(updates[1], updates[1])
        Z = inner(*updates)
        assert X == Y > 0
        assert Z - F(4, 5) * X == F(37, 40) * (s + threshold)
        return Z / X

    threshold = (8 * x * x + 2080 * t * t - 35) / 37
    return threshold, cosine, gaps


def check_panels():
    d = 64
    t = F(1, 1000)
    a, cosine, _ = panel(t, 6 - 48 * t, False)
    assert cosine(-1) < F(4, 5) < cosine(0) < cosine(F(1, d))
    simplex_dots = Counter(-1 if i == j else F(1, d) for i, j in product(range(d + 1), repeat=2))
    sample_size = sum(simplex_dots.values())
    assert sum(s * count for s, count in simplex_dots.items()) == 0
    assert sum(s**2 * count for s, count in simplex_dots.items()) == F(sample_size, d)
    failures = sum(count for s, count in simplex_dots.items() if cosine(s) < F(4, 5))
    risk = F(failures, sample_size)
    assert risk == F(1, d + 1)
    original = (cosine(0), cosine(-1), risk, 1 / (1 + d * a * a))
    print("Original d=64", *(f"{float(x):.9f}" for x in original))

    t, xstar, pstar = F(22, 219), F(553, 219), F(94, 219)
    assert xstar**2 + 260 * t**2 == 9
    assert pstar - F(2, 100) > t
    # At this largest p both score gaps are smallest. sqrt(2) < 3/2.
    assert (pstar + t)**2 > (1 + F(3, 25) * F(3, 2))**2 * (pstar**2 + t**2)
    assert t**2 > F(7, 200)**2 * 6 * (pstar**2 + t**2 + 1)
    for eps in (F(1, 100), F(1, 10**5), F(1, 10**9)):
        a, cosine, gaps = panel(t, pstar - 2 * eps, True)
        assert a == 1 - F(8, 37) * (2 * xstar * eps - eps**2)
        assert 0 < a < 1 and cosine(-1) < F(4, 5) < cosine(0)
        assert cosine(F(1, d)) > F(4, 5)
        ratio = (1 + d * a * a) / (d + 1)
        print("Strict panel", str(eps), *(f"{x:.9f}" for x in (*gaps, float(ratio))))
    # Positive linearized margin at a negative threshold with no random residual.
    X, Y, Z = F(13, 4), F(13, 4), -F(13, 4)
    margin = 2 * Z + F(1, 2) * (4 * X + Y / 4)
    assert margin == F(13, 32) > 0 and Z / X == -1
    print("Negative-threshold example", margin, Z / X)


def check_fourth():
    d = 3
    signs = (1, -1, 1, 1)
    edges = tuple(combinations(range(4), 2))
    weights = dict(zip(edges, (2, -1, 3, 4, -2, 5), strict=True))
    moments = []
    for vertices in product(range(d + 1), repeat=4):
        scores = [
            weights[i, j] * signs[i] * signs[j] * (1 if vertices[i] == vertices[j] else -F(1, d))
            for i, j in edges
        ]
        moments.append(sum(scores)**4)
    actual = F(sum(moments), len(moments))
    S = sum(a * a for a in weights.values())
    H = sum(a**4 for a in weights.values())
    L = D = 0
    for e, f in combinations(edges, 2):
        x = weights[e]**2 * weights[f]**2
        if set(e) & set(f):
            L += x
        else:
            D += x
    triangle = 0
    T = 0
    for e in edges:
        i, j = e
        for k in set(range(4)) - {i, j}:
            a = weights[tuple(sorted((i, k)))]
            b = weights[tuple(sorted((j, k)))]
            coeff = weights[e]**2 * a * b
            triangle += coeff * signs[i] * signs[j] * F(d - 1, d**3)
            T += abs(coeff)
    matchings = [weights[e] * weights[f] for e, f in combinations(edges, 2) if not set(e) & set(f)]
    signed_cycle = sum(a * b for a, b in combinations(matchings, 2))
    C = sum(abs(a * b) for a, b in combinations(matchings, 2))
    kappa = F(d**3 + 1, d * (d + 1))
    reconstructed = (kappa * H + 6 * (L + D)) / d**2 + 12 * triangle + F(24 * signed_cycle, d**3)
    assert actual == reconstructed
    assert S * S == H + 2 * L + 2 * D and T <= L and C <= D
    assert actual * d**2 <= 15 * kappa * S**2
    excess = actual * d**2 - kappa * H - 6 * (L + D) - F(24 * D, d)
    assert excess <= 0 or excess**2 <= 144 * kappa * L**2 / d
    print("Four independent simplex draws", len(moments), "fourth moment", actual)
    print("Absolute coefficient counts", H, L, D, T, C)
    # A single iid signed-basis edge attains kappa=d. The coarse trace step loses 6/d.
    d = 16
    assert F(1, d) * d**2 == d
    print("Single edge", d, "coarse coefficient", d + F(6, d))


def affine_sign_checks():
    d = 3
    atoms = list(product(range(d), (-1, 1)))
    conditioned = [(x, y) for x, y in product(atoms, repeat=2) if x[0] == y[0] and x[1] == -y[1]]
    for coordinate in (0, 1):
        assert Counter(pair[coordinate] for pair in conditioned) == Counter(atoms)
    assert F(len(conditioned), len(atoms)**2) == F(1, 2 * d)
    for d in (2, 3, 64):
        a = F(999, 1000)
        h = (1 - a) / (a * d - 1)
        upper = (h**2 + (2 * h + 1) / d) / ((1 + a) * (h + a)**2)
        assert upper == (d - 1) / (d * (1 + a) * (d * a**2 - 2 * a + 1))
        assert F(1, 2 * d) < upper <= 1 / (d * a**2 * (1 + a))
        print("Identical laws", d, "basis", F(1, 2 * d), "upper", f"{float(upper):.9f}")


def check_simplex_hierarchy():
    for d, k in ((3, 2), (5, 3), (7, 4)):
        kappa = F(2)
        coords = range(d + 1)
        balanced = tuple(combinations(coords, (d + 1) // 2))
        signs = [[1 if i in b else -1 for i in coords] for b in balanced]
        assert all(sum(row) == 0 for row in signs)
        for i, j in combinations(coords, 2):
            assert sum(row[i] * row[j] for row in signs) == -F(len(balanced), d)
        R = (F(d)**k + F(d)**(1 - k)) / (d + 1)
        eta = (kappa - 1) / (R - 1)
        assert 0 <= eta <= 1
        modes = ((eta / (d + 1), F(d)), (d * eta / (d + 1), F(1, d)), (1 - eta, F(1)))
        assert sum(p * q for p, q in modes) == 1
        assert sum(p * q**k for p, q in modes) == kappa
        fail = eta / (d + 1)
        for a in (F(999, 1000), F(1)):
            q = d * a**2
            denominator = q**k + d * (1 + (1 - q) / d)**k - d - 1
            fixed = (kappa - 1) / denominator
            general = (kappa - 1) / (q**k - k * q + k - 1)
            assert fail <= fixed <= general and (fixed == fail) == (a == 1)
        print("Simplex endpoint", d, k, "failure", fail, "general bound", general)


def matching_check(p):
    n = 5
    edges = tuple(combinations(range(n), 2))
    size = n // 2
    matchings = [pairs for pairs in combinations(edges, size) if len(set().union(*pairs)) == 2 * size]
    totals = Counter()
    base = 2**len(edges)
    for axes in product((0, 1), repeat=n):
        probability = prod(p if x else 1 - p for x in axes)
        hits = {e: int(axes[e[0]] == axes[e[1]]) for e in edges}
        count = sum(hits.values())
        matched = [sum(hits[e] for e in pairs) for pairs in matchings]
        assert F(sum(matched), len(matched)) == F(size * count, len(edges))
        totals["mgf of average"] += probability * 2**(size * count)
        totals["matched mgf"] += probability * F(sum(base**m for m in matched), len(matched))
        totals["mean square"] += probability * F(count, len(edges))**2
        totals["incident"] += probability * hits[0, 1] * hits[0, 2]
        totals["triangle"] += probability * hits[0, 1] * hits[0, 2] * hits[1, 2]
    mean = p**2 + (1 - p)**2
    assert totals["mgf of average"] <= totals["matched mgf"] == (1 + (base - 1) * mean)**size
    covariance = totals["incident"] - mean**2
    if p == F(1, 2):
        assert covariance == 0 and totals["mean square"] - mean**2 == (mean - mean**2) / len(edges)
        assert totals["triangle"] == F(1, 4) > mean**3
    else:
        assert covariance == F(3, 64)
    print("Signed-basis axes", p, "incident covariance", covariance, "matchings", len(matchings))


if __name__ == "__main__":
    assert __debug__
    check_panels()
    check_fourth()
    affine_sign_checks()
    check_simplex_hierarchy()
    matching_check(F(1, 2))
    matching_check(F(3, 4))
