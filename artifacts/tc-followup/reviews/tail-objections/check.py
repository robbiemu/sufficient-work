"""Check the fixed-panel, expansion and single-edge claims with exact arithmetic."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod, sqrt


RHO = F(4, 5)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def score_key(row, width):
    visible, residual = row
    query = (1, 1, 2)[:width]
    values = visible[:width]
    numerator = dot(values, query)
    norm_sq = dot(values, values) + int(width == 3) * residual
    return numerator * abs(numerator) / (dot(query, query) * norm_sq)


def panel(t, p, separate_ranks):
    # Residual lengths squared are either zero or one.
    rows = []
    for i in range(1, 16):
        shift = i * t / 1000 if separate_ranks else 0
        rows.append(((t, t + shift, t), 0))
    for j in range(1, 48):
        shift = 15 * j * t / 47000 if separate_ranks else 0
        rows.append(((-t, shift, 0), 0))
    rows.extend([((p, t, 0), 1), ((p, 0, t), 1)])
    updates = []
    cut_gaps = []
    for width, contender in [(2, 62), (3, 63)]:
        scores = [score_key(row, width) for row in rows]
        if separate_ranks:
            assert len(set(scores)) == 64
        indices = sorted(range(64), key=scores.__getitem__, reverse=True)
        selected = set(indices[:16])
        assert selected == set(range(15)) | {contender}
        upper, lower = [scores[i] for i in indices[15:17]]
        assert upper > lower > 0
        cut_gaps.append(sqrt(upper) - sqrt(lower))
        weights = [F(i in selected) - F(1, 4) for i in range(64)]
        visible = tuple(sum(w * row[0][j] for w, row in zip(weights, rows, strict=True))
                        for j in range(3))
        updates.append((visible, weights[-2:]))
    x = (p + 46 * t) / 2
    assert updates == [((x, 12 * t, 11 * t), [F(3, 4), -F(1, 4)]),
                       ((x, 11 * t, 12 * t), [-F(1, 4), F(3, 4)])]

    def gram(first, second, s):
        v, (a, b) = first
        w, (c, e) = second
        return dot(v, w) + a * c + b * e + (a * e + b * c) * s

    a = (8 * x * x + 2080 * t * t - 35) / 37
    angles = []
    for s in (-1, 0, F(1, 64), 1):
        X, Y = [gram(update, update, s) for update in updates]
        Z = gram(*updates, s)
        assert X == Y == x * x + 265 * t * t + (10 - 6 * s) * F(1, 16) > 0
        assert Z - RHO * X == F(37, 40) * (s + a)
        angles.append(Z / X)
    if a < 1:
        assert angles[0] < RHO < angles[1]
    else:
        assert angles[0] == RHO
    return a, angles, cut_gaps


def panels_and_thresholds():
    t = F(1, 1000)
    a, angles, _ = panel(t, 6 - 48 * t, False)
    assert a == 1 - F(8, 37) * (6 * t - 261 * t * t)
    d = 64
    simplex = F(1, d + 1)
    second_upper = 1 / (1 + d * a * a)
    shifted_cubic = F(d - 1, d) / ((1 + a) * (d * a * a - 2 * a + 1))
    kappa = 3
    fourth_upper = (kappa - 1) / ((1 + a) * ((d * a * a - 1)**2 + kappa - 1))
    basis_mixture = F(kappa - 1, 2 * d * (d - 1))
    assert basis_mixture < fourth_upper < shifted_cubic < second_upper
    print("Original adverse threshold", a, f"{float(a):.12f}")
    print("Original predictor, adverse cosine, risk, bound",
          *(f"{float(value):.12f}" for value in (angles[1], angles[0], simplex, second_upper)))
    print("Original iid cubic bound", f"{float(shifted_cubic):.12f}")
    print("Original iid fourth cap 3, lower, upper", basis_mixture, f"{float(fourth_upper):.12f}")

    t, pstar, xstar = F(22, 219), F(94, 219), F(553, 219)
    assert xstar**2 + 260 * t**2 == 9 and pstar - F(2, 100) > 4 * t
    squared_upper = (pstar + t)**2 / (2 * (pstar**2 + t**2))
    squared_lower = F(1, 2)
    delta = F(3, 25)
    excess = squared_upper - squared_lower - delta**2
    assert excess > 0 and excess**2 > 4 * delta**2 * squared_lower
    assert t**2 / (6 * (pstar**2 + t**2 + 1)) > F(7, 200)**2
    for eps in (F(1, 100), F(1, 10**6), F(0)):
        a, angles, gaps = panel(t, pstar - 2 * eps, True)
        assert a == 1 - F(8, 37) * (2 * xstar * eps - eps**2)
        ratio = (1 + d * a * a) / (d + 1) if eps else 0
        print("Strict panel", eps, "head gap, full gap, risk/bound",
              *(f"{float(value):.12f}" for value in (*gaps, ratio)))

    for u, v in product((-1, 1), repeat=2):
        first, second = F(3*u + 4*v, 5), F(3*u - 4*v, 5)
        assert first * second == -F(7, 25)
        assert first**2 + second**2 == 2
        assert 2 * first * second + F(1, 2) * (first**2 + second**2) == F(11, 25)
    print("Negative rho, baseline scale 1, mean margin 11/25, variance 0, risk 1")


def fourth_graphs():
    d, n = 2, 5
    edges = list(combinations(range(n), 2))
    coefficient = dict(zip(edges, (3, -2, 0, 4, 5, 1, -3, 1, 2, -1), strict=True))
    signs = (1, -1, -1, 1, 1)

    def scaled_dot(e, sample):
        i, j = e
        return signs[i] * signs[j] * (d if sample[i] == sample[j] else -1)

    samples = list(product(range(d + 1), repeat=n))
    exact = F(sum(sum(v * scaled_dot(e, sample) for e, v in coefficient.items())**4
                  for sample in samples), len(samples) * d**4)
    total = F(0)
    graphs = Counter()
    for multiset in combinations_with_replacement(edges, 4):
        degrees = Counter(i for edge in multiset for i in edge)
        expected = F(sum(prod(scaled_dot(e, sample) for e in multiset) for sample in samples),
                     len(samples) * d**4)
        counts = Counter(multiset)
        multiplicity = factorial(4) // prod(factorial(m) for m in counts.values())
        total += multiplicity * expected * prod(coefficient[e] for e in multiset)
        if 1 in degrees.values():
            assert expected == 0
            continue
        graph = tuple(sorted(counts.values()))
        graphs[graph] += 1
        if graph == (4,):
            assert expected == F(d**3 + 1, d**3 * (d + 1))
        elif graph == (2, 2):
            assert expected == F(1, d**2)
        elif graph == (1, 1, 2):
            i, j = next(e for e in counts if counts[e] == 2)
            assert expected == F(signs[i] * signs[j] * (d - 1), d**3)
        else:
            assert graph == (1, 1, 1, 1) and expected == F(1, d**3)
    assert total == exact
    S = sum(a**2 for a in coefficient.values())
    H = sum(a**4 for a in coefficient.values())
    L = D = T = C = 0
    for e, f in combinations(edges, 2):
        weight = coefficient[e]**2 * coefficient[f]**2
        if set(e).isdisjoint(f):
            D += weight
        else:
            L += weight
    for i, j, k in combinations(range(n), 3):
        a, b, c = (abs(coefficient[e]) for e in [(i, j), (j, k), (i, k)])
        T += a * b * c * (a + b + c)
    for i, j, k, l in combinations(range(n), 4):
        p = abs(coefficient[i, j] * coefficient[k, l])
        q = abs(coefficient[i, k] * coefficient[j, l])
        r = abs(coefficient[i, l] * coefficient[j, k])
        C += p*q + p*r + q*r
    assert S**2 == H + 2*L + 2*D and T <= L and C <= D
    kappa = F(d**3 + 1, d * (d + 1))
    assert d**2 * total <= kappa * (H + 18*L + 30*D) <= 15*kappa*S**2
    print("Fourth moment", len(samples), "draws,", sum(graphs.values()),
          "surviving multisets,", exact)
    print("Weights H L D T C", H, L, D, T, C)


def single_pair():
    for d, k in [(3, 2), (5, 3), (7, 4)]:
        kappa = F(2)
        radius = F(d**k, d + 1) + F(1, d**(k - 1) * (d + 1))
        mixing_weight = (kappa - 1) / (radius - 1)
        assert 0 < mixing_weight < 1
        probabilities = [1 - mixing_weight, mixing_weight / (d + 1),
                         mixing_weight * d / (d + 1)]
        squares = [F(1), F(d), F(1, d)]
        assert dot(probabilities, squares) == 1
        assert dot(probabilities, [x**k for x in squares]) == kappa
        fixed_endpoint = (kappa - 1) / (F(d)**k + F(d)**(1-k) - d - 1)
        assert probabilities[1] == fixed_endpoint
        print("Simplex first marginal", d, k, "endpoint mass", fixed_endpoint)
    for d in (2, 3, 64):
        a = F(999, 1000)
        h = (1 - a) / (d*a - 1)
        cubic = (h**2 + (1 + 2*h)/d) / ((1 + a) * (a + h)**2)
        assert cubic == F(d - 1, d) / ((1 + a) * (d*a*a - 2*a + 1))
        assert F(1, 2*d) < cubic < 1 / (d*a*a*(1+a))
    atoms = list(product(range(3), (-1, 1)))
    conditioned = [(x, y) for x, y in product(atoms, repeat=2)
                   if x[0] == y[0] and x[1] == -y[1]]
    assert len(conditioned) == 6
    for position in (0, 1):
        assert Counter(pair[position] for pair in conditioned) == Counter(atoms)
    print("Signed-basis conditioning on s=-1 retains both marginals and gives risk 1")


if __name__ == "__main__":
    assert __debug__
    panels_and_thresholds()
    fourth_graphs()
    single_pair()
