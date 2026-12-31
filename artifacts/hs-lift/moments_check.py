"""Exact small checks for the first-call moment arguments, without the compiler."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

D = 8
SIGNS = list(product((-1, 1), repeat=D))
TOTAL = len(SIGNS)
EDGES = (3, 6, 24)  # bitmasks for {0,1}, {1,2}, {3,4}
PUBLIC = sorted(set(EDGES) | {a ^ b for a, b in combinations(EDGES, 2)})
ROWS = (0, 1, 2)
PAIRS = tuple(combinations(ROWS, 2))


def character(x, mask):
    return prod(value for j, value in enumerate(x) if (mask >> j) & 1)


CHARS = {m: [character(x, m) for x in SIGNS]
         for m in set(PUBLIC) | {2**j + 2**k for j, k in combinations(range(D), 2)}}


def avg(xs):
    return F(sum(xs), TOTAL)


def test_bits(row):
    raw = [sum(a * b for a, b in zip(x, row)) for x in SIGNS]
    flags = [int(abs(t) >= 4) for t in raw]
    coeff = F(sum(b * (s*s - D) for b, s in zip(flags, raw)), D * (D-1) * TOTAL)
    assert coeff == F(9, 128)
    for j, k in combinations(range(D), 2):
        edge = CHARS[(1 << j) + (1 << k)]
        assert avg(e * t*t for e, t in zip(edge, raw)) == 2 * row[j] * row[k]
        assert avg(e * b for e, b in zip(edge, flags)) == coeff * row[j] * row[k]
    return flags


def projections(flags):
    # Q is tabulated in units of 1/256. Include products of two public edges.
    q = [0] * TOTAL
    for mask in PUBLIC:
        v = CHARS[mask]
        coefficient = sum(f*c for f, c in zip(flags, v))
        q = [a + coefficient*c for a, c in zip(q, v)]
    assert not sum(q)
    return q


def trial(indices, signs):
    rows = [tuple(s * (-1)**((j & r).bit_count()) for j, s in enumerate(signs))
            for r in indices]
    flags = [test_bits(row) for row in rows]
    values = [projections(f) for f in flags]
    # A large mixture p=7/8 keeps the finite pilot probabilities positive.
    # This is an algebra check, not the asymptotic physical budget.
    den = 8 * TOTAL
    base = [[TOTAL * v + 7 * (TOTAL // 2) for v in f] for f in flags]
    mean = [avg(a)/den for a in base]
    pairs = {(i, j): avg(x*y for x, y in zip(base[i], base[j])) / den**2
             for i, j in PAIRS}
    triple = avg(prod(v) for v in zip(*base)) / den**3
    mixed = {(edge, i, j): 0 for edge in EDGES for i, j in PAIRS}
    obs = {pair: 0 for pair in PAIRS}
    third = 0
    for i in ROWS:
        # Average over the independent copy first. Its projections are centered.
        for mask in PUBLIC:
            assert not sum((b - q)*c for b, q, c in zip(base[i], values[i], CHARS[mask]))
    for index in range(TOTAL):
        u = [b[index] - q[index] for b, q in zip(base, values)]
        for shift in zip(*values):
            a, b, c = (v + w for v, w in zip(u, shift))
            assert 0 <= min(a, b, c) <= max(a, b, c) <= den
            third += a*b*c
            for (i, j), term in zip(PAIRS, (a*b, a*c, b*c)):
                obs[i, j] += term
                for edge in EDGES:
                    mixed[edge, i, j] += CHARS[edge][index] * term
    for pair in PAIRS:
        assert F(obs[pair], TOTAL**2 * den**2) == pairs[pair]
    residual = {k: F(v, TOTAL**2 * den**2) for k, v in mixed.items()}
    excess = F(third, TOTAL**2 * den**3) - triple
    assert excess and any(residual.values())
    corrected = check_pilots(residual, excess, triple + excess, pairs, mean)
    return triple, corrected, excess, max(map(abs, residual.values()))


def check_pilots(residual, excess, third, pairs, mean):
    # Choose two matched rows and two pilot rows among all eight.
    pi, zeta = F(1, 28), F(1, 3)
    theta2, theta3 = F(3, 14), F(1, 14)
    edge_terms = {q: -theta2 * r / pi for q, r in residual.items()}
    pilot_term = -theta3 * 2 * excess / (3 * pi * zeta)
    for i, j in PAIRS:
        bound = sum(abs(edge_terms[e, i, j]) for e in EDGES) + abs(pilot_term)
        assert bound < F(1, 4)
    mixed = {q: 0 for q in residual}
    trials = 0
    total = 0
    for pair in combinations(range(D), 2):
        for pilots in combinations(sorted(set(range(D)) - set(pair)), 2):
            trials += 1
            untouched = set(ROWS) - set(pair) - set(pilots)
            for key in mixed:
                e, i, j = key
                if {i, j} <= untouched:
                    mixed[key] += residual[key]
                if (i, j) == pair:
                    mixed[key] += edge_terms[key]
            if len(untouched) == 3:
                total += third
            elif len(untouched) == 2:
                total += pairs[tuple(sorted(untouched))] / 2
            elif len(untouched) == 1:
                total += mean[next(iter(untouched))] / 4
            else:
                total += F(1, 8)
            # A pilot in the triple contributes only when it is set.
            # An untouched third row is orthogonal to the public edges.
            if pair in PAIRS and set(ROWS) - set(pair) <= set(pilots):
                total += pilot_term / 2
    assert trials == 420 and not any(mixed.values())
    return total / trials


def main():
    same = set()
    extras = set()
    for indices in ((0, 1, 2), (0, 3, 4), (1, 6, 7), (4, 5, 0)):
        baseline, corrected, excess, mixed = trial(indices, SIGNS[indices[1]])
        print("row triple", indices, "excess", excess, "largest mixed term", mixed)
        extras.add(excess)
        same.add((baseline, corrected))
    assert len(same) == 1 and len(extras) > 1
    print("common initial and corrected triple", *same.pop())


if __name__ == "__main__":
    main()
