"""Exact controls for the padding converse, using the Python standard library."""

from fractions import Fraction
from itertools import combinations, product


def parity_laws():
    states = list(product((0, 1), repeat=4))
    even = [state for state in states if sum(state) % 2 == 0]
    odd = [state for state in states if sum(state) % 2 == 1]
    laws = [("even", even), ("uniform", states), ("odd", odd)]
    variances = []
    for name, law in laws:
        for size in range(1, 4):
            for indices in combinations(range(4), size):
                for pattern in product((0, 1), repeat=size):
                    hits = sum(tuple(state[i] for i in indices) == pattern for state in law)
                    assert Fraction(hits, len(law)) == Fraction(1, 2**size)
        outputs = [a * b - c * d for a, b, c, d in law]
        assert sum(outputs) == 0
        variance = Fraction(sum(z * z for z in outputs), len(law))
        covariances = [
            Fraction(sum(z * state[i] for z, state in zip(outputs, law)), len(law))
            for i in range(4)
        ]
        projection = 4 * sum(covariance**2 for covariance in covariances)
        assert projection == Fraction(1, 4) <= variance
        variances.append(variance)
        print(name, "projection and variance", projection, variance)
    assert variances == [Fraction(1, 4), Fraction(3, 8), Fraction(1, 2)]


def compactification_example():
    # Each row below pairs with the same deterministic weight (1, -1).
    b = Fraction(1, 128)
    marked = (b - 1, Fraction(1, 2), 0)
    unit = (1, 0, 0)
    target = (b, Fraction(1, 2), 0)
    for count in (8, 16, 32, 64):
        eps = Fraction(1, count**2)
        almost_unit = (0, 0, 1 - eps)
        opposite = tuple(-entry for entry in almost_unit)
        unmarked = [unit] + [almost_unit, opposite] * count
        rows = [marked, *unmarked]
        assert tuple(map(sum, zip(*rows))) == target
        integers = [tuple(map(round, row)) for row in unmarked]
        assert tuple(map(sum, zip(*integers))) == unit
        rounding_error = sum(
            abs(row[j] - integer[j]) for row, integer in zip(unmarked, integers)
            for j in range(3)
        )
        assert rounding_error == 2 * count * eps
        for sign in (-1, 1):
            for j, value in enumerate(target):
                t = sign * value
                variances = [abs(row[j]) * (1 - abs(row[j])) for row in rows]
                excess = sum(variances) - (abs(t) - t * t)
                expected = 2 * count * eps * (1 - eps) if j == 2 else 0
                assert excess == expected
                exact_rows = [marked] + integers
                assert sum(sign * row[j] for row in exact_rows) == t
                assert sum(abs(row[j]) * (1 - abs(row[j])) for row in exact_rows) == abs(t) - t * t
        print("integer pairs", count, "total rounding error", rounding_error)


def incidence_checks():
    vertices = tuple(range(1, 6))
    edges = list(combinations(vertices, 2))
    ratios = {edge: Fraction(8, j) for j, edge in enumerate(edges, start=1)}
    allowed = []
    for size in range(2, len(vertices) + 1):
        for support in combinations(vertices, size):
            columns = [edge for edge in edges if set(support) <= set(edge)]
            if columns:
                assert columns == [support]
                allowed.append(support)
    assert allowed == edges
    for edge in edges:
        i, j = edge
        third = next(u for u in vertices if u not in edge)
        u, v, w = sorted((i, j, third))
        triangle = {(u, v): 1, (v, w): 1, (u, w): -1}
        for pivot in vertices:
            flow = sum(
                sign * ((a == pivot) - (c == pivot)) for (a, c), sign in triangle.items()
            )
            assert flow == 0
        assert triangle[edge] in (-1, 1)
    print("possible nonempty incidence rectangles", len(allowed), "each private singleton excluded")

    residues = []
    for j in (3, 4):
        # z12 = z1j - z2j for z = y - v diag(8/f) in the incidence row space.
        found = set()
        for y1j, y2j, v12, v1j, v2j in product((-1, 0, 1), repeat=5):
            y12 = y1j - y2j + ratios[1, 2] * v12 - ratios[1, j] * v1j + ratios[2, j] * v2j
            found.add(y12 % 1)
        residues.append(found)
        print("triangle", f"12{j}", "residues", *sorted(found))
    assert residues[0] & residues[1] == {0}
    b = Fraction(1, 128)
    assert b - b * (1 - b) == Fraction(1, 16384)
    print("edge 12 common residue", 0, "variance difference", b**2)


if __name__ == "__main__":
    assert __debug__
    parity_laws()
    compactification_example()
    incidence_checks()
