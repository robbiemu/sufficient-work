"""Independent rational controls for the fixed-source width lower bound."""

from fractions import Fraction as F
from itertools import combinations, product


A = F(1, 2)
B = F(1, 1024)
DELTA = F(1, 2**80)
DIAGONAL = [F(i, 64) for i in range(1, 46)]
STRONG = list(combinations(range(10), 2))
WEAK = [(i, (i + step) % 5) for step in (1, 2) for i in range(5)]


def difference(n, i, j):
    return [int(k == i) - int(k == j) for k in range(n)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def matvec(matrix, vector):
    return [dot(row, vector) for row in matrix]


def l1(vector):
    return sum(map(abs, vector))


def rank(rows):
    basis = {}
    for row in rows:
        remaining = {j: F(value) for j, value in enumerate(row) if value}
        while remaining:
            pivot = min(remaining)
            scale = remaining[pivot]
            if pivot not in basis:
                basis[pivot] = {j: value / scale for j, value in remaining.items()}
                break
            for j, value in basis[pivot].items():
                reduced = remaining.get(j, 0) - scale * value
                if reduced:
                    remaining[j] = reduced
                else:
                    remaining.pop(j, None)
    return len(basis)


def source_checks():
    dt = [difference(10, i, j) for i, j in STRONG]
    d = list(zip(*dt))
    e = [difference(5, i, j) for i, j in WEAK]
    identity = [[int(i == j) for j in range(45)] for i in range(45)]
    c1 = [[A * x for x in row] + [0] * 5 for row in identity]
    c1.extend([B * x for x in dr] + [DELTA * x for x in er]
              for dr, er in zip(d, e, strict=True))
    c2 = [[value * x for x in row] for value, row in zip(DIAGONAL, identity, strict=True)]
    c2.extend([[0] * 45 for _ in range(10)])
    joint = [u + v for u, v in zip(c1, c2, strict=True)]
    assert [rank(matrix) for matrix in (c1, c2, joint)] == [49, 45, 54]
    for col in zip(*joint):
        assert sum(col[45:]) == 0
    for row in joint:
        u, y, v = row[:45], row[45:50], row[50:]
        residual = [x - z * A / j for x, z, j in zip(u, v, DIAGONAL, strict=True)]
        recovered = matvec(zip(*e), matvec(d, residual))
        assert [z * DELTA / (10 * B) for z in recovered] == y
        assert sum(y) == 0
    print("Exact ranks 49, 45, 54. All 55 joint source rows satisfy the private identity.")

    # Four two-dimensional invariant blocks contain all the small singular values.
    top = A * A + 10 * B * B
    bottom = 5 * DELTA**2

    def gram_action(vector):
        return matvec(zip(*c1), matvec(c1, vector))

    for j in range(4):
        v = difference(5, j, 4)
        x = matvec(dt, matvec(e, v))
        assert dot(x, x) == 50 * dot(v, v)
        assert gram_action(x + [0] * 5) == [top * z for z in x] + [50 * B * DELTA * z for z in v]
        assert gram_action([0] * 45 + v) == [B * DELTA * z for z in x] + [bottom * z for z in v]
    low = bottom / 2

    def polynomial(z):
        return (top - z) * (bottom - z) - 50 * B**2 * DELTA**2

    assert 0 < low < bottom < min(A * A, DIAGONAL[0]**2, (top + bottom) / 2)
    assert polynomial(low) > 0 > polynomial(bottom)
    print("Four exact two-dimensional Gram blocks bracket the weak squared singular value.")

    # Dense reflections across the constant directions fix every active bottom and weak vector.
    def reflect_constant(vector):
        mean = F(sum(vector), len(vector))
        return [z - 2 * mean for z in vector]

    assert all(reflect_constant(col) == list(col) for col in [*dt, *zip(*e)])
    assert all(reflect_constant(row) == row for row in e)
    first_price = 45 * A * (1 - A) + 90 * B * (1 - B) + 20 * DELTA * (1 - DELTA)
    second_floor = sum(j * (1 - j) for j in DIAGONAL)
    for matrix, price in ((c1, first_price), (c2, second_floor)):
        assert all(abs(x) <= 1 for row in matrix for x in row)
        assert sum(abs(x) * (1 - abs(x)) for row in matrix for x in row) == price
    assert second_floor == F(34845, 4096)
    print("Dense null reflections fix both products. A full-row identity source attains both prices at width 55.")

    def turn_rows(matrix, i, j, t):
        result = list(matrix)
        c, s = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
        old_i, old_j = result[i], result[j]
        result[i] = [c*x + s*y for x, y in zip(old_i, old_j, strict=True)]
        result[j] = [-s*x + c*y for x, y in zip(old_i, old_j, strict=True)]
        return result

    base_price = sum(l1(row) for row in c1)
    positive = 0
    for left, mixed, weak in product((F(0), F(1, 11)), (F(0), DELTA/3, F(1, 5)), (F(0), F(1, 7))):
        turned = turn_rows(c1, 45, 46, left)
        columns = turn_rows(zip(*turned), 45, 46, weak)
        columns = turn_rows(columns, 0, 45, mixed)
        excess = sum(l1(col) for col in columns) - base_price
        assert excess >= 0
        assert (excess > 0) == any((left, mixed, weak))
        positive += excess > 0
    assert positive == 11
    print("All 11 nonidentity combinations of output, strong-weak and within-weak turns raise the exact price.")


def tangent_checks():
    # Column j stores Z(e_j-e_9) through j=8. Column 9 stands for the zero vector.
    def edge_component(row, i, j):
        result = [0] * 90
        if i != 9:
            result[9 * row + i] += 1
        if j != 9:
            result[9 * row + j] -= 1
        return result

    outside = []
    tangent = []
    for i, j in STRONG:
        outside.extend(edge_component(r, i, j) for r in range(10) if r not in (i, j))
        tangent.append([a - b for a, b in zip(edge_component(i, i, j), edge_component(j, i, j), strict=True)])
    assert (rank(outside), rank(tangent), rank(outside + tangent)) == (80, 45, 90)
    print("The 360 off-support equations have rank 80. Adding 45 length equations gives rank 90 of 90.")


def five_vertex_gluing():
    # Apply a rational plane rotation followed by a signed permutation.
    t = F(1, 2**22)
    c, s = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
    assert c*c + s*s == 1

    def turned(edge):
        x = difference(10, *edge)
        x[0], x[1] = c*x[0] + s*x[1], -s*x[0] + c*x[1]
        result = [0] * 10
        for i, value in enumerate(x):
            result[(3*i + 1) % 10] = (-1 if i % 3 == 0 else 1) * value
        return result

    images = {edge: turned(edge) for edge in STRONG}
    excess = sum(l1(x) for x in images.values()) - 90
    assert 0 < excess < F(1, 4096)
    total = 0
    copies = dict.fromkeys(STRONG, 0)
    integral = {}
    for subset in combinations(range(10), 5):
        edges = list(combinations(subset, 2))
        local = sum(l1(images[edge]) for edge in edges) - 20
        assert 0 <= local <= 56 * excess < F(1, 64)
        total += local
        for edge in edges:
            copies[edge] += 1
            image = images[edge]
            candidate = tuple(round(x) for x in image)
            assert l1(a - b for a, b in zip(image, candidate, strict=True)) <= 12 * local
            assert integral.setdefault(edge, candidate) == candidate
    assert total == 56 * excess and set(copies.values()) == {56}
    for i in range(10):
        outward = [integral[i, j] if i < j else tuple(-z for z in integral[j, i])
                   for j in range(10) if j != i]
        supports = [{r for r, z in enumerate(x) if z} for x in outward]
        location, = set.intersection(*supports)
        sign, = {x[location] for x in outward}
        assert (location, sign) == ((3*i + 1) % 10, -1 if i % 3 == 0 else 1)
    squared_distance = sum(sum((a - b)**2 for a, b in zip(images[edge], target, strict=True))
                           for edge, target in integral.items()) / 10
    assert squared_distance <= (2**15 * excess)**2
    print("All 252 five-sets recover one signed inclusion after a nonzero rational rotation. Each edge occurs 56 times.")


def collision_checks():
    # A centered example gives equality in the three-to-one incidence leakage bound.
    positive, negative = WEAK.index((0, 1)), WEAK.index((0, 2))
    x, y = difference(10, positive, negative), difference(5, 0, 1)
    allowed = sum(abs(x[i] * y[j]) for i, edge in enumerate(WEAK) for j in edge)
    assert (allowed, l1(x) * l1(y) - allowed) == (3, 1)

    # The four binary letters are ordered weight, private, weight, private.
    p = F(1, 4)
    atoms = {(1, 1, 1, 1): p*p, (0, 0, 0, 0): (1-p)*(1-3*p)}
    for i in range(4):
        atoms[tuple(int(i == j) for j in range(4))] = p * (1-p)
    assert sum(atoms.values()) == 1 and min(atoms.values()) >= 0
    assert all(sum(mass * bits[i] for bits, mass in atoms.items()) == p for i in range(4))
    for i, j in combinations(range(4), 2):
        for first, second in product((0, 1), repeat=2):
            observed = sum(mass for bits, mass in atoms.items() if (bits[i], bits[j]) == (first, second))
            assert observed == (p if first else 1-p) * (p if second else 1-p)
    assert all(a*b - c*d == 0 for a, b, c, d in atoms)
    hits = sum(mass * (a*b + c*d) for (a, b, c, d), mass in atoms.items())
    assert hits == 2*p*p == F(1, 8)
    print("One centered outer product leaks exactly a quarter. A pairwise law attains the two-slot collision bound 1/8.")

    m = 120 / B
    threshold = 2 / (9 * m*m * DELTA)
    k = 4_218_057
    assert (k-1)*(k-2) < threshold <= k*(k-1)
    assert threshold == F(36028797018963968, 2025)
    print("First integer permitted by the necessary bound 4,218,057, charging 1,265,417,100 bits.")


if __name__ == "__main__":
    assert __debug__
    source_checks()
    tangent_checks()
    five_vertex_gluing()
    collision_checks()
