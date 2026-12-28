"""Exact rational checks for the simultaneous compression review."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def reflect(columns, normal):
    pivot = len(normal) - 1
    direction = [value + (i == pivot) for i, value in enumerate(normal)]
    reflected = []
    for column in columns:
        scale = dot(direction, column) / (1 + normal[pivot])
        reflected.append(tuple(x - scale * weight
                               for x, weight in zip(column, direction, strict=True)))
    return reflected


def check_reflections():
    cases = [
        [(F(3, 5), F(4, 5))],
        [(F(1, 3), F(-2, 3), F(2, 3))],
        [(F(1, 2),) * 4, (F(1, 5), F(-2, 5), F(0), F(2, 5), F(4, 5)),
         (F(0),) * 5 + (F(1),)],
    ]
    bounds = []
    for rank, normals in enumerate(cases, 1):
        identity = [tuple(F(i == j) for i in range(rank)) for j in range(rank)]
        columns = identity
        for normal in normals:
            assert dot(normal, normal) == 1
            assert max(map(abs, normal)) == normal[-1]
            assert sum(bool(value) for value in normal) <= rank + 1
            columns = reflect([column + (F(0),) for column in columns], normal)
            assert all(dot(normal, column) == 0 for column in columns)
        for normal in reversed(normals):
            # These are the l1 lengths of the linear deletion map's columns.
            pivot_length = sum(map(abs, normal[:-1])) / (1 + normal[-1])
            assert pivot_length <= 1
            bounds.append(pivot_length)
            for i, j in product(range(rank), repeat=2):
                assert dot(columns[i], columns[j]) == (i == j)
            expanded = reflect(columns, normal)
            assert all(column[-1] == 0 for column in expanded)
            columns = [column[:-1] for column in expanded]
        assert columns == identity
    assert 1 in bounds and 0 in bounds
    print("rational row eliminations:", len(bounds), "in ranks 1, 2, 3")


def check_source_constants():
    two_root = []
    for a in (1, 2):
        b = 5 - a
        two_root.append(a * F(b, 5 * a)**2 + b * F(a, 5 * b)**2)
    assert two_root == [F(13, 20), F(7, 30)]
    assert max(*two_root, F(1, 2), F(1, 4)) == F(13, 20)

    signs = list(product((-1, 1), repeat=4))
    coefficients = Counter()
    for indices in product(range(4), repeat=4):
        value = sum(prod(sign[i] for i in indices) for sign in signs)
        if value:
            coefficients[tuple(sorted(indices))] += F(value, len(signs))
    expected = {(i, i, i, i): 1 for i in range(4)}
    expected.update({(i, i, j, j): 6 for i in range(4) for j in range(i + 1, 4)})
    assert coefficients == expected
    assert 3 * 5 * F(4, 5)**2 - 2 * 4 * max(two_root) == F(22, 5)

    h, end = F(8, 9), F(2, 7)
    assert h**2 + (1 - end) * h - 2 * (1 - end) < 0
    a = 8 * h * (1 - h**2) * end
    b = 16 * (1 - h**2) * end**2
    c = -24 * h * end**3
    bernstein = (F(0), a / 3, (2 * a + b) / 3, a + b + c)
    assert bernstein == (0, F(2176, 15309), F(40256, 107163), F(50752, 250047))
    assert max(bernstein) < F(2, 5)
    print("source column bound, all 16 signs, and four Bernstein coefficients: pass")


def check_identities():
    # Each identity has degree at most 4 in c and t and at most 2 in d.
    grid = [F(i, 5) for i in range(5)]
    for c, t, d in product(grid, grid, (F(0), F(4, 49), F(1, 3))):
        pair_sum = -2 * c - t
        pair_squares = 2 - d - 2 * c**2 - t**2
        pair_product = (pair_sum**2 - pair_squares) / 2
        assert pair_product == t**2 + 2 * c * t + 3 * c**2 - 1 + d / 2
        lower = (1 - c)**2 + (1 - c) * pair_sum + pair_product
        assert lower == t**2 + (3 * c - 1) * t + 6 * c**2 - 4 * c + d / 2
        observed = (c - 1)**4 + (c + 1)**4 + t**4 + pair_squares**2 - 2 * pair_product**2
        formula = 4 + 16 * c**2 - 12 * c**4 - 8 * c * t * pair_product
        assert observed == formula - d * (2 + 2 * c**2) + d**2 / 2
    print("two root identities and fourth-power identity: 75 rational substitutions each")


def check_margin():
    d, start, end = F(4, 49), F(1, 8), F(2, 7)
    sphere = 4 - d
    assert 5 * sphere / 4 > 4 and 2 * sphere > 4
    assert max(F(7, 30) * sphere**2, sphere**2 / 4) < 4
    assert (5 - sphere) / 5 < F(1, 4)
    assert 20 * end * (1 - end) == 4 + d
    assert 2 - d > 6 * end**2
    assert start * (6 * end - 4) + d / 2 < 0
    assert all(c * (19 * c - 6) / 4 + d / 2 <= 0 for c in (start, end))
    assert 16 - 42 * end > 0
    large_c = 4 + 8 * end**2 - 14 * end**3 - 2 * d + d**2 / 2
    assert sphere + 13 * start**2 < large_c
    assert large_c == F(10004, 2401)
    rescaled = large_c * (4 / sphere)**2
    assert rescaled == F(2501, 576)
    assert F(22, 5) - rescaled == F(167, 2880)
    print("scaled fourth-power upper bound:", rescaled)
    print("fourth-power gap to the sign average:", F(22, 5) - rescaled)


def check_boundary_boxes():
    """A separate rational interval check of the perturbed boundary maximum."""
    d = F(4, 49)
    target = F(10004, 2401)
    boxes = [(F(0), F(2, 7), F(0), F(9, 7), 0)]
    visited = 0
    while boxes:
        c0, c1, t0, t1, depth = boxes.pop()
        visited += 1
        if t0 > 1 + c1:
            continue
        upper_constraint = t1**2 + 3 * c1 * t1 - t0 + 6 * c1**2 - 4 * c0 + d / 2
        if upper_constraint < 0:
            continue
        lower_pair_product = t0**2 + 2 * c0 * t0 + 3 * c0**2 - 1 + d / 2
        # c*t is nonnegative. A negative lower bound needs its largest multiplier.
        multiplier = c1 * t1 if lower_pair_product < 0 else c0 * t0
        upper_fourth = (4 + 16 * c1**2 - 12 * c0**4
                        - 8 * multiplier * lower_pair_product
                        - d * (2 + 2 * c0**2) + d**2 / 2)
        if upper_fourth <= target:
            continue
        assert depth < 24, (c0, c1, t0, t1)
        cm, tm = (c0 + c1) / 2, (t0 + t1) / 2
        for ca, cb in ((c0, cm), (cm, c1)):
            for ta, tb in ((t0, tm), (tm, t1)):
                boxes.append((ca, cb, ta, tb, depth + 1))
    print("secondary exact boundary check:", visited, "rational rectangles")


if __name__ == "__main__":
    check_reflections()
    check_source_constants()
    check_identities()
    check_margin()
    check_boundary_boxes()
