"""Exact checks for the local examples in tight-routing.md."""

from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def determinant(columns):
    if len(columns) == 1:
        return columns[0][0]
    assert len(columns) == 2
    (a, c), (b, d) = columns
    return a * d - b * c


def solve(matrix, rhs):
    return tuple(
        F(determinant([rhs if j == i else col for j, col in enumerate(matrix)]),
          determinant(matrix))
        for i in range(len(matrix))
    )


def slope(columns, derivatives):
    return sum(
        determinant([derivatives[j] if j == i else col for j, col in enumerate(columns)])
        for i in range(len(columns))
    )


def crossing(name, common, extras, labels, expected):
    # Coordinates are top directions first, followed by the omitted direction.
    k = len(common)
    data = common + extras
    rows = list(zip(*data, strict=True))
    assert len(rows) == k + 1 and set(labels) == {1, 2}
    gap = [[dot(row, col) for col in rows[:-1]] for row in rows[:-1]]
    bottom = dot(rows[-1], rows[-1])
    assert bottom > 0 and all(dot(row, rows[-1]) == 0 for row in rows[:-1])
    for j in range(k):
        gap[j][j] -= bottom
    assert gap[0][0] > 0 and determinant(gap) > 0
    g = tuple(sum(v[i] * v[-1] for v, t in zip(data, labels, strict=True) if t == 2)
              for i in range(k))
    assert any(g)
    u = solve(gap, g)
    assert tuple(dot(row, u) for row in gap) == g
    top = [v[:-1] for v in data]
    derivative = [tuple(y * v[-1] for y in u) for v in data]
    assert determinant(top[:k]) == 0
    delta = slope(top[:k], derivative[:k])
    assert delta == expected
    if name == "split common":
        # Use the last column as common and the second column as extra.
        original = [top[0], top[-1]]
        assert determinant(original) == 6
        coords = solve(original, top[1])
        assert coords == (-1, 0)
        change = tuple(a + b for a, b in zip(derivative[1], derivative[0], strict=True))
        coordinate_slope = solve(original, change)[1]
        assert coordinate_slope == delta / determinant(original)
        assert abs(coordinate_slope) == F(1, 10)
    print(f"{name:12} {''.join(map(str, labels)):<4} {bottom:>2} "
          f"{determinant(gap):>4} {str(delta):>6}")


def count(k, d, c, e, tall):
    if not tall:
        return "static"
    if 0 < e < d:
        return "split extras"
    if 0 < c < k:
        return "split common"
    if k > 1 and d > 1:
        return "separate"
    return "safe tall"


def main():
    print("block        task  h  gap  slope")
    for a, b in ((1, 2), (2, 1)):
        for t in (1, 2):
            crossing("split extras", [(0, 1)], [(2, 1), (2, -1)], [t, a, b],
                     F(2 * (a - b), 5))
            crossing("split common", [(2, 0, 1), (-2, 0, 1)], [(1, 3, 0)], [a, b, t],
                     F(3 * (b - a), 5))
        crossing("separate", [(2, 0, 1), (3, 0, 0)], [(-2, 0, 1), (1, 3, 0)],
                 [a, a, b, b], F(18 * (a - b), 103))
    print("small row replacement minor 6, coordinates (-1, 0), |slope| 1/10")

    # Two exceptional rank-one classes at price 1.
    total = [0, 0]
    for x, y, j in [((1, 0), (0, 2), 1), ((2, 1), (2, -1), 0)]:
        assert x[0] * x[1] + y[0] * y[1] == 0
        assert x[j] ** 2 + y[j] ** 2 > x[1 - j] ** 2 + y[1 - j] ** 2
        assert (x[j] == 0) == (j == 1)
        for i, v in enumerate((x, y)):
            total[i] += v[1 - j] ** 2
    assert total == [2, 1]
    print("exceptional safe count, excess losses", *total)

    frequencies = {}
    for k, d in product(range(1, 7), repeat=2):
        for c, e, tall in product(range(k + 1), range(d + 1), (False, True)):
            if c + e in (0, k + d):
                continue
            case = count(k, d, c, e, tall)
            safe = not tall or (min(k, d) == 1 and (c, e) in ((0, d), (k, 0)))
            assert safe == (case in ("static", "safe tall"))
            frequencies[case] = frequencies.get(case, 0) + 1
    print("local count patterns with k,d in [1,6]", sum(frequencies.values()))
    for case, n in sorted(frequencies.items()):
        print(f"{case:12} {n:4}")


if __name__ == "__main__":
    main()
