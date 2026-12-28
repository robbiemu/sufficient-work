"""Exact loss pairs of the eight whole-plane designs for the supplied source."""
from fractions import Fraction as F
from itertools import product


FIRST = (F(1), F(1, 2), F(1, 4), F(3, 4))
SECOND = (F(1, 2), F(1, 2), F(1, 4), F(1, 8))


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def multiply(left, right):
    cols = list(zip(*right, strict=True))
    return [[sum(a * b for a, b in zip(row, col, strict=True)) for col in cols]
            for row in left]


def loss_pairs(cosine, sine):
    assert cosine**2 + sine**2 == 1
    weight = identity(8)
    weight[7][7] = 0
    first = [[0] * 4 for _ in range(8)]
    second = [[0] * 4 for _ in range(8)]
    for i in range(3):
        first[2*i][i] = FIRST[i]
        second[2*i][i] = SECOND[i] * cosine
        second[2*i + 1][i] = SECOND[i] * sine
    first[6][3], second[6][3] = FIRST[3], SECOND[3]
    first[7], second[7] = [5] * 4, [-7] * 4
    pairs = set()
    for align_first in product((False, True), repeat=3):
        outer = identity(8)
        for i, chosen in enumerate(align_first):
            if not chosen:
                j = 2*i
                outer[j][j:j+2] = [cosine, sine]
                outer[j+1][j:j+2] = [-sine, cosine]
        gauge = [list(row) for row in zip(*outer, strict=True)]
        assert multiply(outer, gauge) == identity(8)
        gauge[7][7] = 8
        inverse = [row.copy() for row in outer]
        inverse[7][7] = F(1, 8)
        assert multiply(gauge, inverse) == identity(8)
        selector = multiply(multiply(outer, weight), gauge)
        assert selector == weight

        excesses = []
        for private, scales in ((second, SECOND), (first, FIRST)):
            center = multiply(inverse, private)
            assert all(abs(z) <= 1 for row in center for z in row)
            target = multiply(selector, center)
            assert target == multiply(outer, multiply(weight, private))
            # The selector copies the first seven rows. Each adjacent draw at
            # mean z has second moment |z|, and the unused weight row is zero.
            loss = sum(abs(z) - z*z for row in target for z in row)
            floor = sum(s - s*s for s in scales)
            excesses.append(loss - floor)
        pairs.add(tuple(excesses))
    return pairs


def contacts(pairs, price):
    minimum = min(y + price*x for x, y in pairs)
    return {(x, y) for x, y in pairs if y + price*x == minimum}


def main():
    pairs = loss_pairs(F(3, 5), F(4, 5))
    assert len(pairs) == 8
    vertices = [(0, F(7, 10)), (F(1, 5), F(3, 10)), (F(1, 2), 0)]
    for price, vertex in zip([3, F(3, 2), F(1, 2)], vertices, strict=True):
        assert contacts(pairs, price) == {vertex}
    assert contacts(pairs, 2) == set(vertices[:2])
    tied = {(F(3, 10), F(1, 5)), (F(2, 5), F(1, 10))}
    assert contacts(pairs, 1) == set(vertices[1:]) | tied
    midpoint = tuple(F(x+y, 2) for x, y in zip(*vertices[1:], strict=True))
    assert midpoint == (F(7, 20), F(3, 20)) and midpoint not in pairs
    # Using only the two extreme vertices needs this first loss at x = 1/5.
    extreme_chord = vertices[0][1] * (1 - vertices[1][0]/vertices[2][0])
    assert extreme_chord == F(21, 50) > vertices[1][1]
    assert loss_pairs(1, 0) == {(0, 0)}
    assert loss_pairs(0, 1) == {(0, 0)}
    print("whole-plane designs 8; distinct ratios 2; strict-price vertices 3")
    print("vertices (second, first):", " ".join(f"({x},{y})" for x, y in vertices))
    print("tie-only contacts:", " ".join(f"({x},{y})" for x, y in sorted(tied)))
    print("mixed midpoint:", *midpoint)
    print("first excess at 1/5 with extreme vertices only:", extreme_chord)
    print("coincident and perpendicular lines: (0,0)")


if __name__ == "__main__":
    main()
