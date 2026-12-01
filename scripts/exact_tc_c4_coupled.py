#!/usr/bin/env python3
"""Exact rational replay for fixed unit-ternary rounding of two 2 by 2 factors."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt


HALF = F(1, 2)
QUARTER = F(1, 4)
TWO_J = (2, 2, 2, 2)
TWO_I = (2, 0, 0, 2)
ONE_LOWER_DIAGONAL = (2, 1, 1, 1)
ONE_UPPER_DIAGONAL = (1, 1, 1, 2)
CHART = (1, 1, F(3, 2), 0)
SWAP = (0, 1, 1, 0)


def scale(s, a):
    return tuple(s * x for x in a)


def transpose(a):
    return a[0], a[2], a[1], a[3]


def multiply(a, b):
    u, v, w, x = a
    y, z, s, t = b
    return u*y + v*s, u*z + v*t, w*y + x*s, w*z + x*t


def determinant(a):
    return a[0]*a[3] - a[1]*a[2]


def inverse(a):
    return scale(F(1) / determinant(a), (a[3], -a[1], -a[2], a[0]))


def squared_error(a, z):
    return sum((x-y)**2 for x, y in zip(a, z))


def rounded(a):
    return tuple(1 if x > HALF else -1 if x < -HALF else 0 for x in a)


def check_factors(target, x, y, code):
    assert determinant(x) and determinant(y)
    assert multiply(x, y) == target
    assert multiply(rounded(x), rounded(y)) == code


def full_positive_cell(target):
    """Exact comparison on the positive diagonal-dominant sector proved in the note."""
    a, b, c, d = target
    assert min(a, d) > max(b, c) and min(b, c) > 0
    difference = 4*b*c - a - d
    return difference > 0 and difference**2 > 4*determinant(target)


def rational_full_cell_factors(target):
    """Approximate the constructive square root, then check all rational inequalities."""
    assert full_positive_cell(target)
    a, b, c, d = target
    det = determinant(target)
    for bits in (4, 8, 16, 32, 64, 128, 256):
        denominator = 2**bits
        det_scaled = det * denominator**2
        root = F(isqrt(det_scaled.numerator // det_scaled.denominator), denominator)
        minimum = HALF + F(1, denominator)
        x = (minimum*(a+root)/c, minimum,
             minimum, minimum*(d+root)/b)
        y = multiply(inverse(x), target)
        if min(y) > HALF:
            check_factors(target, x, y, TWO_J)
            return x, y
    raise AssertionError("rational factor precision insufficient")


def make_alphabet():
    codes = list(product((-1, 0, 1), repeat=4))
    alphabet = defaultdict(list)
    for u, v in product(codes, repeat=2):
        alphabet[multiply(u, v)].append((u, v))
    return dict(alphabet)


def in_range_optimum(target, alphabet):
    a, b, c, d = target
    assert F(3, 2) < min(a, d) <= max(a, d) <= 2
    assert 1 < min(b, c) <= max(b, c) < F(3, 2)
    direct = ONE_LOWER_DIAGONAL if a >= d else ONE_UPPER_DIAGONAL
    ej, e1 = squared_error(target, TWO_J), squared_error(target, direct)
    assert e1 - ej == 2*min(a, d) + 2*(b+c) - 9
    distances = {z: squared_error(target, z) for z in alphabet}
    assert min(distances.values()) == min(ej, e1)
    assert min(v for z, v in distances.items() if z != TWO_J) == e1
    x = CHART if a >= d else multiply(SWAP, CHART)
    if a >= d:
        y = multiply(inverse(x), target)
    else:
        # Applying row/column reversal to a target reverses both external factors.
        reversed_target = multiply(multiply(SWAP, target), SWAP)
        y = multiply(multiply(inverse(CHART), reversed_target), SWAP)
    check_factors(target, x, y, direct)
    if ej < e1 and full_positive_cell(target):
        rational_full_cell_factors(target)
        attainable = ej
    else:
        attainable = e1
    for z, error in distances.items():
        if error < attainable:
            assert z == TWO_J and not full_positive_cell(target)
            assert len(alphabet[z]) == 4
    return min(ej, e1), attainable


def symmetric_ray(m, alphabet):
    target = (m, F(2), F(2), m)
    assert m > 2
    unrestricted = squared_error(target, TWO_J)
    assert min(squared_error(target, z) for z in alphabet) == unrestricted
    if m < F(17, 4):
        rational_full_cell_factors(target)
        return unrestricted, unrestricted
    assert not full_positive_cell(target)
    if m <= 5:
        x = (1, 1, F(7, 2), 0)
        code = (2, 2, 1, 1)
    else:
        x = (1, 1, 1, -1)
        code = TWO_I
    check_factors(target, x, multiply(inverse(x), target), code)
    attainable = squared_error(target, code)
    assert attainable == unrestricted + min(8, 2*m - 2)
    assert min(squared_error(target, z) for z in alphabet if z != TWO_J) == attainable
    return unrestricted, attainable


def matched_pair(e, alphabet):
    m, s = F(97, 50), F(13, 10)
    u = m+s
    k = (m+e, s, s, m-e)
    o = scale(1/(u*u+e*e), (u*u-e*e, -2*u*e, 2*u*e, u*u-e*e))
    l = multiply(o, k)
    assert multiply(transpose(o), o) == (1, 0, 0, 1)
    assert multiply(transpose(k), k) == multiply(transpose(l), l)
    assert sum(k) == sum(l)
    assert k[0]+k[1] == l[2]+l[3] and k[2]+k[3] == l[0]+l[1]
    assert full_positive_cell(k) and not full_positive_cell(l)
    ku, ka = in_range_optimum(k, alphabet)
    lu, la = in_range_optimum(l, alphabet)
    assert ku == ka == lu < la
    return k, l, ku, la


def adjacent_code_obstruction(e, alphabet):
    assert 0 < e <= F(1, 20)
    a, b, c, d = F(3, 2)+e, F(3, 2)-e, F(3, 2)-e, HALF+e
    target = a, b, c, d
    assert determinant(target) < 0 and 14*e+8*e**2 < 1-2*e
    code = (2, 1, 1, 1)
    identity = (1, 0, 0, 1)
    check_factors(target, identity, target, (1, 1, 1, 1))
    unrestricted = squared_error(target, code)
    attainable = squared_error(target, (1, 1, 1, 1))
    assert unrestricted == 4*(HALF-e)**2
    assert attainable == unrestricted + 2*e
    distances = {z: squared_error(target, z) for z in alphabet}
    assert sorted(set(distances.values()))[:2] == [unrestricted, attainable]
    assert [z for z in distances if distances[z] == unrestricted] == [code]
    # All code pairs come from the canonical pair by signed inner permutation.
    canonical = (1, 1, 1, 0)
    signed_permutations = [(i, 0, 0, j) for i, j in product((-1, 1), repeat=2)]
    signed_permutations += [(0, i, j, 0) for i, j in product((-1, 1), repeat=2)]
    orbit = {(multiply(canonical, h), multiply(transpose(h), canonical))
             for h in signed_permutations}
    assert set(alphabet[code]) == orbit
    return unrestricted, attainable


def reviewed_solver_witnesses(alphabet):
    """Certify the exact optima in the three archived solver timeout cases."""
    x = (F(3, 5), F(3, 5), 1, 0)
    code = (2, 1, 1, 0)
    for entries, loss in (
        (("13/8", "3/2", "11/8", "1/4"), F(19, 32)),
        (("7/4", "3/2", "3/2", "1/4"), F(5, 8)),
        (("2", "5/8", "5/8", "1/8"), F(19, 64)),
    ):
        target = tuple(map(F, entries))
        y = multiply(inverse(x), target)
        check_factors(target, x, y, code)
        assert squared_error(target, code) == loss
        assert all(squared_error(target, other) > loss for other in alphabet if other != code)
        yield target, x, y, code, loss


def main():
    alphabet = make_alphabet()
    assert len(alphabet) == 313 and sum(map(len, alphabet.values())) == 6561
    assert len(alphabet[TWO_J]) == 4
    for z in alphabet:
        if z[0] == z[3] == 2:
            assert z[1] == z[2] and z[1] in (-2, 0, 2)
        if z[1] == z[2] == 2:
            assert z[0] == z[3] and z[0] in (-2, 0, 2)
    print("Alphabet verified: 313 outputs, 6,561 code pairs, 4 pairs for 2J.")

    for m, s, expected in (
        (F(39, 20), F(13, 10), (F(197, 200), F(217, 200))),
        (F(79, 40), F(13, 10), (F(157, 160), F(181, 160))),
        (F(2), F(13, 10), (F(49, 50), F(59, 50))),
    ):
        target = (m, s, s, m)
        result = in_range_optimum(target, alphabet)
        assert result == expected
        print(f"In-range symmetric M={m}, S={s}: {result[0]} -> {result[1]}.")

    samples = 0
    strict = 0
    for a, d in product(map(F, ("19/10", "39/20", "79/40", "2")), repeat=2):
        for b, c in product(map(F, ("5/4", "13/10", "4/3")), repeat=2):
            lower, actual = in_range_optimum((a, b, c, d), alphabet)
            strict += lower < actual
            samples += 1
    print(f"Four-dimensional region: {samples} exact cases, {strict} strict gaps.")

    for m in map(F, ("201/100", "3", "4", "4249/1000", "17/4", "9/2",
                     "4999/1000", "5", "6", "25", "1000")):
        symmetric_ray(m, alphabet)
    print("S=2 ray: all 11 exact cases agree with the three branches.")

    for e in map(F, ("1/997", "1/500", "1/100", "1/70", "1/50")):
        k, l, lower, actual = matched_pair(e, alphabet)
        if e == F(1, 50):
            assert lower == F(247, 250) and actual == F(278301, 262450)
            assert actual-lower == F(47501, 656125)
            x = scale(F(1, 100000), (130767, 50001, 50001, 129228))
            check_factors(k, x, multiply(inverse(x), k), TWO_J)
    print(f"Five in-range Gram-matched pairs verified. At e=1/50: {lower} -> {actual}.")

    for e in map(F, ("1/1000", "1/123", "1/40", "1/20")):
        lower, actual = adjacent_code_obstruction(e, alphabet)
    assert (lower, actual) == (F(81, 100), F(91, 100))
    print("Componentwise-closest code obstruction verified: 81/100 -> 91/100 at e=1/20.")

    # An earlier overload example has a smaller orientation denominator.
    k = scale(F(9, 8), (5, 2, 2, 4))
    o = scale(F(1, 85), (84, -13, 13, 84))
    l = multiply(o, k)
    assert multiply(transpose(k), k) == multiply(transpose(l), l) and sum(k) == sum(l)
    assert full_positive_cell(k) and not full_positive_cell(l)
    p = (9, 2, 2, 8)
    check_factors(k, scale(F(9, 35), p), scale(F(35, 136), p), TWO_J)
    y = (1, 0, 1, 2)
    code = (2, 1, 2, 1)
    check_factors(l, multiply(l, inverse(y)), y, code)
    assert squared_error(k, TWO_J) == squared_error(l, TWO_J) == F(1249, 64)
    assert min(squared_error(l, z) for z in alphabet if z != TWO_J) == F(142357, 5440)
    assert squared_error(l, code) == F(142357, 5440)
    print("Overload Gram-matched pair verified: 1249/64 -> 142357/5440.")
    for target, _, _, _, loss in reviewed_solver_witnesses(alphabet):
        print(f"Reviewed solver case {', '.join(map(str, target))}: exact attained loss {loss}.")


if __name__ == "__main__":
    main()
