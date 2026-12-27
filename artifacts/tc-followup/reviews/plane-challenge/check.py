"""Independent finite checks of the two-plane converses with exact rationals."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


AXIS = (Q(1), Q(0))
FOLD = (Q(4, 5), Q(3, 5))
SMALL_FOLD = (Q(24, 25), Q(7, 25))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def rotate_rows(rows, i, j, half_tangent):
    t = Q(half_tangent)
    c, s = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
    a, b = rows[i], rows[j]
    rows[i] = [c*x + s*y for x, y in zip(a, b, strict=True)]
    rows[j] = [c*y - s*x for x, y in zip(a, b, strict=True)]


def excess(ratio, directions, width, shared_turns, private_turns):
    """Use the shared identity and inverse left rotation as the inner gauge."""
    rows = [[Q(0)] * width for _ in range(5)]
    for j, (c, s) in enumerate(directions):
        assert c*c + s*s == 1
        weight = ratio if j == 0 else 1
        rows[2*j][j], rows[2*j + 1][j] = weight*c, weight*s
    for turn in shared_turns:
        rotate_rows(rows, *turn)
    columns = [list(col) for col in zip(*rows, strict=True)]
    for turn in private_turns:
        rotate_rows(columns, *turn)
    scale = Q(1) / ratio
    entries = [scale*x for col in columns for x in col]
    assert all(abs(x) <= 1 for x in entries)
    assert dot(entries, entries) == 1 + scale*scale
    loss = sum(abs(x) - x*x for x in entries)
    separate_floor = scale - scale*scale
    return (loss - separate_floor) / scale


def costs(a, r, ordinary, turns, private=((), ())):
    return (excess(a, ordinary, 3, turns, private[0]),
            excess(r, (AXIS, AXIS), 4, turns, private[1]))


def reaches(first, budget, fixed_first, fixed_second, a, r, fold):
    """Test whether an arc contains a point below both rational costs."""
    x, y = (first - fixed_first) / a, (budget - fixed_second) / r
    if min(x, y) < 0:
        return False
    c, s = fold
    w = c + s - 1
    if max(x, y) >= w:
        return True
    u, v = 1 + x, 1 + y
    assert u >= s*v
    return u*u + v*v - 2*s*u*v >= 2*c*c


def rotated_cases():
    # Each ordinary pair is in cosine, sine order. The smaller angle determines the fold.
    mixed = (FOLD[::-1], FOLD)
    cases = (
        ("order tie", Q(13, 6), Q(13, 10), (FOLD, FOLD), "heavy"),
        ("mixed ordinary", Q(5), Q(2), mixed, "heavy"),
        ("swapped priority", Q(2), Q(5), mixed, "light"),
        ("acute", Q(21, 10), Q(2), (FOLD, FOLD), "both"),
        ("unequal folds", Q(14), Q(3, 2), (SMALL_FOLD, FOLD), "heavy"),
    )
    turns = (Q(-1, 5), Q(0), Q(1, 16), Q(1, 5), Q(1, 3))
    # Cross the two reducing planes, then mix an active row with a spare dimension.
    perturbations = ((), ((0, 2, Q(1, 127)), (1, 4, Q(1, 113))))
    private_turns = (((), ()), (((0, 1, Q(1, 131)),), ((0, 3, Q(1, 137)),)))
    for name, a, r, ordinary, order in cases:
        heavy, light = (tuple(sorted(pair, reverse=True)) for pair in ordinary)
        v, w = sum(heavy) - 1, sum(light) - 1
        first_heavy = ((w, 0, a, r, heavy), (0, r*v, 1, 1, light))
        first_light = ((a*v, 0, 1, 1, light), (0, w, a, r, heavy))
        arcs = {"heavy": first_heavy, "light": first_light, "both": first_heavy + first_light}[order]
        count = interior = perturbed_interior = 0
        for ht, lt, common, private in product(turns, turns, perturbations, private_turns):
            shared = ((0, 1, ht), (2, 3, lt)) + common
            first, second = costs(a, r, ordinary, shared, private)
            assert any(reaches(first, second, *arc) for arc in arcs), (name, first, second)
            if v == w:
                for price in (Q(1), a/r):
                    assert first + price*second >= w*(min(1, price) + min(a, price*r))
            count += 1
            if 0 < second < r*v + w and 0 < first < a*v + w:
                interior += 1
                perturbed_interior += bool(common and private[0] and private[1])
        assert perturbed_interior > 0
        print(f"{name} checked {count} rotations, {interior} interior, "
              f"{perturbed_interior} interior with ambient and private mixing")


def priority_boundary():
    ordinary = (FOLD, FOLD)
    r, w = Q(13, 10), Q(2, 5)
    heavy = ((0, 1, Q(1, 5)),)
    light = ((2, 3, Q(1, 3)),)
    for a, expected_heavy, expected_light in (
        (Q(13, 6), Q(13, 15), Q(13, 15)),
        (Q(2), Q(54, 65), Q(52, 65)),
    ):
        assert costs(a, r, ordinary, heavy) == (expected_heavy, w)
        assert costs(a, r, ordinary, light) == (expected_light, w)
    print("At B=2/5 the orders tie at 13/15 for A=13/6 and differ by 2/65 for A=2")
    initial = costs(Q(13, 6), r, ordinary, ())
    whole_heavy = costs(Q(13, 6), r, ordinary, ((0, 1, Q(1, 3)),))
    mix = tuple((3*x + 10*y)/13 for x, y in zip(initial, whole_heavy, strict=True))
    assert mix == (Q(3, 5), w)
    print("The two-mode mixture gives 3/5 at the same tie budget")


def acute_margin():
    assert 64 < 10*(Q(13, 100) + Q(12, 5))**2
    assert 3 > (1 + 2*Q(9, 25))**2 and Q(3, 2) > Q(6, 5)**2
    assert Q(6, 5)*Q(9, 25)**2/2 == Q(243, 3125) > Q(3, 40)
    assert Q(36, 275) - Q(13, 100) == Q(1, 1100)
    assert Q(13, 100) - Q(3, 160) - Q(3, 25) + Q(2, 275) == Q(-13, 8800)
    print("The independent acute bounds give margins 1/1100 and 13/8800")


def root_bounds(n):
    floor = isqrt(n * 10000**2)
    return Q(floor, 10000), Q(floor + 1, 10000)


def mixed_projection():
    # This coordinate is unnormalized. Squared comparisons avoid radicals.
    coordinate = (12, 4, 0, 1)
    heavy = (*FOLD, 0, 0)
    light = (0, 0, *FOLD[::-1])
    length2 = dot(coordinate, coordinate)
    assert length2 == 161 and dot(coordinate, heavy) == coordinate[0] == 12
    assert 2*Q(12**2, length2) - 1 == Q(127, 161) > Q(3, 5)
    residual = [15*l - h for h, l in zip(heavy, light, strict=True)]
    assert dot(coordinate, residual) == 0 and dot(residual, residual) == 226
    assert residual[2] == 9 and Q(9**2, 226) < Q(3, 5)**2
    print("Mixed ordinary angles give residual cosine squared 81/226 below 9/25")

    basis = (coordinate, (-1, 3, 0, 0), (-3, -1, 0, 40), (0, 0, 1, 0))
    assert [dot(row, row) for row in basis] == [161, 10, 1610, 1]
    assert all(dot(row, other) == 0 for i, row in enumerate(basis) for other in basis[:i])
    assert [abs(dot(row, heavy)) for row in basis] == [abs(row[0]) for row in basis]
    assert [abs(dot(row, light)) for row in basis] == [Q(4, 5), 0, 32, Q(3, 5)]
    low, high = zip(*(root_bounds(n) for n in (161, 10, 1610)), strict=True)
    for roots in (low, high):
        u, v, z = roots
        heavy_charge = 12/u + 1/v + 3/z - 1
        light_charge = Q(4, 5)/u + 32/z - Q(2, 5)
        assert Q(1, 3) < heavy_charge < Q(17, 50)
        assert Q(9, 20) < light_charge < Q(47, 100)
    upper_line = (12 + root_bounds(17)[1])/low[0] - 1
    assert upper_line < Q(7, 25) < Q(1, 3)
    lower_second_rows = 12/high[0] + 1/high[1] + 32/high[2] + Q(3, 5) - 2
    assert lower_second_rows > Q(3, 5)
    w = Q(2, 5)
    for a, r in ((9, 10), (10, 9)):
        assert not reaches(w*(1-Q(1, a)), w/r, 0, 0, 1, 1, FOLD)
    assert w < 9*Q(1, 3) < 9*Q(17, 50) < 9*w
    assert w < 10*Q(1, 3) + Q(9, 20) < 10*Q(17, 50) + Q(47, 100) < 10*w
    print("The mixed projection meets both strict interior budgets at A=9 and r=10")


def scope_boundaries():
    # A line spanned by (n,n,1) has no diagonal above one half.
    for n in (1, 10, 100):
        length2 = 2*n*n + 1
        assert Q(n*n, length2) < Q(1, 2) and (2*n+1)**2 > 2*length2
    print("The rank-one family (n,n,1) approaches the row cutoff from above")

    # The sufficient terminal matrix depends on the ordinary orientation.
    z, a, r = Q(1, 3), Q(14), Q(3, 2)
    c, s = FOLD
    ci, si = SMALL_FOLD
    off = -r*(ci-si)/2
    diag1 = (c-s)*(a-Q(1, 2))
    diag2 = (c-s)/2
    assert diag1*diag2-off*off == Q(99, 10000)
    assert a*(c+s)-r*ci-s > 0 and s-r*si > 0
    assert diag2 + z*(s-r*ci) == Q(-9, 50)
    print("Complementing the heavy ordinary angle gives a terminal diagonal of -9/50")


if __name__ == "__main__":
    priority_boundary()
    acute_margin()
    mixed_projection()
    scope_boundaries()
    rotated_cases()
