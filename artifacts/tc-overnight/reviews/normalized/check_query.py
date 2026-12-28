"""Independent analytic oracles for the arbitrary-query tests. Run from tc-overnight."""

import sys
from fractions import Fraction as Q
from itertools import product

from check import contrast, dot, signed_square, times

sys.path.insert(0, "t/theory")
from normalized_query import cutoff_bounds
from normalized_ratio import universal_pair


def cutoff_oracle():
    # Normalize the head lengths to one. For nonnegative a the lower
    # endpoint is a corner. Optimize the upper endpoint over u first.
    levels = [Q(0), Q(1, 4), Q(1, 2), Q(1), Q(5, 2)]
    cases = 0
    for a, E, T in product(levels[:-1], levels, levels):
        low = signed_square(a - E*T) / ((1 + E**2) * (1 + T**2))
        if T <= a*E:
            high = (a**2 + T**2) / (1 + T**2)
        elif E <= a*T:
            high = (a**2 + E**2) / (1 + E**2)
        else:
            high = (a + E*T)**2 / ((1 + E**2) * (1 + T**2))
        for sign in (-1, 1):
            # Undo normalization for unequal head norms 3 and 2.
            got = cutoff_bounds(Q(9), Q(4), sign * 6*a, 3*E, 2*T)
            assert got == ((low, high) if sign > 0 else (-high, -low))
            cases += 1
    print("Signed cutoff extrema", cases, "rectangles")


def checked_pair(data, gap):
    assert universal_pair(*data, strict=True) == (gap > 0)
    assert universal_pair(*data, strict=False) == (gap >= 0)


def pair_oracles():
    # Opposite binary residuals, scaled by -8. The norm ratio is forced.
    h = Q(32, 22275)
    for c in (Q(0), Q(1, 12), Q(1, 11), Q(1, 10), Q(1)):
        T = 8*c/45
        data = (Q(128, 81), Q(2, 81), 8*h, -h, 64*T*T, T*T, -8*T*T, Q(4, 45)**2)
        checked_pair(data, 1 - 11*c)
    print("Displaced validation, strict comparison boundary 1/11")

    # For equal head lengths, opposite numerators and equal tangent lengths,
    # projection onto the tangent difference is an exact adverse matrix.
    cases = 0
    for dot_product in (Q(-1), Q(-3, 5), Q(0), Q(3, 5), Q(1)):
        diff2 = 2 - 2*dot_product
        base = 4 / diff2 if diff2 else Q(1)
        for eps in (Q(0), Q(3, 4), Q(1), Q(5, 4)):
            E2 = base * eps
            data = (3, 3, 1, -1, 1, 1, dot_product, E2)
            checked_pair(data, 4 - diff2 * E2)
            cases += 1
    print("Equal tangent lengths", cases, "strict and weak pairs")

    # The second key has its maximum 5/4 in the interior at length 3/4.
    for shift in (-Q(1, 10**12), Q(0), Q(1, 10**12)):
        data = (1, 1, Q(5, 4) + shift, 1, 0, 4, 0, Q(9, 16))
        checked_pair(data, shift)
    print("Interior equality and two perturbations of size 1/10^12")


def coordinate_extension():
    # W has rows (0,-1,0), (0,0,-1), (0,1,1). All inputs have h = e1.
    # The first two tangent columns are orthonormal. The head map is
    # isometric to the residual itself. The validation label is the first.
    H = (times(Q(1, 3), (-2, 1, 1)), times(Q(1, 3), (1, -2, 1)))
    b = [(-1, 0), (0, 1), (Q(3, 5), Q(4, 5)), (Q(4, 5), -Q(3, 5)), (0, 1), (1, 0)]
    for i in range(0, 6, 2):
        assert dot(b[i], b[i+1]) == 0
        assert dot(b[i], b[i]) == dot(b[i+1], b[i+1]) == 1
    # Validation scale five, actual query body length three. Split into
    # the beta coordinate and a residual, then use the full query radius.
    rows = [H[i % 2] + u + (0, 0) for i, u in enumerate(b)]
    lifted = [H[i % 2] + (Q(3, 5)*x, Q(4, 5)*x, y, 0)
              for i, (x, y) in enumerate(b)]
    q, q2 = H[0] + (3, 0, 0, 0), H[0] + (5, 0, 0, 0)
    assert [dot(q, g) for g in rows] == [dot(q2, g) for g in lifted]
    for i, j in product(range(6), repeat=2):
        assert dot(rows[i], rows[j]) == dot(lifted[i], lifted[j])
    # All head norms agree and all full norms agree.
    S = sorted(range(6), key=lambda i: -dot(H[0], rows[i][:3]))[:2]
    F = sorted(range(6), key=lambda i: -dot(q, rows[i]))[:2]
    assert S == [0, 2] and F == [5, 2]
    x, y = contrast(rows, S), contrast(rows, F)
    assert dot(y[:3], y[:3]) == 0 and dot(y, y) > 0
    assert dot(x, y) == -Q(11, 45)
    assert dot(contrast(lifted, S), contrast(lifted, F)) == dot(x, y)
    print("Interior validation radius, centered dot", dot(x, y))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The independent checks require assertions")
    cutoff_oracle()
    pair_oracles()
    coordinate_extension()
