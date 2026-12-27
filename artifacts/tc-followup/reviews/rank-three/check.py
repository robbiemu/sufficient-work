"""Exact arithmetic for the examples in the accompanying proof review."""

from fractions import Fraction as F


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def gram(vectors):
    return tuple(tuple(dot(x, y) for y in vectors) for x in vectors)


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0])


def plane_costs_squared(rows):
    """Costs when each nonzero planar row in turn points along an axis."""
    costs = []
    for axis in rows:
        numerator = sum(abs(dot(axis, row)) + abs(axis[0] * row[1] - axis[1] * row[0])
                        for row in rows)
        costs.append(F(numerator**2, dot(axis, axis)))
    return tuple(costs)


def check_rank_three_budget():
    # A is the identity. The first product is raw / 100.
    raw = ((50, 0, 0), (1, 2, 0), (1, 1, 2))
    assert gram(raw) == ((2500, 50, 50), (50, 5, 3), (50, 3, 6))
    frobenius_squared = F(sum(dot(row, row) for row in raw), 100**2)
    assert frobenius_squared == F(2511, 10000) < 1
    second_singular = (1, F(1, 2), F(1, 4))
    budget = sum(d - d**2 for d in second_singular)
    assert len(set(second_singular)) == 3 and budget == F(7, 16)

    # Uniform gain from aligning the largest row, as proved in review.md.
    smaller_norm_sum_bound = sum(abs(x) for row in raw[1:] for x in row)
    assert F(25, 9) < 3 < 4
    assert F(50, 3) > 2 * smaller_norm_sum_bound
    plane_rows = [row[1:] for row in raw[1:]]
    assert plane_costs_squared(plane_rows) == (25, F(121, 5))

    # Divide each of these columns by its length to obtain the witness.
    axes = ((1, 0, 0), (0, 1, 2), (0, -2, 1))
    assert gram(axes) == ((1, 0, 0), (0, 5, 0), (0, 0, 5))
    sums = [sum(abs(dot(row, axis)) for row in raw) for axis in axes]
    assert sums == [52, 7, 4]
    constant = F(sums[0], 100) - frobenius_squared
    root_five_coefficient = F(sum(sums[1:]), 5 * 100)
    assert (constant, root_five_coefficient) == (F(2689, 10000), F(220, 10000))
    print("Full-rank second floor 7/16, least first loss (2689 + 220*sqrt(5))/10000")


def check_private_chart():
    rows = ((0, 0, F(21, 4)), (1, 3, 4), (5, -4, 4))
    a, b, last = rows
    assert dot(a, cross(b, last)) != 0
    assert sum(dot(row, row) for row in rows) < 16**2
    # Signs of the three columns in a neighborhood of t=0.
    signs = ((0, 1, 1), (-1, 0, -1), (1, 1, 1))
    A = (6, -2, -6)
    B = (F(375, 4), F(-25, 2), 136, F(111, 2), F(25, 4))
    Q = (25, -12, 18, 12, 25)
    for t in (-2, -1, 0, 1, 2):
        d = 1 + t**2
        z = (1 - t**2, 2 * t, 0)
        v_numerator = cross(b, z)
        w_numerator = tuple(d**2 * bi - dot(b, z) * zi for bi, zi in zip(b, z))
        columns = tuple(tuple(dot(row, axis) for row in rows)
                        for axis in (z, v_numerator, w_numerator))
        if t == 0:
            assert tuple(tuple((x > 0) - (x < 0) for x in col) for col in columns) == signs
        assert columns[0][0] == 0 and columns[1][1] == 0
        numerators = (dot(signs[0], columns[0]),
                      d * dot(signs[1], columns[1]) + dot(signs[2], columns[2]),
                      dot(v_numerator, v_numerator))
        # Five rational evaluations identify each signed polynomial of degree <= 4.
        for coeffs, value in zip((A, B, Q), numerators, strict=True):
            assert sum(coeff * t**i for i, coeff in enumerate(coeffs)) == value

    root = F(5)
    assert root**2 == Q[0]
    a0 = 2 * A[1]
    b0 = 2 * Q[0] * B[1] - B[0] * Q[1]
    assert (a0, b0) == (-4, 500)
    assert a0 * root**3 + b0 == 0
    reciprocal = 1 / root
    first = -Q[1] / (2 * root**3)
    second = 3 * Q[1]**2 / (4 * root**5) - Q[2] / root**3
    cost = A[0] + B[0] * reciprocal
    assert A[1] + B[1] * reciprocal + B[0] * first == 0
    curvature = (2 * A[2] + 2 * B[2] * reciprocal + 2 * B[1] * first
                 + B[0] * second - 2 * cost)
    assert cost == F(99, 4) and curvature == F(-464, 25)
    b_lead = Q[3] * B[4] - 2 * Q[4] * B[3]
    assert (-2 * A[1])**2 * Q[4]**3 - b_lead**2 == -7040000
    print("Private chart t=0, accepted stationary value 99/4, second derivative -464/25")
    print("Squared stationarity polynomial has degree 16 and leading coefficient -7040000")

    # At the parallel choice u=b=e1, the rows e3 and e2+e3 project into its plane.
    assert plane_costs_squared(((0, 1), (1, 1))) == (9, 8)
    print("Parallel private branch, least cost 1 + 2*sqrt(2)")


def check_unequal_budget():
    d_small, d_spare, d_line = F(1, 2), F(3, 4), F(2, 3)
    c_theta, s_theta = F(4, 5), F(3, 5)
    c_x, s_x = F(24, 25), F(7, 25)
    c_delta = c_theta * c_x + s_theta * s_x
    s_delta = s_theta * c_x - c_theta * s_x
    assert (c_delta, s_delta) == (F(117, 125), F(44, 125))
    axes = ((c_delta, 0, s_delta), (0, 1, 0), (-s_delta, 0, c_delta))
    assert gram(axes) == ((1, 0, 0), (0, 1, 0), (0, 0, 1))

    first = ((d_small, 0, 0), (0, d_spare, 0))  # Original columns
    first_cost = sum(abs(dot(axis, col)) for axis in axes for col in first)
    first_loss = first_cost - d_small**2 - d_spare**2
    line = (c_theta, 0, s_theta)
    right = (F(3, 5), F(4, 5))
    private_axes = (right, (-right[1], right[0]))
    assert gram(private_axes) == ((1, 0), (0, 1))
    assert tuple(dot(axis, line) for axis in axes) == (c_x, 0, s_x)
    second_cost = sum(abs(d_line * dot(axis, line) * dot(r, right))
                      for axis in axes for r in private_axes)
    second_loss = second_cost - d_line**2
    floor1 = d_small - d_small**2 + d_spare - d_spare**2
    floor2 = d_line - d_line**2
    assert (floor1, floor2) == (F(7, 16), F(2, 9))
    assert (first_loss - floor1) / d_small == c_delta + s_delta - 1 == F(36, 125)
    assert (second_loss - floor2) / d_line == c_x + s_x - 1 == F(6, 25)
    assert (first_loss, second_loss) == (F(1163, 2000), F(86, 225))
    print("Unequal ranks, interior budget 86/225, least first loss 1163/2000")

    # Switch the amplitudes. At the second floor the projected line has weight 3/4.
    switched = ((d_spare, 0, 0), (0, d_small, 0))
    floor_axes = (line, (0, 1, 0), (-s_theta, 0, c_theta))
    assert gram(floor_axes) == gram(axes)
    assert tuple(dot(axis, line) for axis in floor_axes) == (1, 0, 0)
    switched_loss = (sum(abs(dot(axis, col)) for axis in floor_axes for col in switched)
                     - d_small**2 - d_spare**2)
    beta = c_theta + s_theta - 1
    assert floor1 + d_small * beta == F(51, 80)
    assert switched_loss == floor1 + d_spare * beta == F(59, 80)
    assert switched_loss - F(51, 80) == F(1, 10)
    print("Switched amplitudes, second floor 2/9, first optimum 59/80, coarse bound 51/80")

    # Source example at theta=0. The oriented rows have scale 1/(2*sqrt(2)).
    plane = plane_costs_squared(((2, 1), (-2, 1)))
    assert plane == (F(144, 5), F(144, 5))
    assert min(plane) / 8 == F(18, 5) > F(3, 2)**2
    # Source example at the first floor in the rank-three note.
    assert F(3, 5) + F(4, 5) - 1 == F(2, 5) > F(399, 1000)
    print("Both source boundary examples checked")


if __name__ == "__main__":
    check_rank_three_budget()
    check_private_chart()
    check_unequal_budget()
