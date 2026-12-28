"""Exact witnesses for the row argument and both unequal-fold budget intervals."""

from fractions import Fraction as Q

from check import column, dot, loss_with_identity


def row_example():
    first = (Q(99, 101), 0, Q(20, 101), 0, 0, 0)
    second = (0, Q(220, 221), 0, Q(21, 221), 0, 0)
    third = (0, 0, 0, 0, 1, 0)
    fourth = (0, 0, 0, 0, 0, 1)
    frame = [first, second, third, fourth]
    assert all(dot(v, w) == (i == j)
               for i, v in enumerate(frame) for j, w in enumerate(frame))
    rows = list(zip(*frame, strict=True))
    masses = [dot(row, row) for row in rows]
    high = [j for j, x in enumerate(masses) if x > Q(1, 2)]
    assert high == [0, 1, 4, 5]
    low_mass = sum(value for j, value in enumerate(masses) if j not in high)
    assert low_mass == sum(1 - masses[j] for j in high) < Q(1, 2)
    energy = sum(sum(abs(x) for x in row) for row in rows) - len(frame)
    assert energy == Q(18, 101) + Q(20, 221)
    assert (1 + energy)**2 < 2
    # Three equal row masses in a rank-one projector exceed the cutoff.
    assert Q(1, 3) < Q(1, 2) and 3 > 2
    print("Rank-four row excess 18/101 + 20/221 selects high rows 0, 1, 4, 5")


def normalized(first, second, heavy1, heavy2, light1, light2):
    a, s1 = first
    r, s2 = second
    for v in (heavy1, heavy2, light1, light2):
        assert dot(v, v) == 1
    assert all(dot(h, l) == 0 for h in (heavy1, heavy2) for l in (light1, light2))
    results = []
    for factor, scale, heavy, light in ((a, s1, heavy1, light1), (r, s2, heavy2, light2)):
        amplitudes = (factor * scale, scale)
        assert max(amplitudes) <= 1
        floor = sum(x - x*x for x in amplitudes)
        decoded = [column(amplitudes[0], heavy), column(amplitudes[1], light)]
        results.append((loss_with_identity(decoded) - floor) / scale)
    return tuple(results)


def mixed_folds():
    # At p=atan(3/4), A*g(w/2)>w for A=5 is equivalent to 15>4*sqrt(14).
    assert 15**2 > 16 * 14
    heavy1 = (Q(63, 65), Q(16, 65), 0, 0)
    heavy2 = (Q(5, 13), Q(12, 13), 0, 0)
    light1 = (0, 0, Q(4, 5), Q(3, 5))
    light2 = (0, 0, 1, 0)
    assert dot(heavy1, heavy2) == Q(3, 5)
    assert dot(light1, light2) == Q(4, 5)
    costs = normalized((5, Q(1, 5)), (2, Q(1, 2)), heavy1, heavy2, light1, light2)
    assert costs == (Q(96, 65), Q(8, 13))
    assert Q(2, 5) < costs[1] < Q(4, 5)
    print("Mixed ordinary cosines 3/5 and 4/5 give B=8/13 and E1=96/65")


def unequal_folds():
    v, w = Q(6, 25), Q(2, 5)
    a, r = 14, Q(3, 2)
    assert (1 + r*v)**2 < 2
    assert Q(7, 24) + Q(3, 4) > 1 - Q(7, 24) * Q(3, 4)
    x = v / r
    radicand = 1 - 2*x - x*x
    assert radicand == Q(409, 625)
    upper = 1 - ((v+w)/a + Q(7, 25)*x) / Q(24, 25)
    assert upper > 0 and radicand < upper*upper

    for z in (Q(0), Q(1, 3)):
        first = Q(1, 5)*(a-Q(1, 2)) + z*(a*Q(7, 5)-r*Q(24, 25)-Q(3, 5))
        second = Q(1, 10) + z*(Q(3, 5)-r*Q(7, 25))
        cross = -r*Q(17, 25)/2
        assert first == Q(27, 10) + Q(439, 25)*z
        assert second == Q(1, 10) + Q(9, 50)*z and cross == Q(-51, 100)
        assert first*second - cross*cross >= Q(99, 10000) > 0

    heavy1 = (Q(2516, 2525), Q(213, 2525), 0, 0)
    heavy2 = (Q(99, 101), Q(-20, 101), 0, 0)
    light1 = (0, 0, Q(4, 5), Q(3, 5))
    light2 = (0, 0, 1, 0)
    assert dot(heavy1, heavy2) == Q(24, 25)
    assert dot(light1, light2) == Q(4, 5)
    first_task = (a, Q(1, 14))
    second_task = (r, Q(2, 3))
    first_costs = normalized(first_task, second_task, heavy1, heavy2, light1, light2)
    assert first_costs == (w+a*Q(204, 2525), Q(27, 101))
    assert v < first_costs[1] < r*v

    heavy1 = (1, 0, 0, 0)
    heavy2 = (Q(24, 25), Q(-7, 25), 0, 0)
    light1 = (0, 0, Q(15, 17), Q(8, 17))
    light2 = (0, 0, Q(84, 85), Q(-13, 85))
    assert dot(heavy1, heavy2) == Q(24, 25)
    assert dot(light1, light2) == Q(4, 5)
    last_costs = normalized(first_task, second_task, heavy1, heavy2, light1, light2)
    assert last_costs == (Q(6, 17), Q(9, 25) + Q(12, 85))
    assert r*v < last_costs[1] < r*v + w
    print(f"Unequal folds give (E1,B)=({first_costs[0]},{first_costs[1]}) and "
          f"({last_costs[0]},{last_costs[1]})")
    print("Both terminal matrices are positive definite, determinant at zero 99/10000")


if __name__ == "__main__":
    row_example()
    mixed_folds()
    unequal_folds()
