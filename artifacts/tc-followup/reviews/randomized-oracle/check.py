"""Rational controls for a two-reply experiment with adaptive pivot selection."""

from fractions import Fraction as F


def direct_overlap(t):
    # V_i = U_i + t, y = V_1 + V_2. The second reply is 3+2y,
    # y+y*V_2, or y-V_3 on the three successive intervals.
    def marginal(y, shift):
        return max(F(), 2 - abs(y - 2 * shift)) / 4

    def outer(y):
        return min(marginal(y, 0), marginal(y, t))

    def middle(y):
        # Retain (y,V_2) here. The two joint densities are both 1/4
        # on their respective supports. Enforce V_2 and y-V_2 in both.
        lo = max(-1 + t, y - 1)
        hi = min(1, y + 1 - t)
        return max(F(), hi - lo) / 4

    def integrate(func, a, b):
        breaks = (-2 + 2 * t, t, 2 * t)
        knots = sorted({F(a), F(b)} | {x for x in breaks if a < x < b})
        return sum((func(left) + func(right)) * (right - left) / 2
                   for left, right in zip(knots, knots[1:]))

    # On the last branch V_3 is independent of y.
    return (integrate(outer, -2, 0), integrate(middle, 0, 1),
            (1 - t / 2) * integrate(outer, 1, 2))


def pivot_overlap(t):
    # Probability of U_1 >= a, U_2 >= b, U_1 + U_2 <= z in the base cube.
    def cut(a, b, z):
        return sum(sign * max(F(), z - x - y) ** 2
                   for x, y, sign in ((a, b, 1), (a, 1, -1),
                                      (1, b, -1), (1, 1, 1))) / 8

    # Relative to the base inverse chart, the translated inverse subtracts
    # (2t,0,0), (t,t,0), or (2t,0,t) from U according to the branch.
    a, b = -1 + 2 * t, -1 + t
    return (cut(a, -1, 0), cut(b, b, 1) - cut(b, b, 0),
            (1 - t / 2) * (cut(a, -1, 2) - cut(a, -1, 1)))


def prices():
    q, length = F(1, 16), F(1, 8)
    u = 1 - 2 * q * length
    d1 = length**2 / 3
    d2 = 4 * length**2 / 3 - length**3 + length**4 / 5
    m = (1 - u**2) / length
    spend = 2 * ((1 - u**3) / 3 - u * (1 - u**2) / 2) / length
    assert 1 - d2 >= 8 * q
    assert (1 - u)**2 / length + 4 * u * q == m == F(127, 512)
    assert spend / (1 - length) < m
    print(f"d1={d1} d2={d2} switch_spend={spend} price={m/2} regret={m}")


if __name__ == "__main__":
    prices()
    for t in (F(0), F(1, 2), F(1, 3), F(1, 16), F(1, 2**50)):
        masses = direct_overlap(t)
        assert masses == pivot_overlap(t)
        tv = 1 - sum(masses)
        assert tv == 17 * t / 16 - t**2 / 4
        print(f"shift={t} TV={tv} all three branch overlaps agree")
