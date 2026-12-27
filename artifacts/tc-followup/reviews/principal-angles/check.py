"""Small exact witnesses for the two budget arguments. Uses the standard library."""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import total_ordering


@total_ordering
@dataclass(frozen=True, eq=False)
class RootTwo:
    """A rational pair represents rational + radical * sqrt(2)."""

    rational: Q = Q(0)
    radical: Q = Q(0)

    @staticmethod
    def coerce(value):
        if isinstance(value, RootTwo):
            return value
        return RootTwo(Q(value))

    def __add__(self, other):
        value = self.coerce(other)
        return RootTwo(self.rational + value.rational, self.radical + value.radical)

    __radd__ = __add__

    def __neg__(self):
        return RootTwo(-self.rational, -self.radical)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        value = self.coerce(other)
        return RootTwo(
            self.rational * value.rational + 2 * self.radical * value.radical,
            self.rational * value.radical + self.radical * value.rational,
        )

    __rmul__ = __mul__

    def __eq__(self, other):
        value = self.coerce(other)
        return self.rational == value.rational and self.radical == value.radical

    def __lt__(self, other):
        diff = self - other
        a, b = diff.rational, diff.radical
        if b == 0:
            return a < 0
        if b > 0:
            return a < 0 and a * a > 2 * b * b
        return a <= 0 or a * a < 2 * b * b

    def __abs__(self):
        return -self if self < 0 else self


def dot(row, other):
    return sum(x * y for x, y in zip(row, other, strict=True))


def column(scalar, values):
    return tuple(scalar * value for value in values)


def loss_with_identity(columns):
    """Integrate the adjacent input decode for one shared uniform on [0,1]."""
    entries = [value for col in columns for value in col]
    assert all(abs(value) <= 1 for value in entries)
    cuts = sorted([0, 1] + [abs(value) for value in entries])
    means = [0] * len(entries)
    total = 0
    for lo, hi in zip(cuts, cuts[1:]):
        if hi == lo:
            continue
        for i, value in enumerate(entries):
            draw = (1 if value > 0 else -1) if abs(value) >= hi else 0
            means[i] += (hi - lo) * draw
            total += (hi - lo) * (draw - value) * (draw - value)
    assert means == entries
    assert total == sum(abs(x) - x * x for x in entries)
    return total


def audit_end_arcs():
    big = (Q(3, 5), Q(4, 5))
    small = (Q(24, 25), Q(7, 25))
    turn = (Q(99, 101), Q(20, 101))
    assert all(dot(v, v) == 1 for v in (big, small, turn))
    c, s = small
    cos_t, sin_t = turn
    residual = (c * cos_t + s * sin_t, s * cos_t - c * sin_t)
    assert residual == (Q(2516, 2525), Q(213, 2525))
    first_small = (*residual, 0, 0)
    second_small = (cos_t, -sin_t, 0, 0)
    charge = sum(big) - 1
    for first_big, second_big, expected in (
        (big, (1, 0), (Q(1214, 2525), Q(18, 101))),
        ((1, 0), big, (Q(204, 2525), charge + Q(18, 101))),
    ):
        first = [first_small, (0, 0, *first_big)]
        second = [second_small, (0, 0, *second_big)]
        assert dot(*first) == dot(*second) == 0
        assert dot(first[0], second[0]) == small[0]
        assert dot(first[1], second[1]) == big[0]
        assert (loss_with_identity(first), loss_with_identity(second)) == expected
    root = RootTwo(0, Q(1, 2))
    first = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1)]
    second = [(1, 0, 0, 0), (0, root, root, 0)]
    assert dot(second[1], second[1]) == 1
    assert loss_with_identity(first) == 0
    assert loss_with_identity(second) == RootTwo(-1, 1)
    print("End-arc pairs (1214/2525, 18/101) and (204/2525, 2/5 + 18/101)")
    print("Threshold ranks 3 and 2 with one common line and a tied pivot at sqrt(2)-1")


def forty_five_degrees():
    root = RootTwo(0, 1)
    w = root - 1
    a = 4
    r = Q(13, 4) * w
    gain = root * Q(1, 13)
    assert 1 < r < 2
    assert r * Q(4, 13) == w
    assert gain == w - (root * Q(12, 13) - 1)
    assert 3 * gain < w < a * gain

    # The two active heavy lines meet at pi/4. Their light lines do likewise.
    heavy1 = (root * Q(23, 34), -root * Q(7, 34), 0, 0)
    heavy2 = (Q(15, 17), Q(8, 17), 0, 0)
    light1 = (0, 0, root * Q(1, 2), root * Q(1, 2))
    light2 = (0, 0, 1, 0)
    assert all(dot(v, v) == 1 for v in (heavy1, heavy2, light1, light2))
    assert dot(heavy1, heavy2) == dot(light1, light2) == root * Q(1, 2)
    s1, s2 = Q(1, 4), Q(1, 2)
    first = [column(s1 * a, heavy1), column(s1, light1)]
    second = [column(s2 * r, heavy2), column(s2, light2)]
    floor1 = sum(x - x * x for x in (s1 * a, s1))
    floor2 = sum(x - x * x for x in (s2 * r, s2))
    e1 = w + a * (root * Q(15, 17) - 1)
    e2 = w * Q(39, 34)
    assert w < e2 < r * w
    assert loss_with_identity(first) == floor1 + s1 * e1
    assert loss_with_identity(second) == floor2 + s2 * e2
    print("At 45 degrees A=4 satisfies priority and A=3 fails at B=w")
    print("At 45 degrees B=39*(sqrt(2)-1)/34 gives E1=77*sqrt(2)/17-5")


def acute_range():
    # The angle inequality at the lower endpoint and all rational safety margins.
    assert Q(8**2, 10) < (Q(13, 100) + Q(12, 5))**2
    assert Q(5, 37) > Q(13, 100) and Q(36, 275) > Q(13, 100)
    assert 12**2 > 74 * (1 + Q(39, 100))**2
    assert 5**2 > 74 * (1 - Q(13, 20)**2)**2
    assert 5**2 > 74 * (Q(5, 4)**2 - 1)**2
    assert Q(5, 11) * Q(39, 100) / (2 * Q(13, 20)) == Q(3, 22)
    assert Q(13, 100) - Q(45, 1936) + Q(2, 275) < Q(3, 25)

    a, r = Q(21, 10), Q(2)
    w = Q(2, 5)
    s1, s2 = Q(10, 21), Q(1, 2)
    heavy1 = (Q(15, 17), Q(8, 17), 0, 0)
    heavy2 = (Q(84, 85), Q(-13, 85), 0, 0)
    light1 = (0, 0, 1, 0)
    light2 = (0, 0, Q(4, 5), Q(3, 5))
    assert all(dot(v, v) == 1 for v in (heavy1, heavy2, light1, light2))
    assert dot(heavy1, heavy2) == dot(light1, light2) == Q(4, 5)
    first = [column(s1 * a, heavy1), column(s1, light1)]
    second = [column(s2 * r, heavy2), column(s2, light2)]
    floor1 = sum(x - x * x for x in (s1 * a, s1))
    floor2 = sum(x - x * x for x in (s2 * r, s2))
    e1 = (loss_with_identity(first) - floor1) / s1
    b = (loss_with_identity(second) - floor2) / s2
    assert (e1, b) == (Q(63, 85), Q(58, 85)) and w < b < r * w
    y = b / r
    radicand = 2 - (1 + y)**2
    threshold = ((e1 - w) / a + 1 - Q(3, 5) * (1 + y)) / Q(4, 5)
    assert threshold > 0 and radicand > threshold**2
    print("At the 3-4-5 angle B=58/85 gives E1=63/85 with the other candidate strictly larger")
    print("All acute-angle endpoint and margin comparisons passed")


if __name__ == "__main__":
    audit_end_arcs()
    forty_five_degrees()
    acute_range()
