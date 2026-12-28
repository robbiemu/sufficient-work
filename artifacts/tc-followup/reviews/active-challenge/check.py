"""Exact checks of active-axis using the two decoded cosets."""

from fractions import Fraction as Q
from itertools import pairwise, product
from pathlib import Path
import subprocess
import sys


def prior():
    directory = Path(__file__).resolve().parent.parent / "active-axis"
    result = subprocess.run([sys.executable, "-B", str(directory / "check.py")],
                            cwd=directory.parents[3], capture_output=True, check=True)
    assert result.stdout == (directory / "check.txt").read_bytes() and not result.stderr
    print("active-axis/check.py reproduced the pinned output byte for byte.")


def rectangle(k):
    # Active base word t in [-2,2), alternative t - 4 sign(t).
    # For k >= 0 and z > 0, switch where -2 < t < min(0, kz-2).
    # Split the switch region into a triangle and a rectangle. The
    # opposite region follows by reflection. Negative k reverses z.
    height = Q(5, 2)
    end = min(height, 2 / abs(k)) if k else height
    width = abs(k) * end
    regions = [(width * end / 2, -2 + width / 3, 2 * end / 3),
               (2 * (height - end), -1, (height + end) / 2)]
    xx, r = Q(4, 3), Q(0)
    for area, t, z in regions:
        mass = 2 * area / 20
        xx += mass * (8 * t + 16)
        r += mass * 4 * z
    return xx, r if k >= 0 else -r


def check_rectangle():
    s, rho = Q(4, 3), Q(25, 12)
    for k, extra, cross, loss in [
        (Q(0), 0, 0, Q(881, 144)),
        (Q(3, 5), Q(3, 4), Q(5, 4), Q(50, 9)),
        (Q(1), Q(28, 15), Q(59, 30), Q(24641, 3600)),
    ]:
        xx, r = rectangle(k)
        yy, q = rectangle(-k)
        assert xx == yy == s + extra and r == -q == cross
        assert xx * yy + 2 * r * q + rho**2 == loss
        assert loss >= 2 * s * rho
        print(f"Opposite slopes of magnitude {k} give loss {loss}.")


def words(c):
    # Fine step 2, coarse step 4. Integrate each nearest word over
    # a half of the fine cell, splitting at the pairwise tie.
    mean = second = Q(0)
    for lo, hi, move in [(-1, 0, 2), (0, 1, -2)]:
        cut = min(hi, max(lo, c - Q(move, 2)))
        for left, right in pairwise((lo, cut, hi)):
            mid = Q(left + right, 2)
            jump = min((0, move), key=lambda d: abs(mid + d - c))
            a, b = Q(left + jump), Q(right + jump)
            mean += (b**2 - a**2) / 4
            second += (b**3 - a**3) / 6
    return mean, second


def check_threshold():
    # Z=(u,u), J=(c v,0), skewed independent standardized u,v.
    us = [(2, Q(1, 5)), (Q(-1, 2), Q(4, 5))]
    vs = [(3, Q(1, 10)), (Q(-1, 3), Q(9, 10))]
    m, tau = Q(99, 100), Q(7, 3)
    d = Q(1, 1000)

    def loss(c, shift):
        total = Q(0)
        for (u, pu), (v, pv) in product(us, vs):
            x, xx = words(m + shift * u)
            y, yy = words(-m - shift * v)
            assert x == m + shift * u and y == -m - shift * v
            offset = c * u * v - tau
            total += pu * pv * (xx * yy + 2 * x * y * offset + offset**2)
        return total

    for j in (-1, 0, 1):
        c = m**2 + Q(1, 3) + j * d**2
        assert loss(c, d) - loss(c, 0) == (1 - 2 * j) * d**4
    assert words(1 + d) == words(1) == (1, Q(4, 3))
    print("Near extreme means the excess is 3, 1 and -1 times 10^-12 across the threshold.")


def check_shared_sign():
    # Unit target. Independent inactive uniforms on [-1,1] add 1/9.
    def loss(x, y):
        m, xx = words(x)
        n, yy = words(y)
        return xx * yy - 2 * m * n + 1 + Q(1, 9)

    assert loss(0, 0) == Q(11, 9)
    assert (loss(-1, -1) + loss(1, 1)) / 2 == Q(8, 9)
    print("A common sign outside the sender contract lowers 11/9 to 8/9 at zero means.")


if __name__ == "__main__":
    assert __debug__
    prior()
    check_rectangle()
    check_threshold()
    check_shared_sign()
