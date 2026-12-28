"""Small checks for shared-gaussian.md, gaussian-reuse.md and gaussian-angles.md."""

from fractions import Fraction as F
from math import cos, exp, expm1, hypot, log, sin, sqrt

L = log(4.0)
ANGLES = (0, 0.01, 0.2, 0.5, 0.6, 0.8, 0.95, 0.99, 1)
RATES = (0, 0.01, 0.125, 0.25, 0.5, 1, 1.5, 3, 5)
TOL = 2e-11


def b(r):
    return -expm1(-L * r)


def h(c, r):
    # Return H and its derivative with respect to the rate in bits.
    if exp(-L * r) >= (1 - c) / (1 + c):
        return (1 + c) * b(r) / 2, L * (1 + c) * exp(-L * r) / 2
    e = sqrt(1 - c * c) * exp(-L * r / 2)
    return 1 - e, L * e / 2


def optimum(c, r, s):
    if not r or not s:
        return 1.0, 0.0
    low, high = 0.0, 1.0
    for _ in range(64):
        t = (low + high) / 2
        a, d = h(c, r / t)
        y = s / t
        deriv = a * b(y) - (r / t) * d * b(y) - a * y * L * exp(-L * y)
        if deriv > 0:
            low = t
        else:
            high = t
    return high, high * h(c, r / high)[0] * b(s / high)


def best_sum(c, r, s1, s2):
    # Form C directly in an orthonormal basis, then allocate the shared rate.
    u = sqrt(1 - c * c)
    a = b(s1) + c * c * b(s2)
    d = u * u * b(s2)
    off = c * u * b(s2)
    top = (a + d + hypot(a - d, 2 * off)) / 2
    if not top:
        return 0.0
    bot = max(0.0, a + d - top)
    delta = exp(-L * r)
    e = max(delta, sqrt(delta * bot / top))
    return top * (1 - e) + bot * (1 - delta / e)


def check_angles():
    split_count = support_count = 0
    for c in ANGLES:
        for r in RATES:
            for s in RATES:
                bal = h(c, r)[0] * b(s)
                solo = b(r) * b(2 * s) / 2
                t, opt = optimum(c, r, s)
                assert opt + TOL >= max(bal, solo)
                assert abs(best_sum(c, r, s, s) / 2 - bal) < TOL
                for i in range(25):
                    s1 = s * i / 12
                    val = best_sum(c, r, s1, 2 * s - s1) / 2
                    assert val <= max(bal, solo) + TOL
                    split_count += 1
                if r == 0 or s == 0:
                    assert opt == 0
                    continue
                x, y = r / t, s / t
                a, d = h(c, x)
                p, q = d * b(y), a * L * exp(-L * y)
                k = a * b(y) - p * x - q * y
                assert k >= -TOL and abs(p * r + q * s + k - opt) < TOL
                for rx in RATES:
                    for sy in RATES:
                        assert h(c, rx)[0] * b(sy) <= p * rx + q * sy + k + TOL
                        support_count += 1
    print(f"Private splits {split_count}, supporting plane comparisons {support_count}")


def capture(c, a1, a2):
    # Return F and a realizing shared error matrix in the ambient basis.
    u = sqrt(1 - c * c)
    if a2 <= c * c * a1:
        return 1 - a1, (1 - a1, 0, 1)
    if a1 <= c * c * a2:
        return 1 - a2, (1 - c * c * a2, -c * u * a2, 1 - u * u * a2)
    z = max(0, c - sqrt(a1 * a2))
    d1, d2 = 1 - a1, 1 - a2
    det = (d1 * d2 - z * z) / (1 - c * c)
    e = d1, (z - c * d1) / u, (d2 - 2 * c * z + c * c * d1) / (u * u)
    return det, e


def check_capture():
    targets = (0, 0.02, 0.11, 0.25, 0.5, 0.75, 0.96, 0.999)
    feasible = witnesses = 0
    for c in ANGLES:
        u = sqrt(1 - c * c)
        for x in targets:
            for y in targets:
                det, (a, off, d) = capture(c, x, y)
                assert 0 < det <= 1 - max(x, y) + TOL
                assert abs(det - (a * d - off * off)) < TOL
                assert 0 < a <= 1 + TOL and 0 < d <= 1 + TOL
                assert (1 - a) * (1 - d) >= off * off - TOL
                assert 1 - a >= x - TOL
                assert 1 - c * c * a - 2 * c * u * off - u * u * d >= y - TOL
                witnesses += 1
                for j in range(17):
                    v, w = cos(j / 5), sin(j / 5)
                    g1 = x * v * v + y * w * w
                    g2 = x * (c * v + u * w) ** 2 + y * (u * v - c * w) ** 2
                    assert capture(c, g1, g2)[0] >= (1 - x) * (1 - y) - TOL
                    feasible += 1
    print(f"Capture witnesses {witnesses}, feasible matrix comparisons {feasible}")

def log_bounds(z):
    t = (z - 1) / (z + 1)
    assert 0 < t < 1
    lo = sum(2 * t ** j / j for j in range(1, 41, 2))
    return lo, lo + 2 * t ** 41 / (41 * (1 - t * t))


def height(a, ln):
    return (-F(3, 20) + a * ln(F(6, 5))
            + (F(1, 4) - a / 3) * ln(F(5, 2))
            - (F(27, 2) - 20 * a) * (F(1, 10) - F(4, 5) * ln(F(9, 8))))


def check_ordinary():
    assert optimum(1, 1, 1) == (1.0, 9 / 16)
    frac, second = optimum(1, 1, 0.5)
    assert frac < 1 and second > 3 / 8
    print(f"Private rates 1 and 1/2 at R=1, first optimum limits second gain to {3/8:.9f}")
    print(f"Task 2 alone uses fraction {frac:.9f} for gain {second:.9f}")

    # All logarithm coefficients are positive on the two endpoints.
    assert height(F(14, 100), lambda z: log_bounds(z)[0]) > F(60, 10**6)
    assert height(F(15, 100), lambda z: log_bounds(z)[1]) < -F(16, 10**6)
    assert log_bounds(F(4))[1] < F(14, 10)
    assert log_bounds(F(6))[1] < F(18, 10)
    print("Exact logarithm bounds passed at both endpoints and for the positive height")

    a = height(0.0, log) / (height(0.0, log) - height(1.0, log))
    p, w = 0.25 - a / 3, 13.5 - 20 * a
    r1, r2 = 1.0, log(10) / L
    y1, y2 = log(0.75 / a) / L, log(0.9 / a) / L
    z2 = log(0.9 / 0.8) / L
    r, s1, s2 = (r1 + r2) / 2, (y1 + y2) / 2, z2 / 2
    gap = log(b(r2) / b(r1)) / L
    assert 2 * s2 <= gap < 2 * s1
    assert abs(y1 - (s1 - gap / 2)) < TOL and abs(y2 - y1 - gap) < TOL
    g1 = (b(r1) * b(y1) + b(r2) * b(y2)) / 2
    g2 = b(r2) * b(z2) / 2
    assert abs(g1 - (33 / 40 - a)) < TOL and abs(g2 - 1 / 20) < TOL
    heights = []
    for x, y, z in [(r1, y1, 0), (r2, y2, z2)]:
        assert abs(exp(-L * x) * (b(y) + w * b(z)) - p) < TOL
        heights.append(b(x) * (b(y) + w * b(z)) - L * (p*x + a*y + 0.8*w*z))
    assert heights[0] > 0 and abs(heights[0] - heights[1]) < TOL
    print(f"Two active modes at a={a:.9f}, R={r:.9f}, S1={s1:.9f}, S2={s2:.9f}")
    print(f"Gains {g1:.9f} and {g2:.9f}, common priced objective {heights[0]:.9f}")


if __name__ == "__main__":
    check_angles()
    check_capture()
    check_ordinary()
    print("    c      R      S     fraction       loss")
    for rate in (0.25, 1.0, 2.0):
        previous = 0.0
        for corr in (0, 0.5, 1):
            active, gain = optimum(corr, rate, rate)
            assert gain > previous
            previous = gain
            print(f"{corr:5.2f} {rate:6.2f} {rate:6.2f}  {active:11.8f} {1-gain:11.8f}")
