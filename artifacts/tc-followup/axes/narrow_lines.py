"""Verify the width-two constructions and pointwise inequalities over the rationals."""

from fractions import Fraction as F
from itertools import product


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in transpose(b))
                 for row in a)


def draw(bits):
    # Magnitudes of the first, second weight rows and first, second input columns.
    a, b, c, e, f, g, h, i = bits
    return ((a, b), (-c, e)), ((f, -h), (g, i))


def pattern_test():
    count = [0, 0]
    for bits in product([0, 1], repeat=8):
        z = multiply(*draw(bits))
        success = z[0][0]
        if z != ((success, 0), (0, 0)) or success not in (0, 1):
            continue
        count[success] += 1
        for j in range(2):
            a, f = bits[j], bits[j+4]
            v, w = bits[3-j], bits[7-j]
            assert v*w == 0
            assert v + w + success <= 1 + a + f - a*f
    assert count == [51, 18]
    print(f"binary support after the necessary signs, failures={count[0]} successes={count[1]}")


def mean(items):
    return tuple(tuple(sum(p*m[i][j] for p, m in items) for j in range(2))
                 for i in range(2))


def coeffs(k):
    rho, sigma = F(2*k, k*k+1), F(k*k-1, k*k+1)
    assert rho*rho + sigma*sigma == 1 and 0 < rho <= F(1, 12)
    return rho, sigma


def construct(k, t):
    rho, sigma = coeffs(k)
    h, d = t*t, t*t/2
    g = (sigma*t/2-rho*d, sigma*t/2+rho*d)
    r, s = 1-h, h-F(1, 2)
    X = ((F(1, 2), F(1, 2)), (-t/2, t/2))
    Y = ((d, -g[0]), (d, g[1]))
    target = ((d, rho*d), (0, sigma*d))
    assert multiply(X, Y) == target
    outcomes = [(r, (0, 0, 1, 1, 0, 0, 0, 0))]
    for i in (0, 1):
        outcomes.append((r/2, (1, 1, 0, 0, 1-i, i, 1, 1)))
        base = [0]*8
        base[i] = base[i+4] = 1
        j = 1-i
        u, v = t/2-r, g[j]-r
        for prob, pos in [(u, 2+j), (v, 6+j), (s-u-v, None)]:
            bits = base.copy()
            if pos is not None:
                bits[pos] = 1
            outcomes.append((prob, bits))
    assert all(p >= 0 for p, _ in outcomes) and sum(p for p, _ in outcomes) == 1
    draws = [(p, *draw(bits)) for p, bits in outcomes]
    assert X == mean([(p, u) for p, u, _ in draws])
    assert Y == mean([(p, v) for p, _, v in draws])
    assert all(multiply(u, v) in (((1, 0), (0, 0)), ((0, 0), (0, 0)))
               for p, u, v in draws if p > 0)
    # Reflect and exchange private columns in mode two. Apply both changes
    # explicitly, including to the real centers, then restore each draw.
    identity = ((1, 0), (0, 1))
    reflection = ((rho, sigma), (sigma, -rho))
    assert multiply(reflection, reflection) == identity
    restored = []
    for left, order in [(identity, identity), (reflection, ((0, 1), (1, 0)))]:
        assert multiply(multiply(left, target), order) == target
        for p, u, v in draws:
            z = multiply(multiply(left, multiply(u, v)), order)
            restored.append((p/2, z))
    assert mean(restored) == target
    for j in range(2):
        mse = sum(p*(z[i][j]-target[i][j])**2 for p, z in restored for i in range(2))
        assert mse == d-d*d
    print(f"k_parameter={k} rho={rho} d={d} attainable, either floor={mse} modes=2")


def exclude(k, d):
    rho, sigma = coeffs(k)
    delta = (1+rho)/sigma-1
    assert delta == F(2, k-1)
    assert d*sigma > F(1, 3)
    # 2t_delta² + 2t_delta = 3 + 2delta, so t_delta² < 2d
    # iff 2 sqrt(2d) > 3 + 2delta - 4d.
    rhs = 3 + 2*delta - 4*d
    assert rhs > 0 and rhs*rhs < 8*d
    print(f"k_parameter={k} rho={rho} d={d} excluded, projection test={2*d<=1}")


if __name__ == "__main__":
    pattern_test()
    for param, t, bad in [(200, F(4, 5), F(7, 20)),
                          (2000, F(41, 50), F(339, 1000)),
                          (200000, F(82287, 100000), F(33857, 100000))]:
        construct(param, t)
        exclude(param, bad)
