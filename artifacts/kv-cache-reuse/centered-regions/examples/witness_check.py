"""Exact rational corner and support checks for the partially observed V bound."""
from fractions import Fraction as F
from itertools import product
from math import sqrt
from random import Random
import json
import sys


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def times(w, v):
    return tuple(w * x for x in v)


def exceeds(known_sq, hidden_radius, zq, eps):
    """Whether (sqrt(known_sq)+hidden_radius)/sqrt(zq) > eps exactly."""
    remainder = eps * eps * zq - known_sq - hidden_radius * hidden_radius
    return remainder < 0 or remainder * remainder < 4 * known_sq * hidden_radius * hidden_radius


def less_radicals(first, second):
    """Exactly compare sqrt(a)+b < sqrt(c)+d for nonnegative rational terms."""
    a, b = first
    c, d = second
    if b > d:
        if a >= c:
            return False
        delta = b - d
        diff = c - a - delta * delta
        return diff > 0 and diff * diff > 4 * delta * delta * a
    if b < d:
        if a <= c:
            return True
        delta = d - b
        diff = a - c - delta * delta
        return diff < 0 or diff * diff < 4 * delta * delta * c
    return a < c


def max_pair(pairs):
    best = pairs[0]
    for val in pairs[1:]:
        if less_radicals(best, val):
            best = val
    return best


def closed_support(x, known, hidden, masses):
    mass = sum(masses)
    base = minus(known, times(mass, x))
    return dot(base, base), sum(m * h[2] for m, h in zip(masses, hidden))


def sorted_corners(hidden):
    order = sorted(range(len(hidden)), key=lambda i: hidden[i][2], reverse=True)
    corner = [x[0] for x in hidden]
    yield list(corner)
    for i in order:
        corner[i] = hidden[i][1]
        yield list(corner)


def fixture():
    x = (F(0), F(0), F(1))
    tail = (F(-1), F(-1), F(33, 32))
    values = ((F(1), F(0), F(1)), (F(0), F(1), F(1)))
    radii = (F(3, 32), F(1, 8))
    closed_mass, cap = F(1, 32), F(5, 4)
    open_mid_n = plus(plus(tail, values[0]), values[1])
    mid_z = 3 + closed_mass
    assert times(1 / mid_z, open_mid_n) == x
    true_v = (F(-3, 4), F(-1), F(0))
    assert dot(true_v, true_v) == cap * cap
    qmin = dot(tail, tail) + sum((1 - r) * dot(v, v) for r, v in zip(radii, values)) + closed_mass * cap * cap
    zmin = 1 + sum(1-r for r in radii) + closed_mass
    assert (zmin, qmin) == (F(45, 16), F(6835, 1024))
    exact_sq = (F(25, 128) ** 2) / (zmin * qmin)
    triangle_sq = (sum(radii) + closed_mass * cap) ** 2 / (zmin * qmin)
    assert exact_sq == F(25, 12303) < 1 / F(400) < triangle_sq
    for s in product((-1, 1), repeat=2):
        masses = [1 + si*ri for si, ri in zip(s, radii)]
        z = 1 + sum(masses) + closed_mass
        q = dot(tail, tail) + sum(m * dot(v, v) for m, v in zip(masses, values)) + closed_mass * cap * cap
        known = minus(tail, x)
        for m, v in zip(masses, values):
            known = plus(known, times(m, minus(v, x)))
        base = minus(known, times(closed_mass, x))
        assert dot(base, base) == F(5, 32)**2
        assert not exceeds(dot(base, base), closed_mass * cap, z*q, F(1, 20))
        if s == (-1, -1):
            true_residual = plus(base, times(closed_mass, true_v))
            assert dot(true_residual, true_residual) / (z*q) == exact_sq
    return {
        "corners_checked": 4,
        "x": [0, 0, 1],
        "exact_relative_error_squared": str(exact_sq),
        "exact_relative_error": sqrt(float(exact_sq)),
        "centered_row_triangle_squared": str(triangle_sq),
        "centered_row_triangle": sqrt(float(triangle_sq)),
    }


def threshold_failure():
    x, known = (F(1),), (F(7),)
    # A tail of mass one and value eight emits x with an upper-mass denominator.
    hidden = [(F(1), F(3), F(2)), (F(1), F(4), F(1, 4))]
    raw = closed_support(x, known, hidden, [3, 4])
    sharp = closed_support(x, known, hidden, [3, 1])
    assert raw == (0, F(7))
    assert sharp == (9, F(25, 4))
    assert max_pair([closed_support(x, known, hidden, p) for p in sorted_corners(hidden)]) == sharp
    return {"all_upper_residual": "7", "actual_maximum": "37/4",
            "attaining_masses": [3, 1], "low_cap_surcharge": "9/4"}


def randomized():
    rng = Random(472110)
    corners, inputs = 0, 180
    for _ in range(inputs):
        dim = rng.randrange(1, 5)
        x = tuple(F(rng.randrange(-4, 5), 4) for _ in range(dim))
        known = tuple(F(rng.randrange(-32, 33), 4) for _ in range(dim))
        hidden = []
        for _ in range(rng.randrange(1, 7)):
            low = F(rng.randrange(0, 5), 4)
            high = low + F(rng.randrange(1, 6), 4)
            hidden.append((low, high, F(rng.randrange(1, 12), 4)))
        all_corners = list(product(*(h[:2] for h in hidden)))
        worst = max_pair([closed_support(x, known, hidden, p) for p in all_corners])
        screened = max_pair([closed_support(x, known, hidden, p) for p in sorted_corners(hidden)])
        assert not less_radicals(worst, screened) and not less_radicals(screened, worst)
        corners += len(all_corners)
    return {"seed": 472110, "fixtures": inputs, "enumerated_corners": corners}


if __name__ == "__main__":
    result = {
        "coordinate_fixture": fixture(),
        "undersized_hidden_cap": threshold_failure(),
        "hidden_support_sort": randomized(),
    }
    output = json.dumps(result, indent=2) + "\n"
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as sink:
            sink.write(output)
    print(output, end="")
