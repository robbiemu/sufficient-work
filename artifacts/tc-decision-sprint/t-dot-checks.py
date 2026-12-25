"""Independent arithmetic controls for DecisionCertificates.StrictCutoff.Dot."""
from fractions import Fraction as F
from struct import pack, unpack


def f32(x):
    return unpack("=f", pack("=f", x))[0]


def bf16(x):
    bits = unpack("=I", pack("=f", x))[0]
    bits = (bits + 0x7FFF + ((bits >> 16) & 1)) & 0xFFFF0000
    return unpack("=f", pack("=I", bits))[0]


def serial(values, rnd):
    total = 0
    for value in values:
        total = rnd(total + rnd(value))
    return F(total)


def check():
    u = F(1, 2**24)
    values = [4096 * 4096, 1, -4096 * 4096] + [0] * 13
    exact = sum(values)
    rounded = serial(values, f32)
    mass = sum(map(abs, values))
    assert (exact, rounded, mass) == (1, 0, 33554433)
    assert 2 * 18 * u * abs(exact) < abs(rounded - exact) <= 2 * 18 * u * mass
    print("cancellation", "exact", exact, "rounded", rounded, "mass", mass)

    tiny = [2**24, F(1, 2**30), -(2**24)] + [0] * 13
    exact = sum(tiny)
    rounded = serial(tiny, float)
    computed_mass = serial(map(abs, tiny), float)
    radius = computed_mass / 2**41
    assert (exact, rounded, radius) == (F(1, 2**30), 0, F(1, 65536))
    assert abs(rounded - exact) <= radius
    print("feature_example", "exact", exact, "rounded", rounded, "radius", radius)

    x = F(1025, 1024)
    z = F(bf16(x))
    packing = (1 + F(1, 2**32)) * abs(x - z)
    arithmetic = 2 * 18 * u * abs(z)
    radius = packing + arithmetic
    assert z == 1 and arithmetic < abs(x - z) < radius
    assert radius == F(4304404481, 4398046511104)
    print("packing_example", "x", x, "z", z, "arithmetic", arithmetic, "radius", radius)

    for t in (F(1, 2), F(3, 4)):
        gamma = t / (1 - t)
        assert (gamma == 2 * t) if t == F(1, 2) else (gamma > 2 * t)
        print("boundary", "Du", t, "gamma", gamma, "2Du", 2 * t)


if __name__ == "__main__":
    check()
