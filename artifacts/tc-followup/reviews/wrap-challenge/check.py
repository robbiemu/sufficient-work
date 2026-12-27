"""Exact checks for the independent review. Run from the repository root."""

from fractions import Fraction as F
from math import floor, gcd
from pathlib import Path
import subprocess
import sys


HALF = F(1, 2)
WEIGHT_STEP = (2, 2)
DOUBLE = (2, 2)


def moments(center, step, order):
    """Integrate the actual finite coset decoder over one dither interval."""
    center, step = F(center), F(step)
    period = order * step
    half_step = step / 2
    fine_switch = (floor(center / step) + HALF) * step - center
    # A coarse switch inside a fixed fine-index region has dither congruent
    # to half the coarse period modulo the fine step. Zero is its only
    # possible interior location. Adding it even for odd orders is harmless.
    cuts = sorted({-half_step, F(0), fine_switch, half_step})
    mean = second = F(0)
    for lower, upper in zip(cuts, cuts[1:]):
        dither = (lower + upper) / 2
        fine_index = floor((center + dither) / step + HALF)
        word = fine_index % order
        value = step * word - dither
        value -= period * floor(value / period + HALF)
        width = upper - lower
        # The decoded value has slope -1 throughout this interval.
        mean += width * value / step
        second += width * (value**2 + width**2 / 12) / step
    return mean, second


def risk(row, column, target, steps, orders, weight_orders=DOUBLE, weight_steps=WEIGHT_STEP):
    """Each coordinate and each of the two fields uses independent dither."""
    expected = variance = F(0)
    for w, v, dw, mw, dv, mv in zip(
        row, column, weight_steps, weight_orders, steps, orders, strict=True
    ):
        wm, ws = moments(w, dw, mw)
        vm, vs = moments(v, dv, mv)
        term = wm * vm
        expected += term
        variance += ws * vs - term**2
    return (expected - target) ** 2 + variance


def transform(gauge, vector):
    """Return the actual raw column sent by the encoder using this gauge."""
    (a, b), (c, d) = gauge
    det = a * d - b * c
    p, q = vector
    assert det
    return F(d * p - b * q, det), F(a * q - c * p, det)


def family_losses(x, gauge, input_orders=DOUBLE):
    c = x**2 + F(1, 3)
    losses = []
    for scale in (1, 2):
        v = transform(gauge, (scale * c, 0))
        steps = (2 * scale, 4 * scale)
        losses.append(risk(gauge[0], v, scale * c, steps, input_orders))
    assert losses[1] == 4 * losses[0]
    return losses[0], losses[1]


def check_family():
    for x in (F(0), F(1, 12), F(1, 3), F(11, 12), F(1)):
        optimum = 2 * (1 + x**2) / 3
        for j in (1, 3, 101, 10**18 + 1):
            gauge = ((x, 4 * j), (-F(1, 12 * j), x))
            c = x**2 + F(1, 3)
            assert transform(gauge, (c, 0)) == (x, F(1, 12 * j))
            first, _ = family_losses(x, gauge)
            assert first == optimum + F(1, 432 * j**2)
            # A one-coset inactive input coordinate hides its lifted phase.
            assert family_losses(x, gauge, (2, 1))[0] == optimum
    print("Both shrinking-column losses and the one-coset boundary pass at 20 exact gauges.")

    possible = impossible = 0
    for q in range(1, 49):
        for h in range(q + 1):
            if gcd(h, q) != 1:
                continue
            x = F(h, q)
            # Every lift would solve 12 h p + 48 q n = q over integers.
            arithmetic_test = q % gcd(12 * h, 48 * q) == 0
            assert arithmetic_test == (q % 12 == 0)
            if arithmetic_test:
                a = (q // 12) * pow(h, -1, 8 * q) % (8 * q)
                d, remainder = divmod(q // 12 - h * a, 8 * q)
                assert remainder == 0
                gauge = ((x + 4 * a, 4), (-8 * d, x))
                assert transform(gauge, (x**2 + F(1, 3), 0)) == (x, 8 * d)
                first, _ = family_losses(x, gauge)
                assert first == 2 * (1 + x**2) / 3
                possible += 1
            else:
                impossible += 1
    print(f"Reduced denominators through 48 give {possible} exact lifts and {impossible} arithmetic obstructions.")


def check_rank():
    cols = ((1, 0), (1, 1))
    for j in (1, 2, 100, 10**18 + 1):
        for chosen in (0, 1):
            gauge = ((1, 0), (chosen, j))
            for task, source in enumerate(cols):
                column = transform(gauge, source)
                assert max(abs(t) for t in (*gauge[0], *column)) <= 1
                actual = risk(gauge[0], column, 1, (2, 2), DOUBLE)
                assert actual == F(8, 9) + F((chosen - task) ** 2, 3 * j**2)
    print("Both rank-deficient endpoint gauges and their opposite losses pass at four sizes.")


def check_original_wrap():
    for tail in (F(1, 6), F(1, 4)):
        columns = ((F(7, 6), 0), (0, tail))
        for j in (1, 2, 17, 10**15 + 1):
            gauge = ((1, 224 * j**2), (-F(1, 336 * j), 4 * j))
            loss = F(0)
            for source in columns:
                column = transform(gauge, source)
                for row, target in zip(gauge, source, strict=True):
                    loss += risk(row, column, target, (1, 2), (4, 4), (4, 4), (1, 1))
            excess = F(7, 6 * (336 * j) ** 2)
            excess += (F(1, (1344 * j**2) ** 2) + (F(3, 14 * j) * tail) ** 2) / 6
            assert loss == HALF + tail**2 + excess
    print("Direct coset integration reproduces eight losses in the published 24-bit example.")


def check_range():
    first = ((2, 2), (2, -2), (-4, 0))
    second = ((2, 2), (-2, 2), (0, -4))
    checked = []
    for cosine, sine in ((1, 0), (0, 1)):
        gauge = ((2 * cosine, -sine), (2 * sine, cosine))
        capped = ((cosine, 0), (sine, 0))
        for label, weights in (("gauge", gauge), ("capped", capped)):
            losses = []
            for task, cols in enumerate((first, second)):
                total = F(0)
                for j, source in enumerate(cols):
                    if label == "gauge":
                        v = transform(gauge, source)
                    else:
                        v = (F(cosine * source[0] + sine * source[1], 2), 0)
                    orders = (2, 10) if task == 0 and j < 2 else (10, 10)
                    assert all(2 * abs(t) <= (m - 1) * s for t, m, s in zip(v, orders, (2, 8), strict=True))
                    for row, target in zip((*weights, (0, 0)), (*source, 0), strict=True):
                        total += risk(row, v, target, (2, 8), orders, (10, 10))
                losses.append(total)
            checked.append(tuple(losses))
    assert checked == [(51, 63), (38, 46), (63, 51), (46, 38)]
    assert 2 * (20 - 1).bit_length() + 7 * (100 - 1).bit_length() == 59
    print("Direct coset integration reproduces the four 59-bit no-overload endpoints.")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def checked_triangle(halfwidths, center, shift, facets, cuts, direction):
    """Integrate a single affine wrap on the upper-right triangle of a rectangle."""
    x, y = halfwidths
    dx, dy = cuts
    corner = (x, y)
    edge1, edge2 = (x - dx, y), (x, y - dy)
    triangle = (corner, edge1, edge2)
    remainder = ((-x, -y), (x, -y), edge2, edge1, (-x, y))
    for polygon, displacement in ((triangle, shift), (remainder, (0, 0))):
        for u in polygon:
            decoded = tuple(z + e - l for z, e, l in zip(center, u, displacement, strict=True))
            assert all(abs(dot(normal, decoded)) <= offset for normal, offset in facets)
    probability = dx * dy / (8 * x * y)
    centroid = (x - dx / 3, y - dy / 3)
    mean = tuple(z - probability * l for z, l in zip(center, shift, strict=True))
    step = dot(direction, shift)
    difference = probability * ((1 - probability) * step**2 - 2 * step * dot(direction, centroid))
    return probability, mean, difference


def check_geometry():
    one_bit = checked_triangle(
        (HALF, F(1)), (F(1, 4), F(1, 8)), (1, 2),
        (((1, 0), 1), ((1, 2), F(5, 2)), ((1, -2), F(5, 2))),
        (HALF, F(1, 4)), (-1, 1),
    )
    assert one_bit == (F(1, 32), (F(7, 32), F(1, 16)), -F(19, 3072))
    two_squares = checked_triangle(
        (HALF, HALF), (F(3, 5), F(3, 10)), (2, 1),
        (((2, 1), F(5, 2)), ((-1, 2), F(5, 2))),
        (F(1, 4), HALF), (-1, 3),
    )
    assert two_squares == (F(1, 16), (F(19, 40), F(19, 80)), -F(11, 768))
    assert dot((2, 1), two_squares[1]) == F(19, 16)
    print("Both nonaligned fields have decoded means outside the erosion and a negative variance change.")


def check_published():
    base = Path("artifacts/tc-followup")
    for script in (base / "lattices/check_wrap.py", base / "reviews/lattice/check.py"):
        result = subprocess.run([sys.executable, "-B", str(script)], check=True, capture_output=True)
        assert result.stdout == script.with_suffix(".txt").read_bytes()
        assert not result.stderr
    print("Both published replays match their pinned output byte for byte.")


if __name__ == "__main__":
    assert __debug__
    check_published()
    check_original_wrap()
    check_family()
    check_rank()
    check_range()
    check_geometry()
