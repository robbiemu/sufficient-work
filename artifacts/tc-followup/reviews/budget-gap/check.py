"""Exact checks for the independent eight-bit senders and two related examples."""

from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import pairwise, product
from math import gcd
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
UPSTREAM = HERE.parent / "full-menu"
STEP = Q(2, 3)
S = STEP**2 / 12
MIDDLE = 25 + 3 * S + 4 * S**2
LOW = 18 + 4 * S + 4 * S**2
HIGH = 32 + 2 * S + 4 * S**2


def verify_manifest(manifest, base):
    entries = manifest.read_text().splitlines()
    for line in entries:
        digest, relative = line.split("  ", 1)
        assert sha256((base / relative).read_bytes()).hexdigest() == digest, relative
    return len(entries)


def check_source():
    assert sha256((UPSTREAM / "SHA256SUMS").read_bytes()).hexdigest() == (
        "2bf1f1ccad939606793f13151dca6e4f565e48693b5ff509c8942ff32b4d6131"
    )
    assert sha256((UPSTREAM / "budget-gap.md").read_bytes()).hexdigest() == (
        "bb34bb9d6376cafacbc7ac35f0a99f46f69eedcd0d5ddeed35dfb562388935d3"
    )
    inputs = verify_manifest(HERE / "inputs.sha256", ROOT)
    prior = verify_manifest(UPSTREAM / "SHA256SUMS", UPSTREAM)
    prior += verify_manifest(UPSTREAM / "inputs.sha256", ROOT)
    functions = run_path(str(UPSTREAM / "check.py"))
    output = StringIO()
    with redirect_stdout(output):
        for name in ("check_three_bits", "check_eight_bits", "check_five_bits", "check_ninefold"):
            functions[name]()
    assert output.getvalue().splitlines(keepends=True) == (
        (UPSTREAM / "check.txt").read_text().splitlines(keepends=True)[:4]
    )
    print(f"Verified {inputs} review inputs and {prior} entries in the two upstream manifests.")
    print("Four targeted upstream checks reproduce the first four saved output lines.")


def active_moments(center):
    """Integrate nearest-word selection over one complete scalar residue interval."""
    offsets = [j * STEP for j in (-2, -1, 0, 1)]
    cuts = {Q(0), STEP}
    for a, b in pairwise(offsets):
        switch = center - (a + b) / 2
        if 0 < switch < STEP:
            cuts.add(switch)
    mean = second = Q(0)
    for left, right in pairwise(sorted(cuts)):
        middle = (left + right) / 2
        offset = min(offsets, key=lambda z: abs(z + middle - center))
        x, y = left + offset, right + offset
        mean += (y**2 - x**2) / (2 * STEP)
        second += (y**3 - x**3) / (3 * STEP)
    return mean, second


def direct_loss(weights, column, target):
    v, vv = active_moments(column)
    total = Q(0)
    for center, c in zip(weights, target, strict=True):
        w, ww = active_moments(center)
        total += ww * vv + S**2 - 2 * c * w * v + c**2
    return total


def conditional_moments(center, slope):
    """Integrate active choices around center + slope*z against the inactive dither."""
    half = STEP / 2
    cuts = {-half, half}
    if slope:
        # A residue cut crosses an integration endpoint at these four centers.
        for switch in (-3 * half, -half, half, 3 * half):
            z = (switch - center) / slope
            if -half < z < half:
                cuts.add(z)
    mean = second = cross = Q(0)
    for left, right in pairwise(sorted(cuts)):
        # On each slice the three integrands have degree at most three.
        for z, coefficient in ((left, 1), ((left + right) / 2, 4), (right, 1)):
            first, square = active_moments(center + slope * z)
            mass = coefficient * (right - left) / (6 * STEP)
            mean += mass * first
            second += mass * square
            cross += mass * z * first
    return mean, second, cross


def check_conditional_covariances():
    for j in range(-27, 28):
        center = Q(j, 24)
        clipped = max(Q(-1), min(Q(1), center))
        assert active_moments(center) == (clipped, clipped**2 + S)

    # Conditional centers a + bZ use the fixed inactive coordinate Z.
    # They achieve all three equalities in the conditional variance bound.
    cases = {}
    for m, b in product((Q(-1, 2), Q(0), Q(1, 2)), (Q(-3, 2), Q(-1), Q(0), Q(1), Q(3, 2))):
        assert abs(m) + abs(b) * STEP / 2 <= 1
        moments = conditional_moments(m, b)
        assert moments == (m, m**2 + S + b**2 * S, b * S)
        cases[m, b] = moments
    for (m, b), (n, d) in product(cases, repeat=2):
        _, xx, r = cases[m, b]
        _, yy, q = cases[n, d]
        second = xx * yy + 2 * r * q + S**2
        baseline = (m**2 + S) * (n**2 + S) + S**2
        extra = (r + q)**2 + (n**2 * r**2 + m**2 * q**2) / S + (r * q / S)**2
        assert second - baseline == extra >= 0
        if (m, n, b, d) == (0, 0, 1, -1):
            assert extra == S**2
    print("Integrated 55 scalar centers and 15 conditional encoders, then checked all 225 conditional pairs.")


def best_at(weights, sign):
    a, b = weights
    squared_norm = a**2 + b**2
    projection = a + sign * b
    metric = squared_norm + 2 * S
    v = min(Q(1), max(Q(-1), 4 * projection / metric))
    loss = 32 + S * squared_norm + 4 * S**2 + metric * v**2 - 8 * projection * v
    return loss, v


def f(t):
    metric = 1 + t**2 + 2 * S
    if 4 * (1 + t) >= metric:
        return MIDDLE + (1 + S) * t**2 - 8 * t
    return 32 + S * (1 + t**2) + 4 * S**2 - 16 * (1 + t)**2 / metric


def check_frontier():
    rows = [Q(j, 8) for j in range(-8, 9)]
    for a, b in product(rows, repeat=2):
        t = a * b
        increase = (1 - a**2) * (1 - b**2)
        assert 1 + t**2 - (a**2 + b**2) == increase
        for sign in (1, -1):
            assert (1 + sign * t)**2 - (a + sign * b)**2 == increase
            original, _ = best_at((a, b), sign)
            boundary = f(sign * t)
            if increase:
                assert boundary < original
            else:
                assert boundary == original

    grid = [Q(j, 128) for j in range(-128, 129)]
    for t in grid:
        for sign in (1, -1):
            formula, column = best_at((1, t), sign)
            assert direct_loss((1, t), column, (4, sign * 4)) == formula == f(sign * t)
        assert f(t) + f(-t) >= 2 * MIDDLE
        assert (f(t) + f(-t) == 2 * MIDDLE) == (t in (-1, 0, 1))
        metric = 1 + t**2 + 2 * S
        k = 1 + S
        clipping_gain = max(Q(0), metric - 4 * (1 - abs(t)))**2 / metric
        assert f(t) + f(-t) - 2 * MIDDLE == 2 * k * t**2 - clipping_gain
        ceiling = f(-t)
        if 4 * (1 - t) >= metric:
            assert (4 + k * t)**2 == 16 + k * (ceiling - MIDDLE) and 4 + k * t > 0
        else:
            assert (32 + S * (1 + t**2) + 4 * S**2 - ceiling) * metric == 16 * (1 - t)**2
    assert all(f(a) > f(b) for a, b in pairwise(grid))
    assert [f(-1), f(0), f(1)] == [HIGH, MIDDLE, LOW]
    assert HIGH + LOW == 2 * MIDDLE
    assert f(-Q(5, 8)) == MIDDLE + (1 + S) * Q(25, 64) + 5
    assert f(-Q(2, 3)) < MIDDLE + (1 + S) * Q(4, 9) + Q(16, 3)
    print("Checked boundary domination on 289 rational weight pairs, with equality on the edge.")
    print("Integrated both losses at 257 frontier points across both clipping transitions.")


def check_midpoint():
    first = direct_loss((1, 1), 1, (4, 4)), direct_loss((1, 1), 0, (4, -4))
    second = direct_loss((1, 0), 1, (4, 4)), direct_loss((1, 0), 1, (4, -4))
    assert first == (LOW, HIGH) and second == (MIDDLE, MIDDLE)
    dual, ceiling = [(x + y) / 2 for x, y in zip(first, second, strict=True)]
    assert (dual, ceiling) == (Q(15772, 729), Q(20848, 729))
    assert 2 * MIDDLE - ceiling == dual
    cut = Q(7, 16)
    old_lower = 9 + (4 - cut)**2
    assert 9 + (4 + cut)**2 == Q(7345, 256) > ceiling
    assert old_lower == Q(5553, 256)
    assert old_lower - dual == Q(10505, 186624)

    def equation(t):
        quadratic = 14 * t**2 + 108 * t - 47
        assert f(-t) - ceiling == 2 * quadratic / 27
        assert f(-t) - f(t) == 16 * t
        return quadratic

    # Rational isolating bounds for the exact root and its loss.
    low = Q(413067193610035, 10**15)
    high = Q(413067193610036, 10**15)
    assert 0 < low < high < Q(1, 2) and equation(low) < 0 < equation(high)
    assert (14 * low + 54)**2 < 3574 < (14 * high + 54)**2
    assert Q("21.98900446328194") < ceiling - 16 * high < ceiling - 16 * low < Q("21.98900446328197")
    assert Q("0.35388786520238") < ceiling - 16 * high - dual
    assert ceiling - 16 * low - dual < Q("0.35388786520242")
    rational = Q(1, 2)
    assert (f(rational), f(-rational)) == (Q(15583, 729), Q(21415, 729))
    assert f(rational) + f(-rational) - 2 * MIDDLE == Q(14, 27)
    print("At ceiling 20848/729 the exact first loss is 20848/729 - 16*(sqrt(3574)-54)/14.")
    print("The exact global-price bound is 15772/729. Its gap lies in (0.35388786520238, 0.35388786520242).")


def check_five_bits():
    z, shift = (Q(1, 4), Q(1, 8)), (1, 2)
    half_x, low_y, high_y = Q(1, 2), Q(3, 4), Q(1)

    def integrate_slice(function):
        midpoint = (low_y + high_y) / 2
        # All slice integrands have degree at most two. Divide by fine area two.
        return (high_y - low_y) * (function(low_y) + 4 * function(midpoint) + function(high_y)) / 12

    probability = integrate_slice(lambda y: half_x - (2 - 2 * y))
    x_mass = integrate_slice(lambda y: (half_x**2 - (2 - 2 * y)**2) / 2)
    y_mass = integrate_slice(lambda y: y * (half_x - (2 - 2 * y)))
    assert probability == Q(1, 32)
    assert (x_mass / probability, y_mass / probability) == (Q(1, 3), Q(11, 12))

    def second_change(a, b):
        center = a * z[0] + b * z[1]
        jump = a * shift[0] + b * shift[1]
        return center**2 + probability * (jump**2 - 2 * jump * center) - 2 * jump * (a * x_mass + b * y_mass)

    changes = second_change(-2, 5), second_change(5, 2)
    assert changes == (Q(-1, 192), Q(63, 32))
    noise_change = (changes[0] + changes[1] / 1024) / 12
    first_error = Q(1, 12) + probability - 2 * x_mass
    assert noise_change == -Q(323, 1179648) and first_error == Q(3, 32)
    threshold = -noise_change / first_error
    assert threshold == Q(323, 110592) < Q(29, 320)**2
    floor = (Q(4, 12) + Q(25, 3) + (Q(25, 12) + Q(4, 3)) / 1024) / 12
    assert floor == Q(106537, 147456)
    values = [floor + noise_change + first_error * t**2 for t in (Q(1, 64), Q(1, 32), Q(1, 16))]
    assert values[:2] == [Q(8875, 12288), Q(284027, 393216)]
    assert values[0] < values[1] < floor < values[2]
    print("Five-bit slice integration gives the crossover at t squared equal to 323/110592.")


def check_ninefold():
    for q in range(12, 145, 12):
        for h in range(1, q):
            if gcd(h, q) != 1:
                continue
            c = Q(1, 3) + Q(h, q)**2
            assert (3 * h**2 + q**2) % 9 == 3 and c.denominator % 9 == 0
    x = Q(1, 12)
    for scale in range(1, 28):
        c = scale * (Q(1, 3) + x**2)
        dyadic = c.denominator.bit_count() == 1
        assert dyadic == (scale % 9 == 0)
    c = 9 * (Q(1, 3) + x**2)
    gauge = Q(49, 12)
    assert c == Q(49, 16) and gauge - 4 == x and c / gauge == 9 * x
    floor = 81 * 2 * (1 + x**2) / 3
    assert (floor, 4 * floor) == (Q(435, 8), Q(435, 2)) and 4 * floor == 144 + 24 * c
    print("Scale nine attains the dyadic target 49/16. Smaller positive integers fail the denominator test.")


if __name__ == "__main__":
    assert __debug__
    check_source()
    check_conditional_covariances()
    check_frontier()
    check_midpoint()
    check_five_bits()
    check_ninefold()
