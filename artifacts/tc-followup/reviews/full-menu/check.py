"""Exact checks for the fixed examples in the full coset sender review."""

from fractions import Fraction as Q
from itertools import combinations, pairwise
from pathlib import Path
import subprocess
import sys


def menu_moments(step, count, target):
    """Integrate the nearest word directly over a scalar uniform dither."""
    step, target = Q(step), Q(target)
    period = count * step
    mean = second = mass = Q(0)
    for left, right in pairwise((-step / 2, Q(0), step / 2)):
        mid = (left + right) / 2
        # Coarse reduction uses one fixed translate on each half interval.
        words = []
        for index in range(count):
            word = index * step
            wraps = (word - mid + period / 2) // period
            words.append(word - period * wraps)
        cuts = {left, right}
        for word, other in combinations(words, 2):
            tie = (word + other) / 2 - target
            if left < tie < right:
                cuts.add(tie)
        for start, end in pairwise(sorted(cuts)):
            dither = (start + end) / 2
            winner = min(words, key=lambda word: abs(word - dither - target))
            low, high = winner - end, winner - start
            mass += (high - low) / step
            mean += (high**2 - low**2) / (2 * step)
            second += (high**3 - low**3) / (3 * step)
    assert mass == 1
    return mean, second


def scalar_loss(weight, column, target):
    return weight[1] * column[1] - 2 * target * weight[0] * column[0] + target**2


def check_three_bits():
    s = Q(1, 12)
    for target in (Q(-8, 7), Q(-1, 2), Q(-2, 7), Q(0), Q(2, 7), Q(1, 2), Q(8, 7)):
        mean = min(Q(1, 2), max(-Q(1, 2), target))
        assert menu_moments(1, 2, target) == (mean, mean**2 + s)

    first, second = Q(1, 4), Q(1, 8)
    def best(product, t):
        return s * (t + product**2 / t)

    assert (best(first, second), best(second, second)) == (Q(5, 96), Q(1, 48))
    assert (best(first, first), best(second, first)) == (Q(1, 24), Q(5, 192))
    weight = menu_moments(1, 2, Q(1, 4))
    t = weight[1]
    assert t == Q(7, 48)
    losses = []
    for product, center in ((first, Q(3, 7)), (second, Q(3, 14))):
        assert center == product * weight[0] / t
        loss = scalar_loss(weight, menu_moments(1, 2, center), product)
        assert loss == best(product, t)
        losses.append(loss)
    assert losses == [Q(193, 4032), Q(85, 4032)]
    assert t >= second and t**2 - 12 * losses[1] * t + second**2 == 0
    print("Three bits give first loss 193/4032 at ceiling 85/4032 and second floor 1/48.")


def two_row_loss(weights, column, target):
    step = Q(2, 3)
    inactive = menu_moments(step, 1, 0)
    assert inactive == (0, Q(1, 27))
    input_moments = menu_moments(step, 4, column)
    return sum(
        scalar_loss(menu_moments(step, 4, center), input_moments, value)
        + inactive[1] ** 2
        for center, value in zip(weights, target, strict=True)
    )


def check_eight_bits():
    targets = ((4, 4), (4, -4))
    pairs = []
    for weights, columns in (((1, 1), (1, 0)), ((1, 0), (1, 1))):
        pair = [two_row_loss(weights, v, c) for v, c in zip(columns, targets, strict=True)]
        pairs.append(pair)
    assert pairs == [[18 + Q(112, 729), 32 + Q(58, 729)], [25 + Q(85, 729)] * 2]
    midpoint = [(a + b) / 2 for a, b in zip(*pairs, strict=True)]
    assert midpoint == [Q(15772, 729), Q(20848, 729)]
    t = Q(7, 16)
    assert 4 * (1 - t) > 1 + t**2 and 4 * (1 + t) > 1 + t**2
    bounds = [(4 - 1)**2 + (value - t)**2 for value in (4, -4)]
    assert bounds == [Q(5553, 256), Q(7345, 256)]
    assert pairs[1][1] < midpoint[1] < bounds[1]
    assert bounds[0] - midpoint[0] == Q(10505, 186624)
    print("Eight bits give a global pricing gap of at least 10505/186624 at ceiling 20848/729.")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def check_five_bits():
    z, shift = (Q(1, 4), Q(1, 8)), (1, 2)
    triangle = ((Q(1, 2), Q(1)), (Q(0), Q(1)), (Q(1, 2), Q(3, 4)))
    rest = ((Q(-1, 2), Q(-1)), (Q(1, 2), Q(-1)), triangle[2], triangle[1], (Q(-1, 2), Q(1)))
    for polygon, displacement in ((rest, (0, 0)), (triangle, shift)):
        for u in polygon:
            x, y = (a + b - d for a, b, d in zip(z, u, displacement, strict=True))
            assert abs(x) <= 1 and max(abs(x + 2*y), abs(x - 2*y)) <= Q(5, 2)
    a, b, c = triangle
    determinant = (b[0] - a[0])*(c[1] - a[1]) - (b[1] - a[1])*(c[0] - a[0])
    probability = abs(determinant) / (2 * 2)
    centroid = tuple(sum(coordinates) / 3 for coordinates in zip(*triangle, strict=True))
    assert probability == Q(1, 32) and centroid == (Q(1, 3), Q(11, 12))

    def change(direction):
        initial, jump = dot(direction, z), dot(direction, shift)
        return initial**2 + probability * (jump**2 - 2 * jump * (initial + dot(direction, centroid)))

    h, g = (-2, 5), (5, 2)
    assert dot(h, g) == 0 and dot(h, h) == dot(g, g) == 29
    assert (change((1, 0)), change((0, 1)), change((1, 1))) == (Q(44, 768), Q(8, 768), Q(90, 768))
    assert (change(h), change(g)) == (Q(-1, 192), Q(63, 32))
    def fine(direction):
        return Q(direction[0]**2, 12) + Q(direction[1]**2, 3)

    floor = (fine(h) + fine(g)/1024) / 12
    noise = floor + (change(h) + change(g)/1024) / 12
    first_error = Q(1, 12) + probability * (1 - 2 * centroid[0])
    assert floor == Q(106537, 147456) and first_error == Q(3, 32)
    assert (floor - noise) / first_error == Q(323, 110592)
    losses = []
    for t in (Q(1, 64), Q(1, 32), Q(1, 16)):
        u, v = -2*t/29, 160*t/29
        assert tuple(u*a + v*b/32 for a, b in zip(h, g, strict=True)) == (t, 0)
        assert max(abs(u), abs(v)) < Q(1, 2)
        losses.append(noise + first_error * t**2)
    assert losses[:2] == [Q(8875, 12288), Q(284027, 393216)]
    assert max(losses[:2]) < floor < losses[2]
    print("The five-bit losses cross the no-wrap constant exactly at t squared equal to 323/110592.")


def check_ninefold():
    x, gauge = Q(1, 12), Q(49, 12)
    product = 3 + 9 * x**2
    assert product == Q(49, 16) and gauge - 4 == x and product / gauge == 9*x
    losses = []
    for scale in (9, 18):
        target = scale * (Q(1, 3) + x**2)
        active = scalar_loss(menu_moments(2, 2, x), menu_moments(2*scale, 2, scale*x), target)
        inactive = menu_moments(2, 2, 0)[1] * menu_moments(4*scale, 2, 0)[1]
        losses.append(active + inactive)
    assert losses == [Q(435, 8), Q(435, 2)]
    assert losses[1] == 144 + 24 * product
    missed_x = Q(1, 4)
    assert 3 + 9*missed_x**2 == Q(57, 16) and missed_x.denominator % 12 != 0
    print("The dyadic target 49/16 attains second loss 435/2. The dyadic target 57/16 misses its floor.")


def compare_pinned_replay():
    path = Path(__file__).resolve().parent.parent / "lattice-boundary" / "check.py"
    root = path.parents[4]
    run = subprocess.run([sys.executable, "-B", str(path)], cwd=root, capture_output=True, check=True)
    assert not run.stderr and run.stdout == path.with_suffix(".txt").read_bytes()
    print("The complete pinned lattice-boundary replay matches its saved stdout byte for byte.")


if __name__ == "__main__":
    assert __debug__
    check_three_bits()
    check_eight_bits()
    check_five_bits()
    check_ninefold()
    compare_pinned_replay()
