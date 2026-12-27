"""Exact checks for binary private couplings and the four-phase product example."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


HALF = Q(1, 2)
BITS = (0, 1)
TRITS = (0, 1, 2)


def decode(length, n, k, h):
    assert 0 <= k <= n * (length - 1)
    label = (k + n - 1 - h) // n
    assert 0 <= label < length
    return label - length * HALF + Q(2 * h + 1, 2 * n)


def binary(length, j, f):
    x = (j + f) / 2 - (length - 1) * HALF
    assert abs(x) <= (length - 1) * HALF - Q(1, 4)
    # The trit index is the phase in which the mesh move affects the label.
    # Index 2 denotes no mesh move.
    sign = (-1) ** j
    z = HALF + sign * f
    mass = (z**2 / 2, (1 - z)**2 / 2, Q(3, 4) - f**2)
    steps = (sign, -sign, 0)
    errors = []
    for h in BITS:
        e = [decode(length, 2, j + step, h) - x if w else None
             for step, w in zip(steps, mass)]
        for i in BITS:
            if mass[i]:
                assert e[i] - e[2] == steps[i] * (i == h)
        errors.append(e)
    for power, expected in enumerate((1, 0, Q(1, 8))):
        assert sum(w * row[i]**power for row in errors
                   for i, w in enumerate(mass) if w) == 2 * expected
    return z, mass, errors


def check_nonlocal(sample):
    z, mass, errors = sample
    r = z * (1 - z) / 2
    recovered = Counter()
    for h in BITS:
        mean = 0
        for g in BITS:
            weight = Q(3 if g == h else 1, 4)
            # The sign of the correction depends on agreement between h and g.
            move = mass[g] * (1 + (2 * weight - 1) * r / (weight * sum(mass[:2])))
            assert 0 <= move <= 1
            recovered[g] += weight * move
            row = errors[g]
            mean += weight * ((1 - move) * row[2] + (move * row[g] if move else 0))
        assert mean == 0
    assert all(recovered[g] == mass[g] for g in BITS)


def mixture(z, a, w, b):
    denominator = a[0] * b[0] + a[1] * b[1]
    rate = z * (1 - z) * w * (1 - w) / (2 * denominator) if denominator else Q(0)
    assert 0 <= rate <= 1
    joint = Counter({(i, j): (1 - rate) * a[i] * b[j] for i, j in product(TRITS, repeat=2)})
    for i in BITS:
        joint[i, 2] += rate * a[i]
        joint[2, i] += rate * b[i]
    joint[2, 2] += rate * (a[2] + b[2] - 1)
    return joint


def local(z, w):
    def trit(c, u, v, threshold):
        if c == 0 and max(u, v) < threshold:
            return 0
        if c == 1 and min(u, v) > threshold:
            return 1
        return 2

    # Integrate the shared unit square by partitioning at both thresholds.
    cuts = sorted({Q(0), z, 1 - w, Q(1)})
    cells = [((x + y) / 2, y - x) for x, y in zip(cuts, cuts[1:])]
    joint = Counter()
    for c, d, (u, p), (v, q) in product(BITS, BITS, cells, cells):
        i = trit(c, u, v, z)
        j = trit(d, 1 - u, 1 - v, w)
        joint[i, j] += p * q / 4
    return joint


def check_pair(left, right):
    z, a, e = left
    w, b, f = right
    for joint in (mixture(z, a, w, b), local(z, w)):
        assert min(joint.values()) >= 0
        for i in TRITS:
            assert sum(joint[i, j] for j in TRITS) == a[i]
            assert sum(joint[j, i] for j in TRITS) == b[i]
        assert joint[0, 0] + joint[1, 1] == (z + w - 1)**2 / 4
        mixed = sum(p * e[h][i] * f[h][j] for h in BITS
                    for (i, j), p in joint.items() if p)
        assert mixed == 0


def check_words():
    masks = range(1, 33)
    phases = [tuple((mask & word).bit_count() % 2 for word in range(64))
              for mask in masks]
    assert len(set(zip(*phases))) == 64
    for x, y in combinations(phases, 2):
        assert Counter(zip(x, y)) == {ij: 16 for ij in product(BITS, repeat=2)}


def moments(length, sign):
    # Integrate over one shift and one private indicator at zero center.
    total = Counter()
    for h, active in product(range(4), BITS):
        k = 2 * (length - 1) + sign * active
        value = decode(length, 4, k, h)
        for degree in range(3):
            total[degree] += value**degree * Q(1 if active else 3, 16)
    assert total == {0: 1, 1: Q(sign, 16), 2: Q(3, 32)}
    return total


def block(signs, expected_pair):
    table = {(length, sign): moments(length, sign)
             for length, sign in product((16, 256), (-1, 1))}

    def moment(powers):
        return sum(prod(table[length, sign][power]
                        for length, sign, power in zip((16, 16, 256, 256), row, powers))
                   for row in signs) / len(signs)

    assert moment((1, 1, 0, 0)) == expected_pair
    assert moment((0, 0, 1, 1)) == -expected_pair
    assert moment((1, 0, 1, 0)) == moment((0, 1, 0, 1)) == 0
    return moment((2, 0, 2, 0)) + moment((0, 2, 0, 2)) + 2 * moment((1, 1, 1, 1))


if __name__ == "__main__":
    for length in (16, 256):
        end = 2 * (length - 1)
        samples = [binary(length, j, f)
                   for j in (1, 2, end - 1)
                   for f in (-HALF, Q(-49, 100), Q(-1, 3), Q(0), Q(1, 8), Q(49, 100))]
        samples.append(binary(length, end, -HALF))
        for item in samples:
            check_nonlocal(item)
        for pair in product(samples, repeat=2):
            check_pair(*pair)
        print(f"L={length} nonlocal means at {len(samples)} centers and both trit laws at {len(samples)**2} pairs")
    check_words()
    print("64 distinct words and 496 independent mask pairs")
    all_signs = list(product((-1, 1), repeat=4))
    across = [row for row in all_signs if prod(row) == -1]
    within = [s for s in all_signs if s[0] == s[1] and s[2] == -s[3]]
    for i in range(4):
        assert len({s[:i] + s[i+1:] for s in across}) == len(across) == 8
    baseline = block(all_signs, 0)
    changed = block(across, 0)
    assert baseline == Q(576, 32768)
    assert changed == block(within, Q(1, 256)) == Q(575, 32768)
    print("N=4 independent and affected block moments", baseline, changed)
    print("Across sides", 32 * (31 * baseline + changed), 32**2 * baseline)
    print("Within sides", 32**2 * changed, 32**2 * changed)
