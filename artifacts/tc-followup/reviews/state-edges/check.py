"""Independent exact checks of the finite-shift extensions."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

HALF = Q(1, 2)


def check_edges(length, n):
    m = (length - 1) * HALF
    radius = HALF / n
    a = length - 2 * radius
    shifts = [(2 * h + 1 - n) * radius for h in range(n)]
    v = Q(n * n + 2, 12 * n * n)
    assert m - 2 * radius >= HALF
    for bias in (-radius, 0, radius * Q(63, 64)):
        assert -length * HALF <= -m + bias + min(shifts)
        assert m + bias + max(shifts) < length * HALF
    assert m + radius + max(shifts) == length * HALF
    for h, r in enumerate(shifts):
        for d in range(1, length):
            slope = d - 2 * r
            assert 2 * radius <= slope <= a
            assert (slope == a) == (h == 0 and d == length - 1)
            assert (slope == 2 * radius) == (h == n - 1 and d == 1)

    # The small root u = 2N delta solves u^2 - 2 C u + 1 = 0.
    c = n * length - 1
    scale = 10 ** 9
    high = c - Q(isqrt((c * c - 1) * scale * scale), scale)
    low = high - Q(1, scale)
    assert 0 < low < high < 1
    assert low ** 2 - 2 * c * low + 1 > 0 > high ** 2 - 2 * c * high + 1
    if (length, n) == (16, 4):
        assert radius * low == Q(7937007, 8000000000)
        assert radius * high == Q(496063, 500000000)

    for bias, sign in product((-radius, 0, radius * Q(63, 64)), (-1, 1)):
        # At the exact irrational root each mass has form b0 + b1*u.
        # Reduce the second moment using u^2 = 2 C u - 1.
        first = [0, 0]
        second = [0, 0]
        for h, r in enumerate(shifts):
            q = HALF / (length - 1) if h == 0 else 0
            for d, coeff in ((0, (1, -q)), (length - 1, (0, q))):
                z = bias + sign * (m + r - d)
                assert -length * HALF <= z < length * HALF
                for k, w in enumerate(coeff):
                    first[k] += z * w / n
                    second[k] += z * z * w / n
        start, rate = bias + sign * m, -sign * radius
        assert first == [start, rate]
        assert second == [start ** 2 - rate ** 2 + v, 2 * rate * (start + c * rate)]

        for u in (high, HALF, Q(1)):
            gap = radius * u
            full = (gap - radius) ** 2 / ((a - 2 * radius) * gap)
            prob = [(1 - full) * gap * n, full * gap * n / (length - 1)]
            assert 0 <= full <= 1 and sum(prob) <= 1
            if (length, n, u) == (16, 4, HALF):
                assert prob == [Q(247, 992), Q(1, 14880)]
            total = first_moment = second_moment = 0
            for h, r in enumerate(shifts):
                for d, weight in ((int(h == n - 1), prob[0]),
                                  ((length - 1) * (h == 0), prob[1]),
                                  (0, 1 - sum(prob))):
                    z = bias + sign * (m + r - d)
                    assert -length * HALF <= z < length * HALF
                    e = z - (bias + sign * (m - gap))
                    total += weight / n
                    first_moment += weight * e / n
                    second_moment += weight * e ** 2 / n
            assert total == 1 and first_moment == 0 and second_moment == v


def check_ties(n):
    # In units of 1/(2N), e is the nearest error at the first tie of phase j.
    for j in range(n):
        e = [2 * ((h - j) % n) - n for h in range(n)]
        assert sum(e) - e[j] == 0 and e[j] == -n
        assert 3 * sum(z * z for z in e) == n * (n * n + 2)
        for h, z in enumerate(e):
            if h != j:
                assert abs(z) <= n - 2
                for d in (-1, 1):
                    assert (z + 2 * n * d) ** 2 - z ** 2 >= 8 * n
    # Drop the last phase. The derivative minor times I + J equals N I.
    minor = [[n * (i == j) - 1 for j in range(n - 1)] for i in range(n - 1)]
    for i, row in enumerate(minor):
        for j, entry in enumerate(row):
            assert sum(row) + entry == n * (i == j)


def binary_laws():
    # All 41 centers from -5/4 to 5/4 in steps of 1/16, L=4.
    for k in range(-20, 21):
        x = Q(k, 16)
        y = 2 * x + 3
        j = int(y + HALF)
        f = y - j
        r = (HALF ** 2 - f ** 2) / 2
        states = []
        for h in range(2):
            grid = [i - Q(3, 2) + (2 * h - 1) * Q(1, 4) for i in range(4)]
            eta = (-1) ** (j + h)
            base = -eta * Q(1, 4) - f / 2
            p = (HALF + eta * f) ** 2 / 2
            assert base + eta * p == -eta * r
            assert 0 <= p <= HALF and x + base in grid
            assert p == 0 or x + base + eta in grid
            # Recover the two outcomes directly from the private mesh draw.
            mass = Counter()
            for step in (-1, 0, 1):
                w = (HALF + step * f) ** 2 / 2 if step else Q(3, 4) - f ** 2
                if w:
                    center = (j + step - 3) * HALF
                    mass[min(grid, key=lambda z: abs(z - center)) - x] += w
            assert mass == Counter({base: 1 - p, base + eta: p})
            states.append((base, eta, p))
        assert states[0][2] * states[1][2] == r * r
        assert sum(b * b + (1 + 2 * s * b) * p for b, s, p in states) == Q(1, 4)
        if f == -HALF:
            assert r == 0
        yield states, r


def check_nonlocal(states, r):
    original = [p for _, _, p in states]
    recovered = [0, 0]
    for h in range(2):
        conditional = 0
        beta = states[h][1] * HALF
        for g, (base, eta, p) in enumerate(states):
            weight = Q(3 if h == g else 1, 4)
            adjusted = p * (1 + eta * beta * r / (weight * sum(original)))
            assert 0 <= adjusted <= 1
            recovered[g] += weight * adjusted
            conditional += weight * (base + eta * adjusted)
        assert conditional == 0
    assert recovered == original
    if r == Q(1, 8):
        assert adjusted != p


def check_coupling(left, right):
    a, u = left
    b, v = right
    den = sum(x[2] * y[2] for x, y in zip(a, b))
    mix = 2 * u * v / den if den else 0
    assert 0 <= mix <= 1
    cross = 0
    for (x, s, p), (y, t, q) in zip(a, b):
        both = (1 - mix) * p * q
        law = {(1, 1): both, (1, 0): p - both, (0, 1): q - both,
               (0, 0): 1 - p - q + both}
        assert min(law.values()) >= 0 and sum(law.values()) == 1
        assert sum(i * w for (i, j), w in law.items()) == p
        assert sum(j * w for (i, j), w in law.items()) == q
        cross += sum((x + s * i) * (y + t * j) * w for (i, j), w in law.items())
        if u == v == Q(1, 8):
            assert mix == 1 and both - p * q == -Q(1, 64)
    assert cross == 0


def check_words():
    columns = [[(word & mask).bit_count() % 2 for word in range(64)]
               for mask in range(1, 33)]
    assert len(set(zip(*columns))) == 64
    for left, right in combinations(columns, 2):
        counts = Counter(zip(left, right))
        assert len(counts) == 4 and set(counts.values()) == {16}


if __name__ == "__main__":
    for n in (1, 2, 3, 4, 5, 8, 64):
        for length in (4, 16, 256):
            check_edges(length, n)
        check_ties(n)
        print(f"N={n} exact edge and tail checks passed at L=4,16,256. Tie rank {n-1}.")
    centers = list(binary_laws())
    for law in centers:
        check_nonlocal(*law)
    for left, right in product(centers, repeat=2):
        check_coupling(left, right)
    check_words()
    print(f"N=2 nonlocal example at {len(centers)} centers. Coupled example at {len(centers)**2} pairs.")
    print("64 words, 32 duplicated shifts, 496 independent pairs of groups.")
