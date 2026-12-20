"""Local exact tests for product-reduction.md and single-product.md."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def signs(d):
    return [
        [(-1) ** bin(i & j).count("1") for j in range(d)] for i in range(d)
    ]


def cap_interpolation():
    eta = F(1, 4)
    pool = [F(-2), F(-1, 2), F(0), F(1, 2), F(2)]
    count = 0
    for x, y, t in product(pool, pool, [F(j, 8) for j in range(-8, 9)]):
        factor = 1 + (x * x + y * y + 2 * t * x * y) / eta
        assert factor == 1 + ((x + t * y) ** 2 + (1 - t * t) * y * y) / eta
        assert factor >= 1
        assert factor == (
            (1 + t) * (1 + (x + y) ** 2 / eta)
            + (1 - t) * (1 + (x - y) ** 2 / eta)
        ) / 2
        if not t:
            assert factor <= (1 + x * x / eta) * (1 + y * y / eta)
        count += 1
    assert (1 + F(1, 2) / eta) ** 2 <= (1 + F(1, 4) / eta) ** 4
    print(f"cap identities {count}")


def hashes():
    q = 5
    n = 12
    rows = signs(16)
    eta = F(1, 4)
    data = [
        [(F(r[j], 8), F(r[(j + 2) % 16], 8)) for j in range(n)]
        for r in rows
    ]
    gamma = F(3, q)
    G = n * F(1, 8)
    z = F(1, 100 * q) / G

    def assignment(j, h):
        return sum(((j >> a) & 1) * h**a for a in range(4)) % q

    for j in range(n):
        for k in range(j):
            count = sum(assignment(j, h) == assignment(k, h) for h in range(q))
            assert count <= q * gamma

    def value(pair_data, state):
        return prod(
            1 + (x * x + y * y + 2 * t * x * y) / eta
            for (x, y), t in zip(pair_data, state)
        )

    rng = Random(211)
    tested = 0
    for row in data:
        state = [F(rng.randrange(-8, 9), 10) for _ in range(n)]
        initial = value(row, state)
        drift = F(0)
        for h, b in product(range(q), repeat=2):
            members = [j for j in range(n) if assignment(j, h) == b]
            before = value(row, state)
            choices = []
            for orientation in (-1, 1):
                next_state = state.copy()
                for j in members:
                    next_state[j] += orientation * z
                choices.append((value(row, next_state), next_state))
            increase = (choices[0][0] + choices[1][0]) / 2 - before
            drift += increase
            pair_bound = sum(
                F(1, 8) ** 2 for j in members for k in members if j < k
            )
            assert increase <= 2 * z * z * pair_bound * before
            assert before <= 2 * initial
            assert drift <= 2 * z * z * q * gamma * G * G * initial
            # Use the larger child to exercise the uniform cycle bound.
            state = max(choices, key=lambda choice: choice[0])[1]
            tested += 1
    print(f"bin and cycle inequalities {tested}")


def lifted_scores():
    d = 16
    rows = signs(d)
    rng = Random(1828)
    tested = 0
    for _ in range(12):
        rng.shuffle(rows)
        weights = [F(rng.randrange(-14, 15), 16) for _ in range(d)]
        const = [F(rng.randrange(-4, 5), 16) for _ in range(d)]
        lin = [F(rng.randrange(-4, 5), 16) for _ in range(d)]
        blocks = [range(start, start + 4) for start in range(0, d, 4)]

        def factors(row, sigma):
            return prod(
                1 + sum(const[j] + sigma * lin[j] * row[j] for j in block) ** 2
                for block in blocks
            )

        for row in rows:
            weight = prod(1 + a * s for a, s in zip(weights, row))
            for a, s in zip(weights, row):
                sign = 1 if a >= 0 else -1
                kappa = 1 - abs(a)
                assert kappa >= F(1, 32)
                assert kappa + abs(a) * (1 + sign * s) ** 2 / 2 == 1 + a * s
            exact = weight * factors(row, 1)
            base = selected = F(0)
            for z, w in product((0, 1), repeat=2):
                copies = {
                    (a, b): [s * (-1) ** (z * a + w * b) for s in row]
                    for a, b in product((0, 1), repeat=2)
                }
                summand = prod(
                    1 + a * s for a, s in zip(weights, copies[0, 0])
                ) * factors(copies[1, 0], 1)
                assert factors(copies[1, 0], 1) == factors(row, (-1) ** z)
                selector = 1 + F(1, 2) * (copies[0, 1][0] + copies[1, 1][0]) ** 2
                base += summand / 4
                selected += selector * summand / 4
            assert selected - base == exact
            tested += 1
    print(f"lifted product identities {tested}")


def scaling():
    rng = Random(4113)
    eps = F(1, 1024)
    delta = 8 * eps

    def query(value):
        lo, hi = F(0), F(4)
        for _ in range(16):
            if hi - lo <= 8 * eps:
                break
            mid = (lo + hi) / 2
            assert mid > 4 * eps and value / mid <= 2
            high = value > mid and (
                value >= mid * (1 + eps) or rng.randrange(2) == 1
            )
            if high:
                lo = mid
            else:
                hi = min(hi, (1 + eps) * mid)
            assert lo <= value <= hi
        result = (lo + hi) / 2
        assert abs(result - value) <= delta
        return result

    tested = 0
    for m in (1, 2, 7, 63, 256):
        values = [F(10 * m)] + [F(1, 2 * m)] * (2 * m - 1)
        assert sum(values) <= 12 * m
        approx = F(0)
        for value in values:
            scale = F(1, 16 * m)
            while True:
                assert scale * value <= 4
                estimate = query(scale * value)
                if estimate >= 1 or scale == 1:
                    break
                scale = min(F(1), 2 * scale)
            approx += estimate / scale
            assert abs(estimate / scale - value) <= delta * (1 + 2 * value)
            tested += 1
        assert abs(sum(values) - approx) / (2 * m) <= 13 * delta
    print(f"adaptive scaling and bit estimates {tested}")


if __name__ == "__main__":
    cap_interpolation()
    hashes()
    lifted_scores()
    scaling()
