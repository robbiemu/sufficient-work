"""Finite exact checks for swap.md. Small orders lie outside its asymptotic bounds."""

from fractions import Fraction
from itertools import product
from random import Random


def sign(k):
    return 1 - 2 * (k.bit_count() & 1)


def w(a, b):
    return sign(a & b)


def bank(v, j, swapped):
    if swapped and v < 2:
        v ^= 1
    return sign(j) * w(1 << (j % 2), v)


def table(n, rng):
    i, j = list(range(n)), list(range(n))
    rng.shuffle(i)
    rng.shuffle(j)
    u, v = rng.randrange(n), rng.randrange(n)
    return [[w(a, b) * w(u, a) * w(v, b) for b in j] for a in i]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def marginals(r, n):
    assert sum(bank(v, j, True) != bank(v, j, False)
               for v in range(r) for j in range(n)) == n
    for swapped in (False, True):
        for j in range(n):
            assert sum(bank(v, j, swapped) for v in range(r)) == 0
            for k in range(n):
                expected = r * sign(j) * sign(k) if j % 2 == k % 2 else 0
                assert sum(bank(v, j, swapped) * bank(v, k, swapped)
                           for v in range(r)) == expected
        for v in range(r):
            for s in range(n):
                if s.bit_count() <= n.bit_length() - 3:
                    assert sum(bank(v, j, swapped) * w(j, s) for j in range(n)) == 0


def choose(n, r, blocks, rng):
    """Check every update of the local conditional expectations with rational weights."""
    d = n * r * blocks
    eta = Fraction(1, (2 * d - 1).bit_length() ** 2)
    tests = list(product(range(2), range(r), range(n)))
    scores = dict.fromkeys(tests, Fraction(1))
    loads = dict.fromkeys(tests, 0)
    count = 0
    for b in range(blocks):
        p = b % r
        factors = [table(n, rng) for _ in range(r)]
        rows = {}
        for y in range(n):
            rows[0, p, y] = factors[p][y]
            for g in (0, 1):
                a = p ^ (1 << g)
                rows[1, a, y] = [h * sign(j) * (j % 2 == g)
                                  for j, h in enumerate(factors[a][y])]
        before = sum(scores[key] for key in rows)
        updated = {k: scores[k] / (1 + eta * dot(x, x) / n**2)
                   for k, x in rows.items()}
        z = []
        for j in range(n):
            slope = sum(updated[k] * dot(z, x) * x[j] for k, x in rows.items())
            z.append(-1 if slope > 0 else 1)
        for key, row in rows.items():
            sq = dot(z, row)**2
            loads[key] += sq
            scores[key] = updated[key] * (1 + eta * sq / n**2)
        assert sum(scores[key] for key in rows) <= before

        for a, y in product(range(r), range(n)):
            h = factors[a][y]
            for i, swap in [(0, False), (1, False), (1, True)]:
                raw = sum(w(a ^ p, v) * h[j] * z[j]
                          * (bank(v, j, swap) if i else 1)
                          for v in range(r) for j in range(n))
                pred = r * dot(z, rows.get((i, a, y), []))
                if swap:
                    change = sum(2 * sign(j) * z[j] * h[j] * (w(a ^ p, 1) - 1)
                                 for j in range(0, n, 2))
                    assert abs(change) <= 2 * n
                    pred += change
                assert raw == pred
                count += 1
    return count, Fraction(max(loads.values()) * r**2, d)


def quartet(r, n, rng):
    """The extracted coefficient is independent of the shape of the returned word."""
    changes = 0
    for swapped in (False, True):
        for a in range(0, r, 4):
            for j in range(n):
                if sign(j) < 0:
                    continue
                # Verify the linear map before testing actual masks.
                for v in range(r):
                    total = sum(w(k, v) * (1 - bank(v, j, swapped))
                                for k in range(a, a + 4))
                    assert total == 8 * (swapped and j % 2 == 0 and v == 0)
                for _ in range(50):
                    word = [rng.choice((-1, 1)) for _ in range(r)]
                    total = sum(w(k, v) * word[v] * (1 - bank(v, j, swapped))
                                for k in range(a, a + 4) for v in range(r))
                    assert total == (8 * word[0] if swapped and j % 2 == 0 else 0)
                    changes += 1
    return changes


def digits(p, rng):
    n = 4 * p
    private = table(p, rng)
    slots = [[j for j in range(n) if j % 2 == g and sign(j) == 1] for g in [1, 0]]
    assert all(len(group) == p for group in slots)
    wanted = [1] * p
    actual = [0] * p
    steps = (2 * p).bit_length()
    for bit in range(steps):
        available = [x[:] for x in slots]
        placement = [available[v % 2].pop() for v in wanted]
        z = [rng.choice((-1, 1)) if j % 2 == 0 else 0 for j in placement]
        assert all((x - y) % 2 == 0 for x, y in zip(wanted, z))
        wanted = [(x - y) // 2 for x, y in zip(wanted, z)]
        for y, row in enumerate(private):
            actual[y] += dot(row, z) << bit
    assert all((x + p) % (1 << steps) - p == sum(row)
               for x, row in zip(actual, private))
    return p * steps


if __name__ == "__main__":
    random = Random(82469)
    for size, width, length in [(4, 8, 32), (8, 8, 128), (8, 16, 128)]:
        marginals(width, size)
        count, ratio = choose(size, width, length, random)
        print("n, r, B", size, width, length, "coefficients", count,
              "max squared load", ratio, "quartet words", quartet(width, size, random))
    print("digit products by coordinate", sum(digits(p, random)
                                               for p in (2, 4, 8, 16, 32) for _ in range(50)))
