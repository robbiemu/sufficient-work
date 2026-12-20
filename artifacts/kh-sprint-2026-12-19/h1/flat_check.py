"""Finite illustrations for flat.md and all-bases.md. No asymptotic claim is tested."""

from itertools import permutations, product
from math import ceil, exp, factorial, fsum, log, log2, sqrt


def sign(t, y):
    return 1 - 2 * ((t & y).bit_count() % 2)


def transform(v):
    out = list(v)
    size = 1
    while size < len(out):
        for i in range(0, len(out), 2 * size):
            for j in range(i, i + size):
                x, y = out[j], out[j + size]
                out[j], out[j + size] = x + y, x - y
        size *= 2
    return out


def bent():
    for k in range(5, 17):
        d = 1 << k
        lam = sqrt(2 * log(4 * d))
        h = ceil(k / 2 - log2(lam))
        assert 0 < 2 * h <= k
        values = []
        probes = 0
        # The oracle sees only a single row and a physical index.
        labels = [(83 * i + 1) % d for i in range(d)]
        for y in labels:
            a = sum((1 << j) for j in range(h) if sign(1 << j, y) < 0)
            values.append(sign(a << h, y))
            probes += h + 1
        b = [0] * d
        for i, y in enumerate(labels):
            b[y] = values[i]
        peak = max(map(abs, transform(b)))
        assert peak == 1 << (k - h) and peak <= lam * sqrt(d)
        assert probes == d * (h + 1)
    print("partial bent widths=12 final peak", peak, "queries", probes)


def arbitrary_basis():
    # The switch of the manuscript. In integer order, the first pair is high.
    def a(i, j):
        return sign(i, j) * (-1 if i % 4 == 1 and j // 4 == 2 else 1)

    domain = tuple(range(16))
    for i, j in product(domain, repeat=2):
        assert sum(a(i, y) * a(j, y) for y in domain) == 16 * (i == j)
    assert [y for y in domain if all(a(i, y) == 1 for i in (1, 2, 3))] == [0, 4, 12]
    # Visit every cell obtained by successive row tests, in any order.
    cells = {domain}
    pending = [domain]
    while pending:
        c = pending.pop()
        row_sums = [sum(a(t, y) for y in c) for t in domain]
        assert sum(v * v for v in row_sums) == 16 * len(c)
        if len(c) == 1:
            continue
        t = min(domain, key=lambda i: abs(row_sums[i]))
        assert abs(row_sums[t]) <= sqrt(len(c)) and abs(row_sums[t]) < len(c)
        for i, bit in product(domain, (-1, 1)):
            child = tuple(y for y in c if a(i, y) == bit)
            if child and child not in cells:
                cells.add(child)
                pending.append(child)
    print("switched table cells", len(cells), "including an odd cell of size three")


def prices():
    # Test the coordinate estimates with smaller scales. The analytic word law
    # is infinite. A finite prefix is checked against the next larger prefix.
    a, eta, small = 1 / 16, 1 / 16, 1 / 256
    cap = log(2) - 0.5
    for s in (0, 1):

        def objective(z):
            return 1 - exp(-z) - (1 - s) * z

        for i in range(2001):
            z = i / 2000
            v = max(0, z - a * exp(z))
            assert objective(v) - objective(z) >= a * ((1 - s) * exp(z) - 1) - 5 * a * a
            g = 0.5 - max(z - cap, 0)
            assert 0 <= z + a * g <= 1
            diff = objective(z) + (1 - s) * min(z, cap) - s / 2 + (exp(-z) - 1 + s) * g
            assert abs(diff - ((1 - exp(-z)) / 2 - exp(-z) * max(z - cap, 0))) < 1e-14
            assert diff >= -1e-14

    d = 4
    letters = [(j,) for j in range(d)] + [
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 2),
        (1, 3),
        (2, 3),
        tuple(range(d)),
        (),
    ]
    den = 2 * len(letters)

    def append(z, c):
        if not c:
            return tuple(x + a * (0.5 - max(x - cap, 0)) for x in z)
        return tuple(max(0, x - a * exp(x)) if j in c else x for j, x in enumerate(z))

    law = [((0,) * d, 0.5)]
    step = law
    for _ in range(3):
        step = [(append(z, c), p / den) for z, p in step for c in letters]
        law.extend(step)
    mass = fsum(p for _, p in law)
    for seen in product((0, 1), repeat=d):

        def f(z):
            return fsum(1 - exp(-x) - x * (1 - s) for x, s in zip(z, seen))

        big = log(fsum(p * exp(eta * f(z)) for z, p in law) / mass) / eta
        total = fsum(p * exp(small * f(z)) for z, p in law)
        mean = fsum(p * exp(small * f(z)) * f(z) for z, p in law) / total
        assert big >= (1 - small / eta) * mean + log(total / mass) / eta - 1e-13
        for c in letters:
            # Take the shorter prefix when appending.
            assert (
                fsum(p * exp(small * f(append(z, c))) for z, p in law[: -len(step)])
                <= den * total
            )
    print("price grid=4002 exposed sets=16 prefix words", len(law))


def permanents():
    # Weighted Bregman estimate via independent retention, exact enumeration
    # of matchings and floating point evaluation of the per-row expectations.
    cases = 0
    for n in (1, 2, 3):
        sites = list(range(n))
        probabilities = [exp((j % 2 - 1) * (log(2) - 0.5)) for j in sites]
        factors = {}
        for row in range(1 << n):
            cols = [j for j in sites if row >> j & 1]
            est = 0.0
            for choices in product((0, 1), repeat=len(cols)):
                size = sum(choices)
                if not size:
                    continue
                prob = 1
                for c, j in zip(choices, cols):
                    prob *= probabilities[j] if c else 1 - probabilities[j]
                est += prob * factorial(size) ** (1 / size)
            assert est <= (sum(probabilities[j] for j in cols) + 4 * log(2 * n)) / exp(
                1
            )
            factors[row] = est
        for rows in product(range(1 << n), repeat=n):
            count = sum(
                all(row >> j & 1 for row, j in zip(rows, pi))
                for pi in permutations(sites)
            )
            rhs = 1
            for r, p in zip(rows, probabilities):
                rhs *= factors[r] / p
            assert count <= rhs + 1e-12
            cases += 1
    print("weighted graphs", cases)


if __name__ == "__main__":
    bent()
    arbitrary_basis()
    prices()
    permanents()
