"""Small checks of the class-product test and the simultaneous parity sampler."""

from collections import Counter
from math import exp, ceil, log, cosh
from entropy_check import walsh
from flats_check import fwht, sign


def sample(n, support, delta):
    sums = fwht([int(x in support) for x in range(n)])
    ntrials = 1 + ceil(2 * log(2 * n) / (delta * delta))
    dev = [0] * n
    count = Counter()
    for _ in range(ntrials):
        # Subtract the target mean for the NEXT choice before transforming.
        base = [(v - s) / len(support) for v, s in zip(dev, sums)]
        weights = [exp(delta * v) - exp(-delta * v) for v in base]
        choices = fwht(weights)
        pick = min(support, key=lambda x: choices[x])

        def direct(x):
            return sum(2 * cosh(delta * (t + sign(x & j))) for j, t in enumerate(base))

        assert direct(pick) <= min(map(direct, support)) + 1e-10
        if n == 8 and not count:
            # The unshifted weights would all be zero, selecting 0.
            assert support[0] == 0 and direct(0) > direct(1) + 0.0005
            c = cosh(2 * delta / 5)
            assert (
                abs(direct(0) - direct(1) - 4 * (c - 1) ** 2 * (4 * c * c + 2 * c - 1))
                < 1e-12
            )
        count[pick] += 1
        for s in range(n):
            dev[s] += sign(pick & s) * len(support) - sums[s]
    # Check final deviations by independent exact integer arithmetic.
    observed = fwht([count[i] for i in range(n)])
    num = max(abs(u * len(support) - ntrials * v) for u, v in zip(observed, sums))
    assert num < delta * ntrials * len(support)
    return ntrials, num, ntrials * len(support)


def product_check(n):
    w = walsh(n)
    # Arbitrary observed row/column classes, not necessarily affine.
    u = [x * x % 7 for x in range(n)]
    v = [x * x * x % 11 for x in range(n)]
    classes = {j: [x for x, t in enumerate(u) if t == j] for j in set(u)}
    cases = 0
    for r in range(1, 12):
        ph = {j: [sign(j * r & t) for t in v] for j in classes}
        p = [[ph[u[x]][y] * w[x][y] for y in range(n)] for x in range(n)]
        for j, rows in classes.items():
            for other_id, others in classes.items():
                chars = fwht([a * b for a, b in zip(ph[j], ph[other_id])])
                rj = fwht([int(x in rows) for x in range(n)])
                rl = fwht([int(x in others) for x in range(n)])
                counts = fwht([a * b for a, b in zip(rj, rl)])
                freq = Counter()
                for x in rows:
                    for z in others:
                        actual = sum(a * b for a, b in zip(p[x], p[z]))
                        assert actual == chars[x ^ z]
                        freq[x ^ z] += 1
                        cases += 1
                assert all(n * freq[i] == counts[i] for i in range(n))
    return cases


if __name__ == "__main__":
    print("first-choice regression", sample(8, [0, 1, 2, 4, 7], 0.25))
    for support in ([0, 1, 3, 8, 15], [x for x in range(32) if x * x % 17 < 9]):
        print("sampler", sample(32, support, 0.25))
    print("class pairs with multiplicity", product_check(32))
