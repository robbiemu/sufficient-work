"""Small exact checks of Sidon bank moments, a missed-coset violation, and repair."""

from itertools import combinations, product
from math import log, sqrt


def mul(x, y, polynomial):
    t, a = 1 << (polynomial.bit_length() - 1), 0
    while y:
        if y & 1:
            a ^= x
        x <<= 1
        if x & t:
            x ^= polynomial
        y >>= 1
    return a


def graph(polynomial):
    b = polynomial.bit_length() - 1
    return [x | (mul(x, mul(x, x, polynomial), polynomial) << b) for x in range(1 << b)]


def sign(u, v):
    return (-1) ** ((u & v).bit_count() % 2)


def span(basis):
    s = {0}
    for u in basis:
        s |= {v ^ u for v in s}
    return tuple(sorted(s))


def subs(k, r):
    d = 1 << k
    return {s for b in combinations(range(1, d), r) if len(s := span(b)) == 1 << r}


def reps(d, U):
    return [v for v in range(d) if v == min(v ^ u for u in U)]


def moments(k):
    d = 1 << k
    S = graph(0b111)
    T = len(S)
    cases = 0
    for r in range(1 + k // 2):
        for U in subs(k, r):
            a = d // len(U)
            R = reps(d, U)
            cells = {}
            for j, y in enumerate(S):
                cells.setdefault(tuple(sign(y, u) for u in U), []).append(j)
            assert len(R) == a
            total_pairs = sum(len(c) ** 2 for c in cells.values())
            assert total_pairs <= T + 2 * (a - 1)
            for mask in product([1, -1], repeat=T):
                X = [
                    abs(sum(sign(S[j], x) * mask[j] for j in c)) for c in cells.values() for x in R
                ]
                assert sum(v * v for v in X) == a * T
                assert sum(v**4 for v in X) == a * (3 * total_pairs - 2 * T)
                assert 9 * sum(X) ** 2 >= a * T**3
                cases += 1
    print("moments", k, cases)


def failure():
    S = graph(0b1000011)
    T = len(S)
    d = T * T
    assert len({x ^ y for x, y in combinations(S, 2)}) == T * (T - 1) // 2
    mask = [sign(x & 21, x >> 1) for x in range(T)]
    baseline = max(abs(sum(s * sign(x, y) for y, s in zip(S, mask))) for x in range(d))
    bound = sqrt(2 * log(4 * d) * T)
    assert baseline < bound
    # U varies in low bits and R has high label 1. Probe axes and swapped diagonal.
    row = T
    vals = [s * sign(row, y) for y, s in zip(S, mask)]
    sigma = 1 if vals[0] + vals[1] >= 0 else -1
    flips = {x for x, v in enumerate(vals) if x >= 2 and sigma * v < 0}
    assert flips and 0 not in flips and 1 not in flips
    peak = abs(sum(v * (-1 if x in flips else 1) for x, v in enumerate(vals)))
    assert peak >= T - 2 > bound
    # Verify orthogonality for every crossing row difference by factorization.
    for delta in range(T, d):
        assert sum(sign(delta, j * T) for j in range(T)) == 0
    print(
        "failure",
        d,
        "baseline",
        baseline,
        "target",
        round(bound, 4),
        "peak",
        peak,
        "flips",
        len(flips),
        "min_hits_per_R",
        T - int(bound),
    )


def repair():
    # All quotients of dimension 1,2 in six bits. q=16>5(4-1).
    generators = []
    for b in range(16):
        p = [1]
        for _ in range(5):
            p.append(mul(p[-1], b, 0b10011))
        generators.append(p)
    count = 0
    for r in [1, 2]:
        for U in subs(6, r):

            def good(p):
                values = {sum((sign(a, y) < 0) << i for i, y in enumerate(p)) for a in range(16)}
                return len({tuple(sign(x, u) for u in U) for x in values}) == 1 << r

            assert any(good(p) for p in generators)
            count += 1
    print("repair", count)


if __name__ == "__main__":
    moments(4)
    moments(5)
    failure()
    repair()
