"""A reusable one-axis code for signed integer sum-of-product queries."""

from itertools import product
from math import prod
from random import Random

from powers_check import (
    add,
    cmulall,
    csum,
    decode,
    fft,
    level,
    phases,
    power2,
    replay,
    round_ratio,
    times,
)


def make_slice_encoder(C, J, d, lists):
    rows, n, k = len(C[0]), len(lists), len(lists[0])
    a = power2(rows)
    r = level(a)
    U = 8 * (d + 1) * (J + 1) * a * a
    T = 16 * a * a * n * (k + 1) * (a * U) ** k
    V = 64 * a**3 * T
    H = n * (a * U * V**r) ** k
    powers = [1]
    for _ in range(k * (a - 1)):
        powers.append(powers[-1] * 8 * H)
    phases_by_size = phases(a, V)

    def column(data, j):
        num = [(row[j], 0) for row in data] + [(0, 0)] * (a - rows)
        return csum(times(z, b) for z, b in zip(fft(num, phases_by_size, V), powers))

    codes = [[column(data, j) for j in range(d)] for data in C]

    def recover(D, u):
        merged = [csum(times(codes[t][j], D[t][u][j]) for t in (0, 1)) for j in range(d)]
        packed = csum(
            cmulall(csum(times(merged[j], sign) for j, sign in sub) for sub in factors)
            for factors in lists
        )
        coeff = list(zip(*(decode(z, powers, H) for z in packed)))
        folded = [(0, 0)] * a
        for j, value in enumerate(coeff):
            folded[j % a] = add(folded[j % a], value)
        den = V ** (r * (k + 1))
        out = fft(folded, phases_by_size, V, inverse=True)
        answer = []
        for x, y in out:
            value = round_ratio(x, den * a**k, n * (2 * d * J) ** k)
            assert 16 * max(abs(x - value * den * a**k), abs(y)) <= den
            answer.append(value)
        assert not any(answer[rows:])
        return answer[:rows]

    return recover


def trial(rng, m, d, k):
    J = 13
    X = [[[rng.randint(-J, J) for _ in range(d)] for _ in range(2 * m)] for _ in (0, 1)]
    P = [[[rng.choice([-1, 1]) if t else 1 for _ in range(d)] for _ in range(d)] for t in (0, 1)]
    lists = [
        [[(j, rng.choice([-1, 1])) for j in range(d) if rng.randrange(3)] for _ in range(k)]
        for _ in range(2)
    ]
    # Avoid constructing the long two-axis code in the larger rectangular cases.
    public = None
    if power2(2 * m) * power2(d) * k <= 40:
        public = replay(m, d, J, lists, X, P, collect=True)
    from_x = make_slice_encoder(X, J, d, lists)
    from_p = make_slice_encoder(P, J, d, lists)
    first = [from_x(P, p) for p in range(d)]
    second = [from_p(X, i) for i in range(2 * m)]
    for i, p in product(range(2 * m), range(d)):
        terms = [X[0][i][j] * P[0][p][j] + X[1][i][j] * P[1][p][j] for j in range(d)]
        truth = sum(prod(sum(terms[j] * sign for j, sign in sub) for sub in sets) for sets in lists)
        assert truth == first[p][i] == second[i][p]
        if public is not None:
            assert truth == public[i * d + p]
    return 2 * m * d


if __name__ == "__main__":
    rng = Random(9081)
    cases = [(1, 1, 1), (1, 5, 2), (2, 2, 4), (3, 5, 3), (4, 1, 5), (5, 3, 1)]
    print("cases", len(cases), "output cells", sum(trial(rng, *case) for case in cases))
