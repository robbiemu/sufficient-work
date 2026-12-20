"""Small primitive replay for powers.md. Only Python integers enter the main path.
All coefficient and phase recovery is by comparisons and arithmetic.
"""

from math import isqrt
from random import Random
from itertools import product
from functools import reduce


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def times(x, a):
    return (x[0] * a, x[1] * a)


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[1] * y[0] + x[0] * y[1])


def csum(it):
    return reduce(add, it, (0, 0))


def cmulall(it):
    return reduce(cmul, it, (1, 0))


def small_powers(x):
    a = [1]
    while a[-1] < x:
        a.append(2 * a[-1])
    return a


def power2(n):
    return small_powers(n)[-1]


def level(n):
    return len(small_powers(n)) - 1


def search_nonnegative(limit, accept):
    res = 0
    for step in reversed(small_powers(limit)):
        if res + step <= limit and accept(res + step):
            res += step
    return res


def round_ratio(y, divisor, limit):
    # Recover nearest integer with clipping to [-limit,limit].
    mag = search_nonnegative(limit, lambda v: (2 * v - 1) * divisor <= 2 * abs(y))
    return mag if y >= 0 else -mag


def phases(largest, V):
    c, s = 0, V
    out = {}
    t = 2
    while t <= largest:
        if t == 2:
            root = (-V, 0)
        else:
            if t >= 8:
                c = search_nonnegative(V, lambda v: 2 * v * v <= V * (V + c))
                s = round_ratio(s * V, 2 * c, V)
            root = (c, s)
        values = [(V, 0)]
        for _ in range(1, t):
            val = cmul(values[-1], root)
            values.append(tuple(round_ratio(x, V, V) for x in val))
        out[t] = values
        t *= 2
    return out


def fft(values, tw, V, inverse=False):
    n = len(values)
    if n == 1:
        return values
    half = n // 2
    a = [times(v, V) for v in fft(values[::2], tw, V, inverse)]
    b = fft(values[1::2], tw, V, inverse)
    out = [None] * n
    for j in range(half):
        u, v = tw[n][j]
        prod = cmul(b[j], (u, v if inverse else -v))
        out[j] = add(a[j], prod)
        out[j + half] = add(a[j], times(prod, -1))
    return out


def inverse2(grid, tw, V):
    temp = [fft(row, tw, V, True) for row in grid]
    return list(zip(*(fft(col, tw, V, True) for col in zip(*temp))))


def decode(value, powers, H):
    # The powers here are 1,Z,...,Z^(D-1). Test exact signed recovery.
    out = []
    steps = list(reversed(small_powers(H)))
    for p in reversed(powers):
        sign = 1 if value >= 0 else -1
        mag = 0
        rem = 2 * abs(value) + p
        # Doubling precomputes the comparison multiples. No packed bit reads.
        # Repeated doubling by multiplication powers of two is a test-only speedup.
        for step in steps:
            mul = (2 * step) * p
            if mag + step <= H and rem >= mul:
                rem -= mul
                mag += step
        out.append(sign * mag)
        value -= sign * mag * p
    assert value == 0
    return out[::-1]


def replay(m, d, J, lists, X, P, *, collect=False):
    n = len(lists)
    k = len(lists[0])
    a = power2(2 * m)
    b = power2(d)
    M = a * b
    r = level(M)
    U = 8 * (d + 1) * (J + 1) * M * M
    T = 16 * M * M * n * (k + 1) * (M * U) ** k
    V = 64 * M**3 * T
    R = k * (b - 1) + 1
    D = (k * (a - 1) + 1) * R
    H = n * (M * U * V**r) ** k
    Z = 8 * H
    zs = [1]
    for _ in range(D - 1):
        zs.append(zs[-1] * Z)
    tw = phases(max(a, b), V)

    def colcode(A, j, L, stride):
        co = fft([(row[j], 0) for row in A] + [(0, 0)] * (L - len(A)), tw, V)
        return csum(times(x, zs[h * stride]) for h, x in enumerate(co))

    code = [
        csum(cmul(colcode(X[term], j, a, R), colcode(P[term], j, b, 1)) for term in (0, 1))
        for j in range(d)
    ]

    def encode_row(subset):
        return csum(times(code[j], eps) for j, eps in subset)

    packed = csum(cmulall(encode_row(sub) for sub in lists[s]) for s in range(n))
    coeff = list(zip(*(decode(val, zs, H) for val in packed)))
    folded = [[(0, 0) for _ in range(b)] for _ in range(a)]
    for x in range(k * (a - 1) + 1):
        for y in range(R):
            folded[x % a][y % b] = add(folded[x % a][y % b], coeff[x * R + y])
    out = inverse2(folded, tw, V)
    den = V ** (r * (k + 1))

    def direct(i, p, sub):
        if i >= 2 * m or p >= d:
            return 0
        return sum(e * sum(X[term][i][j] * P[term][p][j] for term in range(2)) for j, e in sub)

    recovered = []
    for i, p in product(range(a), range(b)):
        truth = sum(
            reduce(lambda x, y: x * y, (direct(i, p, sub) for sub in entries), 1)
            for entries in lists
        )
        x, y = out[i][p]
        assert 16 * abs(x - den * M**k * truth) <= den and 16 * abs(y) <= den
        rounded = round_ratio(x, den * M**k, n * (2 * d * J) ** k)
        assert rounded == truth
        if collect and i < 2 * m and p < d:
            recovered.append(rounded)
    return tuple(recovered) if collect else (M, D)


def small_suite():
    rng = Random(2039610)
    scalars = coeffs = 0
    cases = [
        (1, 1, 17, 1),
        (1, 1, 9, 5),
        (1, 2, 7, 2),
        (1, 2, 4, 3),
        (1, 3, 5, 2),
        (2, 2, 3, 2),
        (3, 1, 5, 2),
        (1, 5, 9, 1),
        (1, 2, 2, 4),
        (1, 2, 7, 2),
    ]
    for idx, (m, d, J, k) in enumerate(cases):
        X = [
            [[rng.randrange(-J, J + 1) for j in range(d)] for i in range(2 * m)] for term in (0, 1)
        ]
        P = [
            [[1 if term == 0 else rng.choice((-1, 1)) for j in range(d)] for p in range(d)]
            for term in (0, 1)
        ]
        lists = [
            [[(j, rng.choice((-1, 1))) for j in range(d) if rng.randrange(5)] for f in range(k)]
            for s in range(2)
        ]
        if idx == 2:  # a difference of squares
            lists = [[[(0, 1), (1, 1)]] * 2, [[(0, 1), (1, -1)], [(0, -1), (1, 1)]]]
        if idx == 8:  # fourth powers, including a signed difference
            lists = [[[(0, 1), (1, 1)]] * 4, [[(0, 1), (1, -1)]] * 4]
        if idx == 9:  # exact cancellation
            lists = [[[(0, 1), (1, -1)], [(1, 1)]], [[(0, -1), (1, 1)], [(1, 1)]]]
        M, D = replay(m, d, J, lists, X, P)
        scalars += M
        coeffs += 2 * D
    print(
        "packed cases", len(cases), "padded scalar outputs", scalars, "signed coefficients", coeffs
    )
    # A separate larger root-generation check. Here the real-valued reference
    # uses an exact half-angle interval for the primitive eighth root.
    V = 64 * 64**3 * 10**12
    roots = phases(64, V)
    assert abs(roots[8][1][0] - isqrt(V * V // 2)) <= 1
    for t in (2, 4, 8, 16, 32, 64):
        for h, w in enumerate(roots[t]):
            square = cmul(w, w)
            expected = times(roots[t][(2 * h) % t], V)
            assert all(abs(x - y) * 10**12 <= V * V for x, y in zip(square, expected))
    print("rational unit-phase powers checked", sum(map(len, roots.values())))


if __name__ == "__main__":
    small_suite()
