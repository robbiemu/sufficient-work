"""Small exact reconstruction checks including the packed products."""

import random


def columns(matrix, n):
    return [list(col) for col in zip(*matrix)] if matrix else [[] for _ in range(n)]


def recover(A, p=131):
    d = len(A)
    assert d < p
    Z = 2 * d * p * p + 1
    powers = [Z**i for i in range(d)]

    def mul(rows, v):
        codes = [
            sum(x * power for x, power in zip(col, powers))
            for col in columns(rows, len(v))
        ]
        value = sum(c * x for c, x in zip(codes, v))
        res = [0] * len(rows)
        for k in reversed(range(len(rows))):
            low, h = 0, d * p * p
            while low + 1 < h:
                m = (low + h) // 2
                if m * powers[k] <= value:
                    low = m
                else:
                    h = m
            res[k] = low % p
            value -= low * powers[k]
        assert value == 0
        return res

    J = []
    B = []
    inverse = []
    q = 0
    for row in A:
        y = [(row[j] % p if j not in J else 0) for j in range(d)]
        q += d - len(J)
        x = [(-r) % p for r in mul(inverse, mul(B, y))]
        for j, sign in zip(J, x):
            y[j] = sign
        assert [sign % p for sign in row] == y
        z = mul(columns(B, d), mul(columns(inverse, len(J)), x))
        z = [(a - b) % p for a, b in zip(y, z)]
        assert not any(z[j] for j in J)
        j = next(i for i, r in enumerate(z) if r)
        div = pow(z[j], -1, p)
        u = [r[j] for r in B]
        B.append([(v * div) % p for v in z])
        w = mul(inverse, u)
        for r, t in zip(inverse, w):
            r.append((-t) % p)
        inverse.append([0] * len(J) + [1])
        J.append(j)
    assert 2 * q == d * (d + 1)


def tree(d):
    if d == 1:
        return [[random.choice([-1, 1])]]
    X, Y = tree(d // 2), tree(d // 2)
    comb = [x + [s * t for t in y] for x, y in zip(X, Y) for s in [-1, 1]]
    random.shuffle(comb)
    return columns(comb, d) if random.choice([True, False]) else comb


random.seed(9083)
for d in [1, 2, 4, 8, 16, 32, 64]:
    for _ in range(4):
        recover(tree(d))
print("28 recursive signed Hadamards passed including integer code decoding")
