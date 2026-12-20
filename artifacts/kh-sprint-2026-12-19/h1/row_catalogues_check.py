"""Exact finite replay of the row catalogue decoder with a fixed sample.

Checks a single legal message and the role of each filter. This does not test
Poisson probabilities, asymptotic bounds or the construction of probe lists.
"""

from collections import Counter
from fractions import Fraction as F


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def distance(x, y):
    return F(len(x) - dot(x, y), 2 * len(x))


def q(x, y, row):
    return F(dot(x, row) - dot(y, row), 2 * len(row))


def decode(a, catalogues, s, sample, large):
    d = len(a)
    sampled = dict(sample)
    known = {j: catalogues[j][k] for j, k in sample + large}
    u = [F(0)] * d
    for (j, k), count in Counter(sample).items():
        row = catalogues[j][k]
        for i in range(d):
            u[i] += count * q(a[j], row, a[i]) ** 2 / (s * distance(a[j], row))

    answer = dict(known)
    # Keep all rejection reasons to detect a candidate excluded by just one test.
    rejected = {}
    for i in range(d):
        if i in known:
            continue
        for r in catalogues[i]:
            reasons = set()
            if distance(a[i], r) >= F(1, 4):
                reasons.add("cutoff")
            if any(dot(known[j], r) for j in sampled if j != i):
                reasons.add("witness")
            if any(abs(dot(a[j], r)) > 4 * d * u[j] for j in range(d) if j != i):
                reasons.add("estimate")
            if reasons:
                rejected[i, r] = reasons
            else:
                assert i not in answer
                answer[i] = r
    return [answer[i] for i in range(d)], u, rejected


def main():
    d = 32
    ids = range(d)
    a = [tuple((-1) ** (i & j).bit_count() for j in ids) for i in ids]

    # Switch the first eight rows on four columns, then swap rows 0 and 8.
    def switched(i):
        return tuple(-x if j % 8 == 0 else x for j, x in enumerate(a[i]))

    b = [switched(i) if i < 8 else a[i] for i in ids]
    b[0], b[8] = b[8], b[0]
    for h in (a, b):
        assert all(dot(h[i], h[j]) == d * (i == j) for i in ids for j in ids)

    cat = [[row] for row in a]
    cat[0].append(a[8])
    cat[8].append(switched(0))
    for i in range(1, 8):
        cat[i].extend([switched(i), tuple(-x for x in switched(i))])
    for i in range(9, d):
        cat[i].append(tuple(-x if j in (1, 17) else x for j, x in enumerate(a[i])))
    cat[16].append(switched(1))  # A witness set of weight exactly 1/8.

    rho = [distance(a[i], b[i]) for i in ids]
    assert sum(rho) == F(15, 8)
    Q = [[q(a[j], b[j], a[i]) for i in ids] for j in ids]
    assert Q[8][1] == F(1, 8) and Q[1][8] == 0
    for i in ids:
        assert sum(Q[j][i] ** 2 for j in ids) == rho[i]
        for j in ids:
            assert Q[j][i] == -q(a[i], b[i], b[j])
            assert abs(Q[j][i]) <= min(rho[i], rho[j])

    s = 256 * (4 * d * max(map(len, cat)) - 1).bit_length()
    code = [(i, cat[i].index(b[i])) for i in ids]
    large = [code[i] for i in ids if rho[i] >= F(1, 4)]
    sample = [code[0]] * (s // 2) + [code[1]] * (s // 2) + [code[2]] * (3 * s // 8)
    assert len(large) <= 4 * sum(rho) and len(sample) <= 4 * s * sum(rho)
    assert set(dict(large)) == {0, 8} and set(dict(sample)) == {0, 1, 2}

    sampled = set(dict(sample))
    heavy = 0
    for i in ids:
        for r in cat[i]:
            witnesses = {j for j in ids if j != i and dot(b[j], r)}
            weight = sum(rho[j] for j in witnesses)
            if i == 16 and r == switched(1):
                assert witnesses == {1} and weight == F(1, 8)
            if weight >= F(1, 8):
                heavy += 1
                assert witnesses & sampled

    answer, u, rejected = decode(a, cat, s, sample, large)
    assert u == [F(23, 64)] + [F(7, 64)] * 7 + [F(1, 4)] + [0] * 23
    assert all(rho[i] <= 2 * u[i] <= 3 * rho[i] for i in ids)
    assert answer == b and heavy == 17
    changed_unsent = {i for i in ids if rho[i]} - sampled - set(dict(large))
    assert changed_unsent == set(range(3, 8))
    for i in changed_unsent:
        assert rho[i] == F(1, 8)
        assert rejected[i, a[i]] == {"witness"}
        assert rejected[i, cat[i][2]] == {"cutoff"}
    for i in range(16, d):
        assert rejected[i, cat[i][1]] == {"estimate"}
    print(
        "sample",
        len(sample),
        "heavy pairs hit",
        heavy,
        "changed rows decoded",
        len(changed_unsent),
    )


if __name__ == "__main__":
    main()
