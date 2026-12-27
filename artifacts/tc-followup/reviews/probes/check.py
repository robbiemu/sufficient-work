"""Independent exact checks for the three perfect-set probe caps. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, isqrt


K, N = 16, 64
ALPHA = Q(1, 20)


def miss(k, n, r, s, t):
    left = Q(comb(k - s, r), comb(k, r))
    right = Q(comb(n - t, r), comb(n, r))
    return left + right - left * right


def tiny(k, n):
    """Exhaust all small ID lists and both within-group permutations."""
    ids = range(k + n)
    histories = strata = 0
    for r in range(1, min(k, n) + 1):
        # Every two-group full word and every sampled subset on a bad word.
        for inside in combinations(ids, k):
            outside = tuple(i for i in ids if i not in inside)
            if sum(i < k for i in outside) < r:
                continue
            for s, t in product(range(k + 1), range(n + 1)):
                draws = product(combinations(inside, s), combinations(outside, t))
                passes = sum(max(a, default=-1) < min(b, default=k+n) for a, b in draws)
                assert Q(passes, comb(k, s) * comb(n, t)) <= miss(k, n, r, s, t)
                strata += 1

        # Within every relative order of a particular list on the perfect
        # word, measure the exact frequency of agreement with the bad word.
        coupled = []
        for a, b in product(permutations(range(k)), permutations(range(k, k + n))):
            coupled.append((a + b, a[:-r] + b[:r] + a[-r:] + b[r:]))
        for d in range(k + n + 1):
            for seq in permutations(ids, d):
                s = sum(i < k for i in seq)
                total, agree = Counter(), Counter()
                for good, bad in coupled:
                    order = tuple(i for i in good if i in seq)
                    total[order] += 1
                    agree[order] += order == tuple(i for i in bad if i in seq)
                for order, count in total.items():
                    assert Q(agree[order], count) == miss(k, n, r, s, d - s)
                    histories += 1
    print(f"tiny k={k} n={n} bad-word/split checks={strata} list/order checks={histories}")


def ordered_samples(r):
    """Scan the extremal word, counting subsequences with zero or one inversion."""
    counts = Counter({(0, 0, 0): 1})
    for symbol in "I" * (K - r) + "O" * r + "I" * r + "O" * (N - K - r):
        after = counts.copy()  # Skip this ID.
        for (s, t, crossings), ways in counts.items():
            if symbol == "O":
                after[s, t + 1, crossings] += ways
            elif t + crossings <= 1:
                after[s + 1, t, t + crossings] += ways
        counts = after
    return counts


def prices(r):
    counts = ordered_samples(r)
    options = [[] for _ in range(N + 1)]
    for s, t in product(range(K + 1), range(N - K + 1)):
        q = Q(counts[s, t, 0], comb(K, s) * comb(N - K, t))
        assert q == miss(K, N - K, r, s, t)
        options[s + t].append((q, s, t))
    best = [min(row) for row in options]
    assert all(a[0] >= b[0] for a, b in zip(best, best[1:]))
    cap = next(b for b, (q, _, _) in enumerate(best) if q <= ALPHA)
    assert cap == {5: 31, 1: 62}[r]
    print(f"r={r} splits={sum(map(len, options))} minimum cap={cap}")
    for b in sorted({32, cap - 1, cap}):
        q, s, t = best[b]
        p = min(1, ALPHA / q) if q else 1
        print(f"  b={b} s={s} t={t} clean risk={q} best perfect coverage={p}")
    if r == 5:
        assert best[30:33] == [(Q(6697, 131976), 8, 22), (Q(1683, 39104), 9, 22),
                               (Q(2791, 78208), 9, 23)]
        assert ALPHA / best[30][0] == Q(32994, 33485)
        frozen = Q(counts[10, 22, 0] + counts[10, 22, 1], comb(16, 10) * comb(48, 22))
        assert frozen == Q(1189, 25662) < ALPHA
        print(f"  separate 10+22 pilot allowing one inversion, risk={frozen}")
    else:
        assert best[32] == (Q(2, 3), 16, 16) and ALPHA / best[32][0] == Q(3, 40)
        assert best[61:63] == [(Q(1, 16), 16, 45), (Q(1, 24), 16, 46)]
    higher, lower = best[cap - 1][0], best[cap][0]
    weight = (ALPHA - lower) / (higher - lower)
    assert 0 < weight < 1 and weight * higher + (1 - weight) * lower == ALPHA
    print(f"  mixing caps {cap - 1} and {cap} with first weight={weight}"
          f" gives expected perfect probes={cap - weight}")


# Each pair of endpoints encloses one coordinate in integer units. Constants
# are singletons. All operations are outward, including square roots below.
def times(c, interval):
    a, b = interval
    return (c * a, c * b) if c >= 0 else (c * b, c * a)


def add(*vectors):
    return [(sum(x for x, _ in col), sum(y for _, y in col)) for col in zip(*vectors)]


def multiply(c, vector):
    return [times(c, item) for item in vector]


def square_min(a, b):
    return 0 if a <= 0 <= b else min(a * a, b * b)


def squared_bound(v, w):
    # Bound absolute cosine for the entire box, tolerating all dependencies.
    u = sum(square_min(*item) for item in v)
    z = sum(square_min(*item) for item in w)
    dot = sum(max(abs(a * b) for a in x for b in y) for x, y in zip(v, w))
    assert u > 0 and z > 0 and 25 * dot * dot < 16 * u * z
    return Q(dot * dot, u * z)


def direction():
    """All 768 exchanges over a common continuum of full scores."""
    scale, delta, window = 10**6, 12500, 100
    a = [delta * (i < K) + N - i + (i == 0) for i in range(N)]
    assert all(x > y > 0 for x, y in zip(a, a[1:]))
    assert sum(a) % 4 == 1  # Every centered 16-set has nonzero visible contrast.
    rows = []
    for i, h in enumerate(a):
        body = (-window - h, window - h)
        slack = scale**2 - delta**2 - h**2
        lo = slack - max(x**2 for x in body)
        hi = slack - square_min(*body)
        assert 0 < lo <= hi
        residual = times((-1)**i, (isqrt(lo), 1 + isqrt(hi)))
        tail = [residual, (0, 0)] if i < K else [(0, 0), residual]
        # Omit the identically zero readout coordinate.
        rows.append([(h, h), (delta, delta), body, *tail])
    selected = add(*rows[:K])
    centered = add(multiply(4, selected), multiply(-1, add(*rows)))
    raw = center = Q(0)
    pairs = 0
    for i, j in product(range(K), range(K, N)):
        edit = add(rows[j], multiply(-1, rows[i]))
        raw = max(raw, squared_bound(selected, add(selected, edit)))
        center = max(center, squared_bound(centered, add(centered, multiply(4, edit))))
        pairs += 1
    assert pairs == 768
    print(f"gradient box scale={scale} delta={delta} half-width={window} sum(a)={sum(a)}")
    print(f"  all {pairs} exchanges, absolute cosine upper bounds rounded up in millionths")
    for name, bound in (("centered", center), ("raw", raw)):
        upper = 1 + isqrt((bound.numerator * 10**12 - 1) // bound.denominator)
        assert bound <= Q(upper, 10**6)**2 < Q(16, 25)
        print(f"  {name}={upper}")


def undefined(k, n):
    """Paired unit vectors in units of 1/800. The fourth component is signed sqrt(rad)."""
    assert (k, n) in {(2, 2), (16, 48)}
    m = k + n
    rows = []
    for j in range(1, m // 2 + 1):
        t = j if 2 * j <= k else 400 + j
        rad = 61 * 100**2 - 2 * t**2
        assert rad > 0
        for sign in (1, -1):
            x, y, z = 100, 100 + sign * t, 100 - sign * t
            assert x**2 + y**2 + z**2 + rad == 800**2
            rows.append((x, y, z, sign, rad))
    assert len({abs(row[1]) for row in rows}) == m
    head = sorted(range(m), key=lambda i: abs(rows[i][1]))
    full = sorted(range(m), key=lambda i: (-rows[i][0], i))
    assert set(head[:k]) == set(full[:k]) == set(range(k))
    for a, b in zip(rows[::2], rows[1::2]):
        assert [x + y for x, y in zip(a[:3], b[:3])] == [200] * 3
        assert a[3] == -b[3] and a[4] == b[4]
    # Change one hidden sign. Neither score uses that coordinate. With
    # zero initial contrast, the new squared contrast has just one term.
    for i, (_, _, _, sign, rad) in enumerate(rows):
        coefficient = (m * (i < k) - k) * (-2 * sign)
        assert coefficient**2 * rad > 0
    print(f"undefined k={k} n={n} strict head, constant full, zero contrast,"
          f" {m} one-row flips to defined perfect panels")


def boundaries():
    # ID priority makes every sampled cross pair an inversion, even on ties.
    inside, outside = (2, 3), (0, 1)
    assert all((0, -j) > (0, -i) for i, j in product(inside, outside))
    # Without equal norms even strict full scores need not prevent zero contrast.
    rows = [(2, 2 + s * t) for t in (1, 8) for s in (1, -1)]
    assert [abs(y) for x, y in rows] == [3, 1, 10, 6]
    assert rows[0][1] + rows[1][1] == rows[2][1] + rows[3][1]
    # If each level is used once in a known 64-level alphabet, insider
    # probes reveal membership directly. Seven suffice for the recall test.
    assert Q(comb(11, 7), comb(16, 7)) == Q(3, 104) < ALPHA
    print("ID-tie reversal, unequal-norm strict zero contrast, known-alphabet checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tiny(2, 2)
    tiny(2, 3)
    prices(5)
    prices(1)
    direction()
    undefined(2, 2)
    undefined(16, 48)
    boundaries()
