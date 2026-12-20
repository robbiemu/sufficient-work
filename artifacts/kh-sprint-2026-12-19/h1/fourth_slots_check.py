"""Exact check of six-slot pair/triple/quartet laws at Walsh order 256."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod


d = 256
labels = range(6)
cells = [(0, 1), (0, 2), (0, 3), (1, 0), (1, 2), (1, 3)]


def walsh(i, j):
    return (-1) ** (bin(i & j).count("1") % 2)


def s(j):
    return walsh(j >> 4, j & 15)


def score_and_bounds():
    peak = max(abs(sum(walsh(i, j) * s(j) for j in range(d))) for i in range(d))
    score = 1 + F(d - 1, 4)
    # 1/2 < log(2) < 3/4 by integration and the trapezoid bound.
    assert peak == 16
    assert peak**2 < 10 * d < 15 * d < score**2
    print("true peak", peak, "first-moment score", score)
    # Bound every distinct centered moment by the number of non-anchor cells.
    mu = F(1, 4 * (d - 1))
    bound = {0: F(0)}
    for b in range(1, 5):
        z = F(b, d - b)
        if b >= 3:
            z = max(z, F(1, d - 3) + F(1, d - 1))
        bound[b] = z * (1 + mu) ** b + mu**b
    # One non-anchor alone in a pair has an anchor present, so the
    # empty subset of retained non-anchors contributes zero there.
    worst = {}
    for r in [2, 3, 4]:
        cost = F(3 * comb(6, r), 6 // r)
        worst[r] = 0
        for b in range(r + 1):
            # If no non-anchor remains, the centered anchor product vanishes.
            m = bound[b]
            if 0 < b < r:
                m -= mu**b
            if r == 4:
                m += 15 * bound[2] ** 2
            price = cost * m * (F(4, 3) ** (r - b)) / (1 - mu) ** b
            worst[r] = max(worst[r], price)
        assert worst[r] < 1
    print(
        "density perturbation bounds below",
        [F(int(100 * v) + 1, 100) for v in worst.values()],
    )


def raw(t):
    # Row 1 after random Walsh row/column permutations is a uniform
    # balanced sign row, independent of the random column multipliers.
    xi, y = Counter(), Counter()
    value = F(1)
    for label in t:
        i, j = cells[label]
        value *= walsh(i, i)
        xi.update((i, j))
        if i == 1:
            y.update((i, j))
    for j, n in xi.items():
        if j and n % 2:
            value *= F(s(j), 4)
    odd = sum(n % 2 for n in y.values())
    assert not odd % 2
    return value * F((-1) ** (odd // 2) * comb(d // 2, odd // 2), comb(d, odd))


def subsets(t):
    for n in range(len(t) + 1):
        yield from combinations(t, n)


def main():
    score_and_bounds()
    means = [raw([i]) for i in labels]
    mom = {
        t: sum(raw(u) * prod(-means[i] for i in t if i not in u) for u in subsets(t))
        for t in subsets(labels)
    }
    groups = {}
    coeff = {}
    for r in [2, 3, 4]:
        # All six-slot allocations, merged when the groups coincide.
        groups[r] = Counter(
            tuple(sorted(tuple(sorted(p[j : j + r])) for j in range(0, 7 - r, r)))
            for p in permutations(labels)
        )
        assert sum(groups[r].values()) == 720
        for t in combinations(labels, r):
            a = mom[t]
            if r == 4:
                i, j, k, last = t
                a -= 5 * (
                    mom[i, j] * mom[k, last]
                    + mom[i, k] * mom[j, last]
                    + mom[i, last] * mom[j, k]
                )
            coeff[t] = a * F(3 * comb(6, r), 6 // r)
        assert any(coeff[t] for t in combinations(labels, r))
    assert any(coeff[t] != 45 * mom[t] for t in combinations(labels, 4))

    def law(S):
        probs = {}
        for v in product([-1, 1], repeat=len(S)):
            x = dict(zip(S, v))
            psi = {i: (x[i] - means[i]) / (1 - means[i] ** 2) for i in S}
            factors = {
                t: 1 + c * prod(psi[i] for i in t)
                for t, c in coeff.items()
                if all(i in x for i in t)
            }
            assert min(factors.values()) > 0
            total = sum(
                count * prod(factors.get(t, 1) for t in u)
                for perm in groups.values()
                for u, count in perm.items()
            )
            probs[v] = F(total, 2160) * prod((1 + means[i] * x[i]) / 2 for i in S)
        assert min(probs.values()) > 0 and sum(probs.values()) == 1
        return probs

    joint = law(labels)
    for omit in labels:
        sub = law([i for i in labels if i != omit])
        for x, p in sub.items():
            assert p == sum(joint[x[:omit] + (bit,) + x[omit:]] for bit in [-1, 1])
    n = differences = 0
    for t in subsets(labels):
        z = sum(p * prod(x[i] - means[i] for i in t) for x, p in joint.items())
        if len(t) <= 4:
            assert z == mom[t]
            n += 1
        else:
            differences += z != mom[t]
    assert differences
    print(
        "placements per branch",
        720,
        "marginal events",
        192,
        "moments through four",
        n,
        "changed higher moments",
        differences,
    )


if __name__ == "__main__":
    main()
