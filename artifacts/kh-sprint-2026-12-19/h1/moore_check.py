"""Finite exact checks for the parity tests and partial dual trim in moore.md."""

from functools import reduce
from itertools import permutations
from math import log, sqrt
from operator import xor


def mul(x, y, f):
    z, q = 0, 1 << (f.bit_length() - 1)
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        if x & q:
            x ^= f
        y >>= 1
    return z


def subspaces(k):
    spaces = {frozenset({0}): ()}
    for j in range(k):
        for U, b in list(spaces.items()):
            if len(b) == j:
                for x in range(1 << k):
                    if x not in U:
                        L = U.union(y ^ x for y in U)
                        spaces.setdefault(L, b + (x,))
    return spaces


def dot(x, y):
    return (x & y).bit_count() & 1


def check(k, f):
    G = range(1 << k)
    spaces = subspaces(k)
    orth = {U: frozenset(x for x in G if not any(dot(x, y) for y in b)) for U, b in spaces.items()}
    powers = [[x for x in G]]
    products = [[1 for _ in G]]
    for _ in range(k):
        products.append([mul(x, y, f) for x, y in zip(products[-1], powers[-1])])
        powers.append([mul(x, x, f) for x in powers[-1]])
    certificates = {}
    cosets = 0
    for J, base in spaces.items():
        j = len(base)
        determinant = 0
        for perm in permutations(base):
            term = 1
            for a, v in enumerate(perm):
                term = mul(term, powers[a][v], f)
            determinant ^= term
        assert determinant != 0
        certificates[J] = determinant
        for v in G:
            if v == min(v ^ w for w in J):
                assert reduce(xor, (products[j][v ^ w] for w in J)) == determinant
                cosets += 1
    supports = trims = 0
    for U, bu in spaces.items():
        V = orth[U]
        r = len(bu)
        for L, bl in spaces.items():
            J = L & V
            j = len(spaces[J])
            if J == {0}:
                # Here W=U and ker F=L. Its basis must give a surjection on W.
                values = {tuple(dot(y, x) for y in bl) for x in U}
                assert len(values) == len(L)
                lost = r - len(bl)
                assert lost == (k - len(bl)) - (k - r)
                assert sum(all(dot(y, x) == 0 for y in bl) for x in U) == 1 << lost
                trims += 1
            if len(bl) != r + j:
                continue
            assert orth[L] & U == {0}
            bit = certificates[J] & -certificates[J]
            support = {y for y in L if products[j][y] & bit}
            if j and 2 * len(support) > len(L):
                support = L - support
            assert len(support) <= len(L) // (2 if j else 1)
            counts = {}
            for y in support:
                tag = tuple(dot(y, x) for x in bu)
                counts[tag] = counts.get(tag, 0) + 1
            assert len(counts) == len(U)
            assert all(n % 2 == 1 for n in counts.values())
            supports += 1
    print(
        "K", k, "spaces", len(spaces), "cosets", cosets, "good_supports", supports, "trims", trims
    )


def boundary():
    # G has ten bits. U varies on low eight, L fixes bit 9 to zero,
    # and J has basis 256. Coordinate 8 of z gives one term per D.
    d, h, row = 1024, 256, 512
    Y = list(range(h, 2 * h))
    s = {y: (-1) ** dot(y & 85, y >> 1) for y in Y}
    baseline = max(abs(sum(s[y] * (-1) ** dot(x, y) for y in Y)) for x in range(d))
    bound = sqrt(2 * h * log(4 * d))
    terms = {y: s[y] * (-1) ** dot(row, y) for y in Y}
    assert sum(terms.values()) == baseline == 16
    for w in (64, 66):
        missed = set()
        for sigma in (1, -1):
            options = [y for y in Y if y != h and terms[y] == sigma]
            missed.update(options[: (w + sigma * baseline) // 2])
        assert len(missed) == w
        assert sum(terms[y] for y in Y if y not in missed) == 0
        peak = sum(1 if y in missed else terms[y] for y in Y)
        assert peak == w and (peak > bound) == (w == 66)
        print("target", row, "missed", w, "peak", peak, "threshold", round(bound, 4))


def slabs():
    # One transversal, all rows in R. The j slabs a=1,...,j are free.
    h, n, d = 256, 16, 1024
    threshold = sqrt(2 * h * log(4 * d))
    for j in (0, 3, 4):
        worst = 0
        for u, v in ((u, v) for u in range(n) for v in range(n)):
            retained = sum(
                (-1) ** (dot(a, b) ^ dot(a, u) ^ dot(b, v))
                for a in range(n)
                if not 1 <= a <= j
                for b in range(n)
            )
            assert retained == (0 if 1 <= v <= j else n * (-1) ** dot(u, v))
            worst = max(worst, abs(retained) + j * n)
        assert worst == (j + 1) * n
        assert (worst > threshold) == (j == 4)
        print("slab misses", j * n, "worst over group", worst)


if __name__ == "__main__":
    check(4, 0b10011)
    check(5, 0b100101)
    boundary()
    slabs()
