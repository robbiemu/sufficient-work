"""Finite rank.md regression with ideal linear tests, v=1 and u=w=1/8.

Use Python 3.10+. Replace seven whole rows per word after choosing the
conjunctions. This does not check the compiler or asymptotic estimates.
"""
from fractions import Fraction
from itertools import combinations, product
from random import Random

from selection_check import D, perm, phase


# Unsigned Walsh and GF(4)-sheared templates, indexed consecutively.
ROWS = [[1 - 2*phase(i, j) for j in columns]
        for columns in (D, list(map(perm, D))) for i in D]
I = [i for i in D if i % 4]
Q = 2**18  # q = 1/Q


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def flags(vector):
    # Positive rescalings cancel in |<row, vector>| / (64 ||vector||).
    # Track both forced and possible clear flags for tau = 2^-25.
    limit = 64**2 * dot(vector, vector)
    for row in ROWS:
        square = (2**25 * dot(row, vector))**2
        yield square < limit, square <= 4*limit


def replay():
    rng = Random(1337)
    pairs = list(combinations(I, 2)) + list(product(I, range(64, 128)))
    counts = [len(pairs)]
    carrier = list(flags([1]*64))
    tests = {i: [carrier] for i in I}
    for _ in range(4):
        s, t = ([2*rng.getrandbits(1)-1 for _ in D] for _ in range(2))
        # Omit the common factor 1/8 in both projections.
        x = [dot(r, s) for r in ROWS]
        y = [dot(r, t) for r in ROWS]
        pairs = [(i, j) for i, j in pairs if x[i]*y[j] == x[j]*y[i]]
        counts.append(len(pairs))
        for i in I:
            a, b, p, r = x[i], y[i], s, t
            if abs(a) > abs(b):
                a, b, p, r = b, a, t, s
            k = round(Fraction(-Q*a, b)) if b else 0
            assert abs(k) <= Q
            # Scale E + (p + (k/Q) r)/(64 sqrt(d)) by 64 Q sqrt(d).
            tests[i].append(list(flags([64*Q + Q*u + k*v for u, v in zip(p, r)])))
    assert counts == [4200, 337, 35, 3, 0]
    print("Pairs with every determinant zero", counts)

    features = []
    for j in range(len(ROWS)):
        row = []
        for i in I:
            forced, possible = zip(*(test[j] for test in tests[i]))
            assert all(forced) == all(possible) == (i == j)
            row.append(int(all(forced)))
        features.append(row)
    print("Selected A rows form the identity, other A and all B rows vanish")

    for i in I[:7]:
        features[i] = [0]*len(I)
    for j in range(64, 71):
        features[j] = [1]*len(I)
    # Check the full Gram matrices, including the 16 unselected A rows.
    a = list(zip(*features[:64]))
    b = list(zip(*features[64:]))
    for i, j in product(range(len(I)), repeat=2):
        assert dot(a[i], a[j]) == int(i == j and i >= 7)
        assert dot(b[i], b[j]) == 7
    print("Gram ranks after seven row replacements per word", len(I)-7, 1)


if __name__ == "__main__":
    replay()
