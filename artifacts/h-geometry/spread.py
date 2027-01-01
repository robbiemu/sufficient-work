"""Finite identities in spread.md and density.md. No large-p estimates."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, prod

from amplification import masks, multiply
from blocks import dot, walsh


def assignment(p, q, a):
    counts = [a % 2]
    while len(counts) < p:
        counts = [child for b in counts for child in (1, 1-b)]
    # Give one pair to each leaf first when possible.
    rest = a - sum(counts)
    for limit in (2, q):
        for i, b in enumerate(counts):
            extra = min(rest, limit, 2*((q-b)//2))
            counts[i] += extra
            rest -= extra
    assert sum(counts) == a and all(0 <= n <= q for n in counts)
    level = counts
    while len(level) > 1:
        pairs = list(zip(level[::2], level[1::2]))
        assert all(x % 2 or y % 2 for x, y in pairs)
        level = [x+y for x, y in pairs]
    return counts


def entropy(x):
    """Return 2**(n H(X)) for n equiprobable samples, exactly."""
    n = len(x)
    return Fraction(n**n, prod(c**c for c in Counter(x).values()))


def information(x, y):
    assert len(x) == len(y)
    return entropy(x)*entropy(y)/entropy(list(zip(x, y)))


def signed(x):
    return [s*v % 16 for v in x for s in (-1, 1)]


def check_merge(left, right, parent):
    pairs = [(s*x % 16, t*y % 16) for x, y in zip(left, right)
             for s, t in product((-1, 1), repeat=2)]
    a, b = zip(*pairs)
    z = [(x+y) % 16 for x, y in pairs]
    assert Counter(a) == Counter(signed(left)*2)
    assert Counter(b) == Counter(signed(right)*2)
    assert Counter(z) == Counter(signed(parent))
    # Equation (1), doubled and exponentiated on the same 4l samples.
    joint = information(a, b)
    gain = entropy(z)**2/(entropy(a)*entropy(b))
    assert gain*joint**2 == information(z, a)*information(z, b)
    raw = information([x % 16 for x in left], [y % 16 for y in right])
    assert joint <= raw**4
    return joint, gain


def tables():
    # Repeated residues still label distinct positions in the permutation.
    left = [sum(walsh(i, j) for j in (0, 1, 2)) for i in range(8)]
    right = [sum(walsh(i, j) for j in (0, 1, 2, 4)) for i in range(8)]
    counts = Counter(tuple(sorted(zip(left, image))) for image in permutations(right))
    margins = prod(factorial(n) for side in (left, right) for n in Counter(side).values())
    for pairs, frequency in counts.items():
        cells = prod(factorial(n) for n in Counter(pairs).values())
        assert frequency*cells == margins  # Both probabilities have denominator 8!.
        x, y = zip(*pairs)
        check_merge(x, y, [a+s*b for a, b in pairs for s in (-1, 1)])
    assert sum(counts.values()) == factorial(8)
    print(len(counts), "tables from", factorial(8), "matchings")


def tree(a):
    # Two levels of fixed matchings above four width-16 Walsh leaves.
    counts = assignment(4, 16, a)
    support = [j < count for count in counts for j in range(16)]
    levels = [[tuple(walsh(i, j) for j in range(16)) for i in range(16)]]
    matchings = []
    for width in (16, 32):
        child = levels[-1]
        perm = [(5*i+3) % width for i in range(width)]
        matchings.append(perm)
        levels.append([row + tuple(s*x for x in child[j])
                       for row, j in zip(child, perm) for s in (-1, 1)])
    assert all(dot(x, y) == 0 for x, y in combinations(levels[-1], 2))
    signings = masks(support)
    assert len(signings) == 2**a
    for x in signings:
        outputs = [multiply(levels[0], x[i:i+16]) for i in range(0, 64, 16)]
        for matrix, perm in zip(levels[1:], matchings):
            width = len(matrix)
            parents = [multiply(matrix, x[i:i+width]) for i in range(0, 64, width)]
            for left, right, parent in zip(outputs[::2], outputs[1::2], parents):
                assert all(v % 2 for v in left)
                check_merge(left, [right[j] for j in perm], parent)
            outputs = parents
    print("leaf counts", counts, len(signings), "signings")


def boundaries():
    # Independent uniforms on the subgroup 4Z/16 have zero information and gain.
    pairs = list(product(range(0, 16, 4), repeat=2))
    x, y = zip(*pairs)
    assert check_merge(x, y, [a+s*b for a, b in pairs for s in (-1, 1)]) == (1, 1)
    # At t=8, scale by 16 to retain the perturbation epsilon=1/16 exactly.
    sums = {(sum(v), sum(v[:4])) for v in product((-1, 1), repeat=8)}
    values = sorted(16*z+h for z, h in sums)
    assert len(sums) == 25 and len({z for z, h in sums}) == 9
    assert min(b-a for a, b in zip(values, values[1:])) == 2
    print("even subgroup gain 0 bits, perturbed values 25, flat values 9, gap 1/8")


if __name__ == "__main__":
    cases = 0
    for p in (2, 4, 8, 16):
        for a in range(p, p**3-p+1):
            assignment(p, p*p, a)
            cases += 1
    print(cases, "support counts")
    tables()
    tree(8)
    tree(9)
    boundaries()
