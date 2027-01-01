"""Exact examples from commute.md, thinning.md and trace.md.

Raw flat inputs. The d=8 thinning example tests the structure and responses
only. It lies outside the amplitude regime and uses exhaustive search.
"""
from fractions import Fraction
from itertools import combinations, product
from math import lcm

if not __debug__:
    raise RuntimeError("Run without optimization to enable the checks")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def walsh(n):
    return tuple(tuple((-1)**((i & j).bit_count()) for j in range(n)) for i in range(n))


def check_table(A):
    assert all(len(row) == len(A) and set(row) <= {-1, 1} for row in A)
    assert all(dot(x, y) == 0 for x, y in combinations(A, 2))


def components(F, family):
    """Column graph from overlaps with one fixed reference."""
    labels = list(range(len(F)))
    for A in family:
        for i, x in enumerate(zip(*F)):
            for j, y in enumerate(zip(*A)):
                if labels[i] != labels[j] and dot(x, y):
                    labels = [labels[i] if k == labels[j] else k for k in labels]
    return {tuple(i for i, k in enumerate(labels) if k == c) for c in labels}


I = range(8)
F = walsh(8)
blocks = ((0, 1), (2, 3), (4, 5), (6, 7))
bank = ((1, 1, 1, 1), (1, -1, 1, -1))


def copies(freqs):
    # U has the half-sum and half-difference of each indicated Walsh pair.
    # Each private inner is one of all eight signed order-two Hadamards.
    inners = [((a, b), (c, -a*b*c)) for a, b, c in product((1, -1), repeat=3)]
    choices, grams, factors = [], [], []
    for p, q in freqs:
        U = [((x+y)//2, (x-y)//2) for x, y in zip(F[p], F[q])]
        assert all(dot(u, u) == 1 for u in U)
        factors.append(U)
        G = tuple(tuple(2*dot(x, y) for y in U) for x in U)
        grams.append(G)
        options = [tuple(tuple(dot(u, v) for u in U) for v in zip(*H)) for H in inners]
        assert len(set(options)) == 8
        for pair in options:
            assert all(dot(x, y) == G[i][j] for i, x in enumerate(zip(*pair))
                       for j, y in enumerate(zip(*pair)))
        choices.append(options)
    columns = [v for U in factors for v in zip(*U)]
    assert all(dot(v, v) == 4 for v in columns)
    assert all(dot(v, w) == 0 for v, w in combinations(columns, 2))
    refinement = {tuple(abs(U[y][0]) for U in factors) for y in I}
    assert len(refinement) == (2 if freqs == blocks else 4)

    # Fix choices before any private replies. For thinning, equalize the
    # squared coefficients across rows, then minimize the bank peak.
    def variance(js):
        return max(sum(4*U[y][j]**2 for U, j in zip(factors, js)) for y in I)

    def predict(signs):
        return tuple(tuple(sum(2*c*s*U[y][j] for c, s, U, j in zip(cs, signs, factors, js))
                           for y in I) for cs in bank)

    if freqs == blocks:
        js, signs = (0,)*4, (1, 1, 1, -1)
    else:
        js = min(product(range(2), repeat=4), key=variance)
        assert variance(js) == 8
        signs = min(product((1, -1), repeat=4),
                    key=lambda s: max(abs(v) for row in predict(s) for v in row))
    rows = tuple(next(i for i in I if U[i][j]) for U, j in zip(factors, js))
    flips = [s*U[r][j] for s, U, r, j in zip(signs, factors, rows, js)]
    target = predict(signs)
    for cs, expected in zip(bank, target):
        assert all(sum(c*s*G[y][r] for c, s, G, r in zip(cs, flips, grams, rows)) == expected[y]
                   for y in I)
    assert all(max(map(abs, row)) == 4 for row in target)

    def tables():
        for pairs in product(*choices):
            A = tuple(zip(*(col for pair in pairs for col in pair)))
            check_table(A)
            mask = [flips[j//2]*A[rows[j//2]][j] for j in I]
            for cs, expected in zip(bank, target):
                signed = [cs[j//2]*mask[j] for j in I]
                assert tuple(dot(x, signed) for x in A) == expected
            yield A

    reference = tuple(tuple(x[j] for pair in freqs for j in pair) for x in F)
    assert components(reference, tables()) == set(blocks)
    print(f"Pairs {freqs}: 4096 tables, rows {rows}, signs {signs}, both raw peaks 4")


def permutations():
    def swap(i):
        return tuple(x[:i] + (x[i+1], x[i]) + x[i+2:] for x in F)

    assert components(F, [swap(i) for i in range(7)]) == {tuple(I)}
    # Keeping only the first member per pair fails invariance under a swap.
    def entry(A):
        return dot(A[0][::2], A[1][::2])
    assert (entry(F), entry(swap(0))) == (4, 2)
    assert all(max(abs(dot(x, y)) for y in F) == 8 for x in F)
    print("Adjacent exchanges connect all columns, restricted Gram entry 4 -> 2")


def rectangles(n):
    # First n rectangles in (b, y) order. Each switch changes just its own sites.
    family = []
    for bits in product((1, -1), repeat=n):
        bits += (1,)*(8-n)
        family.append(tuple(tuple(F[i][j]*bits[4*(j//4)+i%4] for j in I) for i in I))
        check_table(family[-1])
    assert len({tuple(A[k%4][k//4*4] for k in range(n)) for A in family}) == 2**n
    return family


def difference(A, B):
    return [[x-y for x, y in zip(a, b)] for a, b in zip(A, B)]


def norm2(X):
    return sum(dot(row, row) for row in X)


def project(X, lists):
    """Eight times the row projection onto the indicated Walsh spans."""
    out = []
    for row, indices in zip(X, lists):
        coeffs = [dot(F[k], row) for k in indices]
        out.append([sum(c*F[k][j] for k, c in zip(indices, coeffs)) for j in I])
    return out


def overlap(n, cols, rows):
    def P(X):
        return list(zip(*project(zip(*X), cols)))

    def R(X):
        return project(X, rows)

    E = Fraction(sum(map(len, cols))*sum(map(len, rows)), 8**2)
    # Cross-check the leverage formula on the 64 coordinate matrices.
    assert sum(norm2(R(P([[int(i == y and j == x) for j in I] for i in I])))
               for y in I for x in I) == E*8**4
    family = rectangles(n)
    if n == 8:
        assert components(F, family) == {tuple(range(4)), tuple(range(4, 8))}
        assert components(F, (tuple(zip(*A)) for A in family)) == {(y, 4+y) for y in range(4)}
        for A in family:
            X = difference(A, F)
            assert norm2(P(X)) == norm2(R(X)) == norm2(X)*8**2
        assert E == 8
        print("Eight switches: 256 tables, exact inclusion, E = 8, eight pivots")
    else:
        total, composed = [], []
        for A, B in combinations(family, 2):
            X = difference(A, B)
            Y = P(X)
            total.append(Fraction(norm2(Y)+norm2(R(X)), norm2(X)*8**2))
            composed.append(Fraction(norm2(R(Y)), norm2(X)*8**4))
        assert (len(total), min(total), min(composed), E) == (
            120, Fraction(3, 2), Fraction(27, 64), Fraction(45, 16))
        print(f"Four pivots: 120 pairs, min sum {min(total)}, min RP squared {min(composed)}, E = {E}")


def boundaries():
    # Two disjoint coordinate projections with exactly half the energy apiece.
    X = difference(F, [(-x, -y, *tail) for x, y, *tail in F])
    assert all(2*sum(row[k]**2 for row in X) == norm2(X) for k in (0, 1))
    # Order four. Fix the first row sign to remove global duplication.
    signs = list(product((1, -1), repeat=4))
    tables = [tuple(a*b*z for a, row in zip(r, walsh(4)) for b, z in zip(c, row))
              for r in signs if r[0] == 1 for c in signs]
    assert len({A[:4]+A[4::4] for A in tables}) == 128
    # Sum the normalized outer products with a common denominator.
    scale = lcm(*range(1, 17))
    moment = [[0]*16 for _ in range(16)]
    for A, B in combinations(tables, 2):
        diff = [(i, x) for i, (x, y) in enumerate(zip(A, B)) if x != y]
        for i, x in diff:
            for j, y in diff:
                moment[i][j] += x*y*(scale//len(diff))
    assert all(v == (i == j)*scale*8128//16 for i, row in enumerate(moment)
               for j, v in enumerate(row))
    print("Disjoint halves, E = 0. Order-four signings: 8128 pairs, mean moment I/16")


if __name__ == "__main__":
    copies(blocks)
    copies(((0, 1), (2, 3), (4, 6), (5, 7)))
    permutations()
    col_lists = [range(4)]*4 + [range(4, 8)]*4
    row_lists = [(y, 4+y) for y in range(4)]*2
    overlap(8, col_lists, row_lists)
    overlap(4, [range(1, 4)] + [range(4)]*3 + [()]*4, [(4+y,) for y in range(4)] + row_lists[4:])
    boundaries()
