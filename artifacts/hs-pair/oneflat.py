"""Finite checks only. Run python3 -B artifacts/hs-pair/oneflat.py."""

from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, gcd


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def frames(rows, k):
    """All unordered sets of k mutually orthogonal nonzero candidate rows."""
    if k == 0:
        yield ()
        return
    for i, u in enumerate(rows):
        remaining = [v for v in rows[i+1:] if dot(u, v) == 0]
        for tail in frames(remaining, k-1):
            yield (u,) + tail


def rank(rows):
    """Exact integer elimination, dividing stored pivots by their content."""
    pivots = {}
    for v in rows:
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                d = gcd(*v)
                pivots[j] = tuple(x//d for x in v)
                break
            u = pivots[j]
            v = tuple(u[j]*a-v[j]*b for a, b in zip(v, u))
    return len(pivots)


def rigidity():
    # Enumerate all order-four sign Hadamards. Dephasing gives Walsh rows.
    signs = list(product((-1, 1), repeat=4))
    orbit = [F for rows in frames(signs, 4) for F in permutations(rows)]
    W = {(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)}
    assert len(orbit) == 768
    for F in orbit:
        assert {tuple(a*b*x[0]*F[0][0] for a, b in zip(x, F[0])) for x in F} == W

    # Index the coefficient of F[r,c] in T(F)[j] by (j,r,c).
    I = range(4)
    indices = list(product(I, repeat=3))
    common = [tuple(int(r == i and j == c) for j, r, c in indices) for i in I]
    # Besides F^T w, row zero permits arbitrary diagonal and skew terms.
    extra = [tuple(int(t == (i, 0, i)) for t in indices) for i in range(1, 4)]
    extra += [tuple((t == (i, 0, j)) - (t == (j, 0, i)) for t in indices)
              for i, j in combinations(I, 2)]
    equations = []
    for p in (0, 1):
        # The quadratic part is even under F -> -F, so affine means constant.
        values = [tuple(F[p][j]*F[r][c] for j, r, c in indices) for F in orbit]
        equations.extend(tuple(a-b for a, b in zip(v, values[0])) for v in values)
        basis = common + extra if p == 0 else common
        assert all(dot(e, v) == 0 for e in equations for v in basis)
        r = rank(equations)
        assert rank(basis) == len(basis) == 64-r
        print("tables", len(orbit), "outputs", p+1, "rank", r, "nullity", 64-r)

    # Independent column flips in a transversal b + F^T w force
    # (F^T w)[0] (F^T w)[1] = 0 for a prescribed pair. Test 2(F^T X F)[0,1]
    # for symmetric X, packing each off-diagonal as 2Xij. The common kernel
    # is scalar I, ruling out nonzero ww^T.
    pairs = list(combinations_with_replacement(I, 2))
    identity = tuple(int(i == j) for i, j in pairs)
    tests = [tuple(F[i][0]*F[j][1]+F[j][0]*F[i][1] for i, j in pairs)
             for F in orbit]
    assert rank(tests) == 9 and all(dot(t, identity) == 0 for t in tests)
    print("symmetric pair tests, rank 9 of 10")

    # Walsh pairs vary the support. Two inputs with D = diag(-1,-1,1,1)
    # instead isolate a fixed support by taking the half-difference.
    words = {((a+b)//2, (a-b)//2, (c+d)//2, (c-d)//2) for a, b, c, d in signs}
    unit = [(a, b) for a, b in product((-1, 0, 1), repeat=2) if abs(a)+abs(b) == 1]
    assert words == {x+y for x in unit for y in unit}
    for s in signs:
        Ds = (-s[0], -s[1], s[2], s[3])
        for row in W:
            assert dot(row, s)-dot(row, Ds) == 2*dot(row, s[:2] + (0, 0))


def classify(N, expected):
    signs = list(product((-1, 1), repeat=N))
    # Flipping one sign makes 2R integral with entries in [-2,2].
    # The Gram constraint for n=4 gives squared row norm h for 2R.
    for h in (1, 2, 3):
        rows = [v for v in product(range(-2, 3), repeat=N) if dot(v, v) == h
                and all(dot(v, s) in (-2, 0, 2) for s in signs)]
        gram = valid = 0
        for A in frames(rows, 4):
            gram += factorial(4)  # signs already included, restore row labels
            if any(sum(dot(v, s) != 0 for v in A) != h for s in signs):
                continue
            valid += factorial(4)
            # Orthogonal sign rows on each shared pair give Walsh_2.
            supports = [frozenset(i for i, x in enumerate(v) if x) for v in A]
            assert h == 2 and len(set().union(*supports)) == 4
            assert all(len(S) == supports.count(S) == 2 for S in supports)
        if h != 2:
            assert not rows
        else:
            assert (len(rows), gram, valid) == expected
            print("N", N, "h", h, "signed rows", len(rows), "Gram", gram, "fixed weight", valid)


def matchings(X):
    if not X:
        yield ()
        return
    for i in range(1, len(X)):
        for tail in matchings(X[1:i]+X[i+1:]):
            yield ((X[0], X[i]),) + tail


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rigidity()
    classify(4, (24, 1152, 1152))
    classify(6, (60, 86400, 17280))
    for n in (4, 8, 10):
        pairs = list(matchings(tuple(range(n))))
        hits = sum(all(i < n//2 <= j for i, j in P) for P in pairs)
        assert hits == factorial(n//2) and hits*comb(n, n//2) == len(pairs)*2**(n//2)
        print("n", n, "transversal matchings", hits, "of", len(pairs))
