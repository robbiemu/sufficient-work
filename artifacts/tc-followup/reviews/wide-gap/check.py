"""Independent exact checks for the score family and the finite decision game."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


def masks():
    # Scale the affine functions by 32 and sum the tail recurrence in closed form.
    lines = [(0, 0)]
    for j in range(1, 16):
        lines.extend([(-64 * (2*j-1), 64), (64*j, -32)])
    lines.extend([(-32*(31+s) - s*(s+1)//2, 32+s) for s in range(32)])
    lines.append((-32768, 0))
    scale = 32 * 4096
    assert len(lines) == 64
    assert max(2*a*a + (a+260*b)**2 for a, b in lines) < scale**2
    assert max(2*(260*b)**2 for a, b in lines) < scale**2
    crossings = {F(c-a, b-d) for (a, b), (c, d) in combinations(lines, 2) if b != d}
    cuts = sorted({F(0), F(65), F(260)} | {t for t in crossings if 0 < t < 260})
    samples = cuts + [(a+b)/2 for a, b in zip(cuts, cuts[1:])]
    attainable, strict = set(), set()
    for t in samples:
        y = [a*t.denominator + b*t.numerator for a, b in lines]
        cut = sorted(y)[-16]
        above = {i for i, v in enumerate(y) if v > cut}
        tied = {i for i, v in enumerate(y) if v == cut}
        options = {frozenset(above.union(ids)) for ids in combinations(tied, 16-len(above))}
        attainable.update(options)
        if len(options) == 1 and 0 < t < 65:
            strict.update(options)
    assert attainable == strict and len(strict) == 63
    first = []
    for twice_t in (1, 3):
        y = [2*a + b*twice_t for a, b in lines]
        assert sorted(y)[-16] > sorted(y)[-17]
        first.append(set(sorted(range(64), key=y.__getitem__)[-16:]))
    assert first[0]-first[1] == {0} and first[1]-first[0] == {1}
    print("Masks including every cutoff tie", len(strict), "one exchange at 1/2 and 3/2")
    return sorted(strict, key=sorted)


def solve(sets):
    # Solve the system with a zero-sum constraint and uncentered indicator rows.
    mat = [[F(i in s) for i in range(64)] + [F(j == k) for k in range(63)]
           for j, s in enumerate(sets + [set(range(64))])]
    for i in range(64):
        p = next(j for j in range(i, 64) if mat[j][i])
        mat[i], mat[p] = mat[p], mat[i]
        mat[i] = [x/mat[i][i] for x in mat[i]]
        for j, row in enumerate(mat):
            if i != j and row[i]:
                mat[j] = [x-row[i]*y for x, y in zip(row, mat[i])]
    norm = max(sum(map(abs, row[64:])) for row in mat)
    assert norm == F(1923, 16)
    print("Maximum absolute row sum", norm)
    return norm


def separation(norm):
    # Evaluate coefficient bounds for R**2 D, R**2 E, and transverse length / B.
    b, k, eps = (F(1, 2**j) for j in (42, 54, 80))
    m = k/8
    assert norm < 121
    d = 2*eps**2 + (121*b)**2 + (4*k)**2
    e = 24*(2*eps + d)
    q = F(47, 2000)
    assert d < 1 and e/m < F(1, 375) < q and (96*k + e)/b < q
    assert m*m + e*e < k*k
    low, high = m/k + q, (1-q*q)/(1+q*q)
    assert low < F(15, 100) < F(998, 1000) < high
    print("Failing cosine below", low, "passing cosine above", high)
    assert 2*F(1, 20)**2 < F(708, 10000)**2
    assert F(1, 20)/(1-F(22, 7*258)**2/2) < F(50004, 10**6)
    print("Ceilings confirmed at L = 1 and 128")


def game():
    # L=2 gives prefix masses [1, sqrt(3), 2, sqrt(3), 1].
    # Coefficients in Z[sqrt(3)] for 2Z times (cos(theta) G - B).
    cells = defaultdict(lambda: [0, 0])
    radii = (2, 2, 2, 7)
    h = sum(radii)
    for prefix in product(range(-2, 3), repeat=3):
        for s in (-1, 0, 1):
            z = prefix + (s-sum(prefix),)
            assert all(abs(v) <= r for v, r in zip(z, radii))
            expectation = F(0)
            for (x, r), (y, t) in product(zip(z, radii), repeat=2):
                probability = F(h*h, 4*(h*h-1))*(1-F(x*y, r*t))
                assert 0 <= probability <= 1
                expectation += F(r*t, h*h)*probability
            assert expectation == F(h*h-s*s, 4*(h*h-1))
            power = sum(abs(x) == 1 for x in prefix) + (s == 0)
            coef = (-1 if s else 1)*2**prefix.count(0)*3**(power//2)
            for count in range(5):
                for ids in combinations(range(4), count):
                    cells[ids, tuple(z[i] for i in ids)][power % 2] += coef

    def positive(a, b):
        if b < 0:
            return a > 0 and a*a > 3*b*b
        return a > 0 or (a <= 0 and 3*b*b > a*a)

    for count in range(5):
        values = [v for (ids, _), v in cells.items() if len(ids) == count]
        gains = sum(positive(*v) for v in values)
        assert gains == (125 if count == 4 else 0)
        print("Rows", count, "observations", len(values), "positive excess", gains)
    assert cells[(1, 2, 3), (0, 0, -2)] == [0, 0]

    # Requiring distinct IDs breaks the proposed rule on a single nonzero entry.
    z = (0,)*63 + (1,)
    assert all(x*y == 0 for x, y in combinations(z, 2))
    risk = F(1, 20)/(1-F(1, 127**2))
    assert risk > F(1, 20)
    print("Forced distinct draws on the L = 1 bad example give risk", risk)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    separation(solve(masks()))
    game()
