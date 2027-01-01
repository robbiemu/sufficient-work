"""Exact checks of the finite marker example. Run python3 -B artifacts/hs-safe/markers.py."""

from fractions import Fraction
from itertools import product
from math import sumprod


def walsh(i, j):
    return (-1)**((i & j).bit_count())


def words(n):
    return product((-1, 1), repeat=n)


def apply(matrix, vector):
    return tuple(sumprod(row, vector) for row in matrix)


def check_hadamard(matrix):
    for i, row in enumerate(matrix):
        assert set(row) <= {-1, 1}
        assert apply(matrix, row) == tuple(len(matrix)*(i == j) for j in range(len(matrix)))


H = ((1, 1), (1, -1))
rows = list(product((-1, 1), (-1, 1), (-1, 1), (-1, 1), range(2)))
cols = list(product(range(2), repeat=5))
D = len(rows)
P = D**2
N = (4*P, 2*P)


def source(a, c, i, j, p):
    if p == 0:
        if a == c == 0:
            return (-1)**j
        if (a, c, i) == (0, 1, 0):
            return 4
        if (a, c, j) == (1, 0, 0):
            return N[i]
    return 0


def example_table(first, second, switch):
    def cell(epsilon, omega, sigma, tau, y, a, c, i, j, p):
        table = H
        if a == c == 0:
            change = switch and ((i, j) == (0, 0) or (i, j) == (1, int(switch < 0)))
            table = second if change else first
        return epsilon**a * omega**c * sigma**i * tau**j * table[y][p]

    matrix = tuple(tuple(cell(*row, *col) for col in cols) for row in rows)
    check_hadamard(matrix)
    return matrix


def penalty(a, period=P):
    # Negative logarithm of k(a/period) for positive phase distance.
    return Fraction(period**4, (a*(period-a))**2)


def markers():
    x = tuple(source(*col) for col in cols)
    norm2 = sumprod(x, x)
    assert sum(map(abs, x))**2 < 2*norm2
    support = [j for j, value in enumerate(x) if value]
    markers = [support.index(cols.index((1, 0, i, 0, 0))) for i in range(2)]
    assert len(support) == 8
    tables = [A for A in product(list(words(2)), repeat=2) if sumprod(*A) == 0]
    examples = trials = 0
    for first, second in product(tables, repeat=2):
        if apply(first, (1, 0)) == apply(second, (1, 0)):
            continue
        examples += 1
        for switch in (0, 1, -1):
            matrix = example_table(first, second, switch)
            distances = [min(v % P, -v % P) for v in apply(matrix, x)]
            top = max(distances)
            assert top == (12 if switch else 8)
            indices = [i for i, v in enumerate(distances) if v == top]
            if switch:
                assert all(rows[i][2:4] == (switch, 1) for i in indices)
            for a in set(distances) - {0, top}:
                assert penalty(a) - penalty(top) >= 16
            restricted = [tuple(row[j]*x[j] for j in support) for row in matrix]
            # Each positive weight below the maximum is < 2^-16 of it.
            for z in words(len(support)):
                sign = z[markers[0]] * z[markers[1]]
                Y = apply(restricted, z)
                for i in indices:
                    other = i ^ (D//2)
                    assert distances[other] == top
                    if sign == switch:
                        assert Y[i]**2 + Y[other]**2 >= 2*sum(N)**2
                main = rest = 0
                for a, value in zip(distances, Y, strict=True):
                    excess = 2*value**2 - 3*norm2  # Slack 1/2.
                    if a == top:
                        main += excess
                    elif a:
                        rest += abs(excess)
                assert abs(main)*2**16 > rest
                assert (main > 0) == (sign == switch)
                trials += 1
    print("Ordered pairs with different products", examples, "diagonal and switch trials", trials)


def packets():
    W = 4
    blocks = [tuple(tuple(v*(-1)**((w >> i) & 1) for i, v in enumerate(row))
                    for row in H) for w in range(W)]
    matrix = tuple(tuple(blocks[w][y][j]*walsh(w, v) for j in range(2) for v in range(W))
                   for w in range(W) for y in range(2))
    check_hadamard(matrix)
    for f in product((-1, 0, 1), repeat=2):
        x = tuple(a*(v == 0) for a in f for v in range(W))
        assert apply(matrix, x) == tuple(a for block in blocks for a in apply(block, f))
    print("Packet products", 9*W)


def four_columns():
    # Small example at order 32 with slack 1/2. Scale all weights by
    # 10000 / k((quarter+tail)/period), using exp(-v)>=1-v for v>=0.
    n, period, tail = 8, 2**18, 5
    quarter, marker = period//4, 64*period
    x = (marker, marker, period//8, period//8)
    norm2 = sumprod(x, x) + tail
    ref = penalty(quarter+tail, period)
    assert penalty(quarter-tail, period) - ref <= Fraction(1, 100)
    assert penalty(tail, period) - ref >= 16
    # Equation (A), using an upper bound for the norm of the four entries.
    assert 2*(3*marker//2+quarter+tail)**2 * 10001 <= 3*norm2*9900
    # Forcing agreement of at least seven of eight groups violates (1).
    assert 2*7*9900*(2*marker-quarter-tail)**2 > 3*norm2*8*10001
    cases = 0
    for g in words(n):
        matrix = [tuple(walsh(a, i)*(gy if i == 3 else 1) for i in range(4))
                  for gy in g for a in range(4)]
        upper = [10000 if r[2] == r[3] else 1 for r in matrix]
        assert sum(upper) == 2*n*10001
        assert all(r[0]*r[1]*r[2]*r[3] == g[i//4] for i, r in enumerate(matrix))
        sums = [0]*len(matrix)
        for j, value in enumerate(x):
            col = [r[j]*value for r in matrix]
            sign = -1 if sum(w*s*c for w, s, c in zip(upper, sums, col, strict=True)) > 0 else 1
            sums = [s+sign*c for s, c in zip(sums, col, strict=True)]
        # This upper bound permits arbitrary tail contributions of magnitude <= 5.
        energy = sum(w*(abs(s)+tail)**2 for w, s in zip(upper, sums, strict=True))
        assert 2*energy <= 3*norm2*2*n*9900
        cases += 1
    print("Four-column certificates", cases)


if __name__ == "__main__":
    assert __debug__
    markers()
    packets()
    four_columns()
