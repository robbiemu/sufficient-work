"""Exact small controls for actions.md. Run python3 -B artifacts/hs-cube/actions_check.py.

Dense tables stand in for products. This checks identities and decisions only.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, count, product
from math import isqrt, prod


def apply(M, x):
    return [sum(a * b for a, b in zip(row, x)) for row in M]


def response(A, j, i):
    return apply(zip(*A), [row[0] * row[j] * row[i] for row in A])


@lru_cache(None)
def primes(size):
    found = []
    for p in count(2):
        if all(p % q for q in found):
            found.append(p)
            if len(found) == size:
                return found


def predict(y, h, w=None):
    """Specialize (4) to zero or one learned row, with dyadic length."""
    n = len(y)
    bits = n.bit_length() - 1
    assert n == 1 << bits
    w = w or [0] * n
    bases = [i for i, v in enumerate(w) if v][:2*h+1]
    E = set()
    ratio = 0
    if len(bases) < 2*h+1:
        E.update(bases)  # Rank drops to zero.
    else:
        votes = Counter(Fraction(y[i], w[i]) for i in bases)
        value, hits = votes.most_common(1)[0]
        if hits > h:
            ratio = value
    guess = [y[i] if i in E else ratio * w[i] for i in range(n)]
    error = [a - b for a, b in zip(y, guess)]

    def buckets(p):
        sums = [sum(error[c::p]) for c in range(min(n, p))]
        return [(c, z) for c, z in enumerate(sums) if z]

    options = primes(1 + h*h*(bits+1))
    p, nonzero = max(((p, buckets(p)) for p in options), key=lambda t: len(t[1]))
    if len(nonzero) > h:
        return guess
    corrected = guess.copy()
    for c, z in nonzero:
        i = 0
        for bit in range(bits):
            total = sum(error[k] for k in range(c, n, p) if k & (1 << bit))
            if total not in (0, z):
                return guess
            if total == z:
                i += 1 << bit
        if i in E or i % p != c:
            return guess
        corrected[i] += z
    return corrected


def interpolation():
    w = [2, -4, 6, -2, 4, -6, 2, -4]
    # Corrupt up to two singleton bases. Opposite errors can cancel modulo two.
    for i, j in combinations(range(len(w)), 2):
        y = [3*v//2 + 5*(k == i) - 5*(k == j) for k, v in enumerate(w)]
        assert predict(y, 2, w) == y
    # Four nonzero columns fall short of five bases. Read all four into E.
    w = [1, 2, 3, 4, 0, 0, 0, 0]
    y = [4, 3, 2, 1, -3, 0, 3, 0]
    assert predict(y, 2) != y and predict(y, 2, w) == y
    print("rank-one recovery passed all 28 error pairs and a rank drop")


def walsh(x, y):
    return (-1)**((x & y).bit_count() % 2)


def denominator():
    # A strict majority can exclude the first basis, even on a sign Hadamard.
    S = {2, 4, 5, 8, 10, 14, 16, 17, 21, 22, 23, 24, 29, 30, 31}
    A = [[walsh(u,b)*walsh(a,v)*(-1 if a in S and b == 3 else 1)
          for b in range(4) for v in range(32)] for a in range(32) for u in range(4)]
    for p, row in enumerate(A):
        assert apply(A, row) == [128*(p == i) for i in range(128)]
    w, y = (response(A, 32, i) for i in (64, 89))
    assert predict(w, 2) != w
    bases = [abs(z) for z in w if z][:5]
    assert bases == [8, 24, 8, 24, 24]
    assert y[96:101] == [8, 8, -8, -8, -8]
    estimate = predict(y, 2, w)
    assert estimate[96] == Fraction(-8, 3)
    assert (bases[0]*estimate[96]).denominator == 3
    assert all((prod(bases)*z).denominator == 1 for z in estimate)
    print("order 128 first determinant fails, product clears all coefficients")


def packed():
    n = 8
    A = [[(-1)**((p in (0, 5)) + (i in (1, 6))) * walsh(p, i)
          for i in range(n)] for p in range(n)]
    panel = [1, 2, 4]
    labels = [[row[0]*row[j] for j in panel] for row in A]
    assert len(set(map(tuple, labels))) == n
    # Also start from the exact partition on the middle column.
    for exceptional in (False, True):
        steps = [k for k in range(3) if k != 1 or not exceptional]
        a = (2*n)**len(steps)
        R = n*(n*2*n)**len(steps)
        moduli = []
        for p in primes(n+1)[1:]:
            q = p
            while q <= 2*n*(1+R**2+a**2)**2:
                q *= p
            moduli.append(q)
        Q = prod(moduli)
        codes = [(Q//q) * pow(Q//q, -1, q) for q in moduli]
        groups = [range(n)] if not exceptional else [
            [p for p in range(n) if labels[p][1] == sign] for sign in (-1, 1)]
        X = [0]*n
        for group in groups:
            code = sum(codes[p] for p in group)
            g = apply(zip(*A), [row[0]*(p in group) for p, row in enumerate(A)])
            X = [x + code*v for x, v in zip(X, g)]
        for k in steps:
            M = [predict(response(A, panel[k], i), 1) for i in range(n)]
            sign = sum(codes[p]*labels[p][k] for p in range(n))
            X = [n*x + sign*y for x, y in zip(X, apply(M, X))]
        energy = sum(x*x for x in X) % Q
        defect = sum((x*x-a*a)**2 for x in X) % Q
        for row, q in zip(A, moduli):
            assert energy % q == n*a*a and defect % q == 0
            assert all((x - a*row[0]*v) % q == 0 for x, v in zip(X, row))
    print("signed Walsh order 8 passed both CRT panels")


def twist(width):
    assert width in (4, 16)

    def phase(a, b):
        f = (a & 3) == 3
        g = ((b & 3) == 3) ^ ((b >> 2) == 3)
        return -1 if f and g else 1

    fields = list(product(range(width), repeat=2))
    return [[walsh(u, b)*walsh(v, a)*phase(a, b) for b, v in fields]
            for a, u in fields]


def retry():
    A = twist(4)
    n = len(A)
    panel = [8, 12, 4]
    M = {j: [response(A, j, i) for i in range(n)] for j in panel}
    for rows in M.values():
        assert all(predict(y, 4) == y for y in rows)
    learned = {j: None for j in panel}
    witness = None
    # r = s = 1, b = 0. Check the all-positive cell before each trace.
    trials = [(2, 48, (12, 4)), (2, 64, None), (3, 32, (4, 8)), (3, 40, (4, 12))]
    for length, energy, expected in trials:
        active = panel[:length]
        guess = {j: [predict(y, 2, learned[j]) for y in M[j]] for j in active}
        x = [n] + [0]*(n-1)
        for j in active:
            x = [n*u + v for u, v in zip(x, apply(guess[j], x))]
        a = (2*n)**length
        assert sum(v*v for v in x) == a*a*energy
        cell = [int(all(row[j] == 1 for j in active)) for row in A]
        if energy == n*sum(cell):
            assert expected is None and x == [a*v for v in apply(zip(*A), cell)]
            continue
        x = [n] + [0]*(n-1)
        for j in active:
            y, z = apply(guess[j], x), apply(M[j], x)
            if y != z:
                i = next(i for i in range(n) if y[i] != z[i])
                assert (j, i) == expected
                # A unit product reads the row by symmetry.
                w = [row[i] for row in M[j]]
                assert w == M[j][i] and sum(bool(v) for v in w) == 4
                if learned[j] is None:
                    learned[j] = w
                else:
                    assert j == 4 and i == 12 and learned[j] == M[4][8]
                    witness = learned[j], w
                break
            x = [n*u + v for u, v in zip(x, y)]
        else:
            raise AssertionError("no incorrect row found")
    assert witness is not None
    u, w = witness
    assert all(a*b == 0 for a, b in zip(u, w))
    for deleted in combinations(range(n), 2):
        keep = [k for k in range(n) if k not in deleted]
        assert any(u[k]*w[l] != u[l]*w[k] for k, l in combinations(keep, 2))
    print("energies 48 64 32 40, exceptional j=4 rows 8 and 12 passed 120 deletions")


def asymmetric():
    A = twist(16)
    for table, size in ((A, 4), (list(zip(*A)), 16)):
        z = response(table, 16, 32)
        assert [abs(v) for v in z if v] == [256//isqrt(size)]*size
    print("order 256 column and row supports 4 and 16")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    interpolation()
    denominator()
    packed()
    retry()
    asymmetric()
