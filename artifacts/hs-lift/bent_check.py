"""Exact finite examples for bent.md. No sampling or asymptotic conclusions.

Run python3 -B artifacts/hs-lift/bent_check.py. Peaks are raw integers.
The paired certificates cover all completions of the specified read words.
"""
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from math import prod
from operator import xor


def chi(x, y):
    return (-1)**(x & y).bit_count()


def walsh(values):
    a = list(values)
    h = 1
    while h < len(a):
        for start in range(0, len(a), 2*h):
            for i in range(start, start+h):
                x, y = a[i], a[i+h]
                a[i], a[i+h] = x+y, x-y
        h *= 2
    return a


def peak(values):
    return max(map(abs, walsh(values)))


def moments():
    # At n=16 the obstruction test f is self-dual, so use 4*f_hat = f.
    V = range(16)
    f = [chi(t >> 2, t & 3) for t in V]
    assert walsh(f) == [4*v for v in f]
    kernels = {tuple(sorted((0, a, b, a ^ b))) for a, b in combinations(V[1:], 2)}
    assert len(kernels) == 35
    for j in (2, 3, 4):
        # Each kernel is equally likely. A fibre is one coset. Averaging over
        # all primal t adds a common sign per fibre, immaterial after squaring.
        total = 0
        for H in kernels:
            for b in V:
                fibre = [b ^ h for h in H]
                if b != min(fibre):
                    continue
                for t in V:
                    z = [f[i]*chi(i, t) for i in fibre]
                    total += sum(prod(s) for s in combinations(z, j))**2
        direct = Fraction(4*total, len(kernels)*16)

        # Independently expand unordered tuples as in (3). Only ranks 1
        # and 2 fit in a kernel. Four points fit iff their XOR vanishes.
        groups = {}
        for A in combinations(V, j):
            groups.setdefault(reduce(xor, A), []).append((A, prod(f[i] for i in A)))
        ranks = [0, 0, 0]
        for group in groups.values():
            for (A, a), (B, b) in product(group, repeat=2):
                union = set(A+B)
                if len(union) < 4 or (len(union) == 4 and not reduce(xor, union)):
                    ranks[1 if len(union) == 2 else 2] += a*b
        assert direct == 4*Fraction(3, 15)*(ranks[1] + Fraction(2, 14)*ranks[2])
        if j == 2:
            assert ranks[2] < 0  # Taking absolute values loses cancellation.
        print("n=16 degree", j, "scaled rank sums", ranks[1:], "moment", direct/16**j)


def budget_squared(n, J):
    # Enclose 2n ln(4J) using ln 2 = 2 atanh(1/3) and a geometric tail.
    assert J > 0 and J & (J-1) == 0
    scale = 2*n*(J.bit_length()+1)
    lo = sum(Fraction(2, (2*i+1)*3**(2*i+1)) for i in range(8))
    return scale*lo, scale*(lo + Fraction(9, 4*3**17))


def mask(n, N, epsilon):
    # y is the low part. Dotting with x implicitly uses pi(y) = y mod M.
    return [chi(t//N, t % N)*epsilon(t % N) for t in range(n)]


def word(n, c):
    return [(-1)**(t*(t+c)).bit_count() for t in range(n)]


def shifts():
    n = 1024
    q = mask(n, 32, lambda y: -1 if y & 7 == 7 else 1)
    assert peak(q) == 32
    for h in range(n):
        assert sum(q[t]*q[t ^ h] for t in range(n)) == (0 if h else n)
    for c in (1, 6):
        # Supplied sign Hadamard W diag(w), tested on every translate of q.
        w = word(n, c)
        peaks = [peak(w[t]*q[t ^ h] for t in range(n)) for h in range(n)]
        assert max(peaks)**2 <= budget_squared(n, n*n)[0]
        lo, hi = budget_squared(n, n)
        if c == 1:
            assert peaks[0]**2 <= lo
        else:
            assert peaks[0]**2 > hi
        print("n=1024 c", c, "unshifted", peaks[0], "m=1 pass", peaks[0]**2 <= lo,
              "all shifts", max(peaks))


def pairs(n, N, epsilon, u, cube_lo, cube_hi):
    lo, hi = budget_squared(n, 2*n)
    assert cube_lo**3 <= n <= cube_hi**3
    assert (u+N+cube_hi)**2 <= lo and hi < (u+1+N+cube_lo)**2
    q = mask(n, N, epsilon)
    assert peak(q) == N
    r = n-u
    deleted = peak([0]*r + q[r:])
    assert deleted**3 <= n
    for c in (1, 6):
        w = word(n, c)
        single = peak(a*b for a, b in zip(q, w))
        assert single**2 <= budget_squared(n, n)[0]
        # Extend the read prefix by +1. Every unknown odd summand can
        # independently reinforce a row attaining the resolved peak.
        z = [a*b for a, b in zip(q, w[:r] + [1]*u)]
        even = peak(z)
        odd = u + peak([w[t]*z[t] for t in range(r)] + [0]*u)
        assert odd <= u + N + deleted and max(even, odd)**2 <= lo
        print(f"n={n}", "c", c, "single", single, "omitted", u, "deleted", deleted,
              "even", even, "worst odd", odd)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are checked.")
    moments()
    shifts()
    # Exponents y1*y4 + y2*y3 and y0*y1 + y2*y3 + y4*y5 + y6*y7.
    pairs(512, 32, lambda y: (-1)**((y & 18 == 18) + (y & 12 == 12)), 52, 8, 8)
    pairs(65536, 256, lambda y: chi(y & 0x55, y >> 1), 1017, 40, Fraction(81, 2))
