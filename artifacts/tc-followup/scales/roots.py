"""Isolate simple positive roots of low-degree polynomials on a compact chart.

A vector c represents sum c[j]*x**j*(1-x)**(n-j) for j=0..n. The
coefficient variations bound interior roots with a parity guarantee by
Descartes applied to x/(1-x). Any unhandled degeneracy fails closed.
"""
from math import factorial, gcd, isqrt

BITS = 72
GRID = 1 << BITS


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def difference(a, b, u=1, v=1):
    return [u*x-v*y for x, y in zip(a, b, strict=True)]


def value(c, a, scale=GRID):
    # Homogeneous exact value at x=a/scale times scale**degree.
    b = scale-a
    r = c[-1]
    p = b
    for v in reversed(c[:-1]):
        r = r*a+v*p
        p *= b
    return r


def split(b):
    # de Casteljau at 1/2 in Bernstein coordinates, common power of 2 removed.
    n = len(b)-1
    left, right = [], []
    for j in range(n, -1, -1):
        left.append(b[0] << j)
        right.append(b[-1] << j)
        b = [u+v for u, v in zip(b, b[1:])]
    return left, right[::-1]


def roots(c):
    # Return a sorted list of a with exactly one simple root inside
    # (a/GRID,(a+1)/GRID), covering all zeros in [0,1].
    assert c[0] and c[-1]
    if min(c) >= 0 or max(c) <= 0:
        return []
    n = len(c)-1
    divisor = gcd(*c)
    c = [x//divisor for x in c]
    b = [z*factorial(j)*factorial(n-j) for j, z in enumerate(c)]
    result = []

    def visit(b, lo, hi):
        assert b[0] and b[-1]
        signs = [z > 0 for z in b if z]
        k = sum(u != v for u, v in zip(signs, signs[1:]))
        if k == 0:
            return
        if k > 1:
            assert hi-lo > 1, "unresolved multiplicity or cluster"
            p, q = split(b)
            mid = (lo+hi)//2
            visit(p, lo, mid)
            visit(q, mid, hi)
            return
        while hi-lo > 1:
            mid = (lo+hi)//2
            y = value(c, mid)
            assert y, "root exactly on grid"
            if (y > 0) == signs[0]:
                lo = mid
            else:
                hi = mid
        assert value(c, lo)*value(c, hi) < 0
        result.append(lo)

    visit(b, 0, GRID)
    return result


def check():
    assert __debug__
    c = [1]
    expected = []
    for a in [16, 2, 99998, 6, 4, 100000]:
        # x/(1-x) = 1/a
        c = mul(c, [-1, a])
        expected.append(GRID//(a+1))
    # Use odd denominators for every root.
    assert roots(c) == sorted(expected)
    assert not roots([1, -1, 1])
    assert roots([-2, -1, 5]) == [(isqrt(41*GRID**2)-3*GRID)//8]
    for bad in ([1, -2, 1], [1, -4, 4], [1, -1], [0, 1], [0]):
        try:
            roots(bad)
        except AssertionError:
            continue
        raise AssertionError("accepted unresolved test")
    print("Root isolation tests passed.")


if __name__ == "__main__":
    check()
