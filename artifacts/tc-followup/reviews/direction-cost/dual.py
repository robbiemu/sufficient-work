"""Independent threshold check by optimizing a scalar AM-GM weight."""
from fractions import Fraction
from math import comb, isqrt, lcm
from pathlib import Path
import sys


def divide(a, b):
    r = list(map(Fraction, a))
    q = [0] * (len(a) + 1 - len(b))
    while len(r) >= len(b):
        k = len(r) - len(b)
        q[k] = r[-1] / b[-1]
        for j, c in enumerate(b):
            r[k+j] -= c*q[k]
        while r and not r[-1]:
            r.pop()
    return q, r


def simple_roots(p):
    a, b = p, [j*p[j] for j in range(1, len(p))]
    while b:
        a, b = b, divide(a, b)[1]
    if len(a) == 1:
        return p
    q, rem = divide(p, a)
    assert not rem
    d = lcm(*(x.denominator for x in q))
    return [int(x*d) for x in q]


def transformed(p, a, b, d):
    """Clear denominators after substituting (a+b*x)/(d+d*x)."""
    out = [p[-1]]
    for n, c in enumerate(reversed(p[:-1]), 1):
        out = [a*u + b*v + c*d**n*comb(n, j)
               for j, (u, v) in enumerate(zip(out+[0], [0]+out))]
    return out


def root(p, a, b, d):
    """Exact real root existence on [a/d,b/d] by rational subdivision."""
    todo = [(a, b, d)]
    reduced = False
    while todo:
        a, b, d = todo.pop()
        c = transformed(p, a, b, d)
        if c[0]*c[-1] <= 0:
            return True
        if min(c) >= 0 or max(c) <= 0:
            continue
        if not reduced:
            p = simple_roots(p)
            reduced = True
        todo.extend([(2*a, a+b, 2*d), (a+b, 2*b, 2*d)])
    return False


def cert(p, q, t, gap, common):
    assert p > 0 and q > 0 and p*q >= t*t and gap >= 0
    p, q = max(p, q), min(p, q)
    if gap == 0:
        aligned = t > 0 and 25*t*t >= 16*p*q
        if not common:
            return not aligned
        return aligned if 4*q >= p else 5*t >= p + 4*q
    s = 1 if common else -1
    poly = [0]*5
    for i, a in enumerate((-2*q, 5*t, -2*p)):
        for j, b in enumerate((-2*s, 5, -2*s)):
            poly[i+j] += 4*a*b
    poly[2] -= s*9*gap
    left = int(common)
    assert transformed(poly, left, 2, 2)[0] < 0
    return root(poly, left, 2, 2) == common


def controls():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'ordered-direction'))
    from extremes import certificate

    # Double roots, with equal cosine at a noncentral shift.
    for common, t, d, n, m in [(True, 10476, 320, -5, 4),
                                (False, 7236, 62720, 5, 56)]:
        p, q = 20250, 8100
        a = 4*m*m*p + (m+2*n)**2*d
        b = 4*m*m*q + (m-2*n)**2*d
        c = 4*m*m*t + (4*n*n-m*m)*d*(1 if common else -1)
        assert c > 0 and 25*c*c == 16*a*b and 9*b == 4*a
        for offset in (-1, 0, 1):
            x = (p, q, t, d+offset, common)
            assert certificate(*x) == cert(*x) == (offset < int(common))
    print('off-center contacts with one-unit perturbations', 6)

    n = 0
    for p in range(1, 9):
        for q in range(1, 9):
            for t in range(-isqrt(p*q), isqrt(p*q)+1):
                for d in (0, 1, 7, 31):
                    for common in (False, True):
                        x = (p, q, t, d, common)
                        assert cert(*x) == certificate(*x)
                        n += 1
    print('small integer Gram tests', n)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    controls()
