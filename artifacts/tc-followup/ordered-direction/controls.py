"""Small exact challenges including a touching root and one unknown scalar."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt

from extremes import certificate, accepts, count, sturm, odd_roots, endpoint


def check_sturm():
    n = 0
    for degree in range(1, 6):
        for roots in combinations_with_replacement(range(-3, 4), degree):
            p = [1]
            for x in roots:
                p = [a-x*b for a, b in zip([0]+p, p+[0])]
            seq = sturm(p)
            assert count(seq) == len(set(roots))
            assert odd_roots(p) == sum(roots.count(x) % 2 for x in set(roots))
            for u, v in [(3, 1), (17, 4), (1, 19)]:
                assert count(seq, (u, v)) == sum(v*x*x < u for x in set(roots))
            n += 1
    assert endpoint([-2, 0, 1], -1, (2, 1)) == 0
    assert endpoint([-2, 1], 1, (4, 1)) == 0
    print('signed root checks', n)


def limits():
    n = 0
    for a in range(1, 13):
        for c in range(-a, a+1):
            for d in range(17):
                assert certificate(a, a, c, d, True) == (20*c-16*a >= 9*d)
                assert certificate(a, a, c, d, False) == (20*c-16*a+d < 0)
                n += 1
    print('equal visible lengths, each sign', n)
    # Common displacement at the threshold. The maximum opposite shift
    # also touches the threshold, which rules out a strict negative answer.
    assert certificate(9, 9, 9, 4, True)
    assert not certificate(9, 9, 9, 5, True)
    assert not certificate(4, 4, 3, 4, False)
    assert certificate(4, 4, 3, 3, False)
    # Unequal lengths, no fixed hidden difference. A common shift of
    # squared length 4 attains cosine 4/5 for visible lengths 1 and 4.
    assert certificate(1, 16, 4, 0, True)
    assert not certificate(1, 25, 5, 0, True)
    for args in [(0, 4, 0, 0), (1, 2, 2, 4), (1, 1, 0, -1), (1.0, 2, 1, 3)]:
        try:
            certificate(*args, True)
        except ValueError:
            continue
        raise AssertionError(args)
    print('tangencies, zero difference and malformed inputs passed')


def sample():
    n = 0
    for a in range(1, 8):
        for b in range(1, 8):
            for c in range(-isqrt(a*b), isqrt(a*b)+1):
                for d in (0, 1, 3, 16):
                    for common in (True, False):
                        safe = certificate(a, b, c, d, common)
                        assert safe == certificate(b, a, c, d, common)
                        assert safe == certificate(29*a, 29*b, 29*c, 29*d, common)
                        if not safe:
                            continue
                        for s in range(-6, 7):
                            for r in (0, 1, 7):
                                # Coordinate along the difference, plus an orthogonal
                                # component. Four times both shifts, then scale by 16.
                                x = (s+2)**2*d + r*r
                                y = (s-2)**2*d + r*r
                                z = ((s*s-4)*d+r*r)*(1 if common else -1)
                                assert accepts(16*a+x, 16*b+y, 16*c+z) == common
                                n += 1
    print('direct completions at uniform verdicts', n)


def panel():
    # Four candidates, one winner, head sign and a private unit tag per
    # candidate. The validation gradient has one final scalar of value 1.
    for changed in range(4):
        heads = (1, -1, -1, -1)
        tails = list(heads)
        tails[changed] *= -1
        z = [Fraction((h+t)*abs(h+t), 2+t*t) for h, t in zip(heads, tails)]
        assert z[0] > max(z[1:]) and z[changed] == 0
        if changed == 0:
            assert max(z[1:]) < -1
        else:
            assert z[0] > 1
    print('four-row reversal, all four last IDs passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    check_sturm()
    limits()
    sample()
    panel()
