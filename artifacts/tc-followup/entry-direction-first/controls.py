"""Two actual winner sets at identical observations and an adverse completion."""
from fractions import Fraction as F
from math import isqrt
from reader import IDS, decision, exact
from ellipsoid import limit, root
from extremes import accepts


def panel(visible):
    # Fifteen small winners, a sixteenth, challenger, and 47 small losers.
    # Query (2,1), visible first coordinate. First 17 visible scores tie.
    unit = 14100
    loser = (10*visible-29)*30
    p = [unit//50]*15+[unit, unit]+[-loser]*47
    z = [unit//100]*15+[0]*49
    def attempt(wait):
        buy = [-1]*64
        def read(i, h):
            assert buy[i]+1 == h
            buy[i] = h
            return 2*p[i]+h*z[i], p[i]**2+h*z[i]**2
        def gram(i, j, h):
            assert min(buy[i], buy[j]) >= h
            return p[i]*p[j]+h*z[i]*z[j]
        def sums(s, f, h):
            assert min(buy) >= h == 0
            assert {s, f} <= {tuple(range(16)), tuple(range(15))+(16,)}
            a = 4*sum(p[i] for i in s)-sum(p)
            b = 4*sum(p[i] for i in f)-sum(p)
            assert a == b == visible*unit
            return a*a, b*b, a*b
        return decision(0, (4, 5), read, gram, sums, wait=wait)

    if visible == 8:
        major, rho = F(4, 3), F(unit*unit, 3)
        assert root(major)*root(rho) > root(major*rho) == 2*unit//3
    posted = attempt(False)
    direct = attempt(True)
    assert direct['cost'] == 17 and direct['cases'] == 1
    assert posted['cost'] == 16+int(visible < 8)
    assert posted['cases'] == 1+int(visible >= 8)
    z[16] = 6*unit//5
    z[17] = 45*unit//100+z[16]
    rank = sorted(IDS, key=lambda i: exact(2*p[i]+z[i], p[i]**2+z[i]**2, i, 1), reverse=True)
    assert 16 in rank[:16] and 15 not in rank[:16]
    sx = 4*sum(z[:16])-sum(z)
    sy = 4*sum(z[i] for i in rank[:16])-sum(z)
    assert sx == -sy == -2*z[16]
    q = (visible*unit)**2
    assert accepts(q+sx*sx, q+sy*sy, q+sx*sy) == (visible >= 8)
    print('visible', visible, 'visits', posted['cost'], 'sets', posted['cases'],
          'second completion cosine', F(q+sx*sy, q+sx*sx))


def envelope():
    count = 0
    for t in (F(4), F(5, 2), F(999, 43)):
        v = 1
        d = t/(t-v)
        for a in range(6):
            for b in range(6):
                for r in (F(0), F(1, 3), F(9, 7), F(100)):
                    rho = r*r/d
                    bound = limit(F(a*a+b*b), F(a), v, [rho, 4*rho], t)
                    for i in range(-8, 9):
                        co = F(2*i*8, i*i+64)
                        si = F(64-i*i, i*i+64)
                        # Use a slightly smaller rational perpendicular component.
                        perp = F(isqrt(int(10**12*rho)), 10**6)
                        assert perp**2 <= rho
                        trial = (a+12*r*co)**2+(b+12*perp*si)**2
                        assert trial <= bound
                        count += 1
    assert root(F(5, 3))**2 >= F(5, 3)
    print('ellipsoid points covered', count)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    for value in (8, 6):
        panel(value)
    envelope()
