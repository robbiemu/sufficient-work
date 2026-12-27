"""Independent exact checks for calibration.md. Python 3.11, no external inputs."""

from fractions import Fraction as F
from math import comb, prod

ell, L, q = F(7, 8), F(1, 8), F(1, 16)
M, Q = 4*q*(1-L*q), 4*ell**2*q
assert M == F(127, 512) and 8*L*q*q <= Q and 4*q <= M+Q
assert (1-ell**2)**2 + 8*q <= 1


def joint(m):
    """Integrate V(t) Z(t)^k on half cells. Match reversal moments k=4,...,m+3."""
    n, j = m+1, m//2
    theta = [F((-1)**i*comb(m, i), comb(m, j)) for i in range(n)]
    assert max(map(abs, theta)) == abs(theta[j]) == 1
    h = L/(2*n)
    u = ell + (2*j+1)*h

    def moment(i, k, left, right):
        z = ell + (2*i+1)*h
        return sum(F(c*(right**r-left**r), 8*r)*comb(k, b)*z**(k-b)*h**b
                   for b in range(k+1) for a, c in [(4, 35), (2, -30), (0, 3)]
                   for r in [a+b+1]) / (2*n)

    for k in range(m+4):
        assert sum(t*moment(i, k, -1, 1) for i, t in enumerate(theta)) == 0

    def dual(i):
        if i < j:
            return moment(i, 2, -1, 1)/u
        if i > j:
            return moment(i, 1, -1, 1)
        return moment(i, 2, -1, 0)/u + moment(i, 1, 0, 1)

    change = 4*q*sum(t*dual(i) for i, t in enumerate(theta))
    assert abs(change) == q*L/(48*n*n)
    return abs(change)


def tent(i, h, k):
    """Integral of x^k times the unit-slope tent on [ih,(i+1)h]."""
    r = k+2
    return ((i*h)**r-2*(i*h+h/2)**r+((i+1)*h)**r)/(r*(r-1))


def separate(m):
    """Walk to a box vertex matching reversal moments in x through degree m+1."""
    a, n = q, 2*(m+2)
    h = a/n
    theta = [F(0)]*n
    while True:
        free = [i for i, t in enumerate(theta) if abs(t) < 1][:m+3]
        if len(free) < m+3:
            break
        # Barycentric weights annihilate polynomials of degree at most m+1.
        d = {i: F(1, prod(i-j for j in free if i != j)) for i in free}
        step = min(((1 if v > 0 else -1)-theta[i])/v for i, v in d.items())
        for i, v in d.items():
            theta[i] += step*v
    assert all(abs(t) <= 1 for t in theta)
    assert sum(max(t, 0) for t in theta) >= F(n, 4)

    for k in range(m+2):
        assert sum(t*tent(i, h, k) for i, t in enumerate(theta)) == 0
    gain = 8*sum(max(t, 0)*(ell*tent(i, h, 0)+L*tent(i, h, 1))
                 for i, t in enumerate(theta))
    assert gain >= ell*a*a/(2*n)
    return gain


def hidden(n):
    """Eight tents per plateau bin preserve both queried totals exactly."""
    assert n % 16 == 0
    h = F(1, 8*n)
    gain = F(0)
    signs = (1, -1, -1, 1, -1, 1, 1, -1)
    for j in range(n//16):
        rows = list(enumerate(signs, start=8*j))
        for k in range(3):
            assert sum(t*tent(i, h, k) for i, t in rows) == 0
        gain += 8*sum(ell*tent(i, h, 0)+L*tent(i, h, 1) for i, t in rows if t > 0)
    assert gain == q*(ell+L*q/2)/(8*n)
    return gain


def binned(n, separate, end):
    """All-budget gaps for uniform or initial-interval reversals and a linear ramp."""
    # On [0,end], saving = 4 Z (a-dx), cost = 4 e Z².
    a, d, e = (F(1, 3), F(64, 9), F(1)) if separate else (q/end, 0, q/end)
    assert (end*(a+1)/4 if separate else a*end) == q

    def first(x):
        return 4*(ell*x+L*x*x/2)

    def totals(x):
        y = min(x, end)
        g = a*first(y)-4*d*(ell*y*y/2+L*y**3/3)
        if separate:
            g -= first(x)-first(y)
        z = ell+L*(x if separate else y)
        return g, 4*e*(z**3-ell**3)/(3*L)

    prefix = [totals(F(i, n)) for i in range(n+1)]
    bins = [(g-f, c-b) for (f, b), (g, c) in zip(prefix, prefix[1:])]
    knots = {F(0)} | {g/c for g, c in bins if c and g > 0}
    gaps = []
    for w in knots:
        slope = d+e*w*L
        x = min(end, max(F(0), (a-e*w*ell)/slope)) if slope else end
        g, c = totals(x)
        gaps.append(g-w*c-sum(max(0, gain-w*cost) for gain, cost in bins))
    bound = 4*(8/ell+L/ell**2)/n if separate else 4*L/(ell*n)**2
    assert min(gaps) >= 0 and max(gaps) <= bound
    return max(gaps)


print("m   joint dual shift   separate first saving")
for m in (0, 1, 2, 4, 8):
    print(m, joint(m), separate(m))
print("n   joint uniform   joint step   separate ramp   (worst bin gaps)")
for n in (1, 3, 16, 24, 64):
    print(n, binned(n, False, F(1)), binned(n, False, q), binned(n, True, 3*q))
print("n   separate gap hidden by the two totals per bin")
for n in (16, 32, 64):
    print(n, hidden(n))
