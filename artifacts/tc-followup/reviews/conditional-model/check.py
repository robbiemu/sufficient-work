"""Independent exact checks of conditional risk and the stopped-probe caveat."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, prod


def two_point(a, k, h, d):
    t = k/a
    mu = t*k
    top = a+h
    variance = (1-t*t)/d
    bottom = mu-variance/(top-mu)
    high_mass = (mu-bottom)/(top-bottom)
    assert -1 <= bottom < mu < top <= 1
    assert high_mass*top**2+(1-high_mass)*bottom**2 == mu**2+variance
    if h == 0:
        assert high_mass == 1/(1+d*(a*a-k*k))
    return high_mass, mu, variance, top, bottom


def panel(a, amplitude, h):
    k = Q(1, 2)
    p, mu, var, high, low = two_point(a, k, h, 64)
    cap = two_point(a, k, 0, 64)[0]
    assert 0 < low < a and 3*mu**2+high**2 < 1
    assert 1-3*mu**2-(p*high**2+(1-p)*low**2) == 63*var
    # The projected insider has the only strictly positive contender key.
    # Full keys of O and I are positive. The high R beats O.
    assert 0 < h**6/(1+h**6) < mu**2*h**4/(1+h**4) < h*h/(1+a*a) < 1
    # Center directly with multipliers +3 and -1 on the five row types.
    r = amplitude*a
    before = (3*15+46+3*h**3+r, 2)
    after = (3*15+46-h**3-3*r, -2)
    # Four times the hidden sums are -A u_R-h^2 u_O and 3A u_R-h^2 u_O.
    visible = sum(x*y for x, y in zip(before, after, strict=True))
    assert visible-3*amplitude**2+2*amplitude*h**2+h**4 < 0
    budget = Q(9, 25)*sum(x*x for x in before)/16
    cheap = (h**4+h**6)/budget
    assert 0 < cheap < Q(1, 10**8)
    assert p < cap and cheap+1/(1+64*a*a) < Q(1, 20)
    assert (p < Q(1, 20)) == (cap+cheap < Q(1, 20)) == (a == Q(4, 5))
    return p, cap


def cases():
    h = Q(1, 1000)
    for a in (Q(4, 5), Q(7, 10)):
        for offset in (Q(1, 100), h, Q(1, 10**6)):
            p, cap = panel(a, 40, offset)
            print("64 by 16", a, offset, "failure and limit", p, cap)
    # One visible innovation direction of O among 128 forces R high.
    p = panel(Q(4, 5), 40, h)[0]
    other = (128*p-1)/127
    event = Q(1, 128)
    assert 0 < other < 1 and event+(1-event)*other == p < Q(1, 20)
    assert Q(4, 5)+h > Q(1, 2)
    print("Pilot release mass", event, "conditional failure 1, initial failure", p)
    # Radius 43. All residuals can vary independently under their bounds.
    assert Q(49, 65) > Q(121, 32**2+43**2) > (2*h*h)**2 > (h**3+h**4)**2
    assert h**3-h**4 > 0 and h**6+(h**4+2*h*h)**2 < Q(9, 25)*30**2
    safe = two_point(Q(32, 43), Q(1, 2), 0, 64)[0]
    fail = panel(Q(8, 11), 44, h)[0]
    assert safe == Q(1849, 37801) < Q(1, 20) < fail == Q(255234375, 4835275351)
    print("Radius 43 upper and 44 actual", safe, fail)
    actual = two_point(Q(4, 5), Q(0), Q(1, 100), 20)[0]
    assert Q(5, 133) < Q(1, 20) < actual == Q(500, 7061) < Q(5, 69)


def endpoints():
    x, z = Q(67, 25), Q(1, 1000)
    def margin(s):
        y = x*x+(12*z)**2+(11*z)**2+(10-6*s)*Q(1, 16)
        dot = x*x+2*12*11*z*z+(-6+10*s)*Q(1, 16)
        return 5*dot-4*y
    a = margin(0)/(margin(1)-margin(0))
    k = Q(3, 5)
    assert a == Q(140383, 231250) > k and margin(-k) > 0
    assert (ceil(19/a**2), ceil(19/(a**2-k**2))) == (52, 2230)
    b, r = Q(99, 101), Q(20, 101)
    failed = []
    for e, f in product((-1, 1), repeat=2):
        dot = b*(-3*b+4*f*r/8)/5 + (e*r/8)*(4*b+3*f*r/8)/5
        if margin(dot) < 0:
            failed.append((e, f))
    assert failed == [(-1, -1)]
    print("Endpoints", a, "thresholds 52 and 2230, interior failure 1/4")


def inner(u, v):
    return sum(x*y for x, y in zip(u, v, strict=True))


def four_rows():
    # Unit axis laws with conditional mean b*m and covariance (1-b^2)I/2.
    axes = ((1, 0), (0, 1), (-1, 0), (0, -1))
    b = Q(2, 3)
    theta = b*b
    def weight(u, m):
        c = inner(u, m)
        return ((1+c*b)**2 if c else 1-theta)/4
    edges = list(combinations(range(4), 2))
    a = dict(zip(edges, (-2, 3, 1, 5, -6, 7), strict=True))
    kernel = {(i, j): inner(axes[i], axes[j]) for i, j in edges}
    expected = sum(theta*kernel[e]*a[e] for e in edges)
    squares = sum(x*x for x in a.values())
    vectors = [[sum(a[min(i,j), max(i,j)]*axis[k] for j, axis in enumerate(axes) if i != j)
                for k in range(2)] for i in range(4)]
    linear = sum(inner(v, v) for v in vectors)
    mass = mean = variance = first = second = 0
    for u in product(axes, repeat=4):
        p = prod(weight(y, m) for y, m in zip(u, axes, strict=True))
        values = {(i, j): inner(u[i], u[j]) for i, j in edges}
        test = sum(a[e]*values[e] for e in edges)
        error = sum((values[e]-theta*kernel[e])**2 for e in edges)/len(edges)
        mass += p
        mean += p*test
        variance += p*(test-expected)**2
        first += p*error
        second += p*error**2
    assert mass == 1 and mean == expected
    assert 2*variance == (1-theta)**2*squares+theta*(1-theta)*linear
    assert first == (1-theta**2)/2
    # m=6, n=4, d=2, Lambda=2, f=g=1/3.
    cap = (1-theta**2)*(1+2*theta/3+37*theta**2/3)/12 + 3*(1-theta)**2/16
    assert 0 < second-first**2 < cap
    print("256 draws, variance in (5), discrepancy variance and cap", variance, second-first**2, cap)


if __name__ == "__main__":
    assert __debug__
    cases()
    endpoints()
    four_rows()
