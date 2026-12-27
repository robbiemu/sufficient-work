"""Rational enclosures and actual finite policies for the width-two interval."""

from fractions import Fraction as F
from itertools import product

from narrow_lines import coeffs, draw, mean, multiply


def inequalities():
    s, r = F(".99994"), F(".01")
    assert s*s < 1-r*r
    assert 2*F(".67712") > F(4, 3)/s
    assert (2-F(".67712"))**2 > F(7, 4) > (2-F(".67713"))**2
    assert F(".8228")**2 < F(".67712") and F(".8229")**2 > F(".67713")
    assert (1+r)/s-1 < F(".0101")
    h0, h1 = F(".67712"), F(".67713")
    assert h1+2*F(".0101")/3 < F(".684")
    assert F(".684")*F(".0101")/2 < F(".059")**2
    assert h0/2-F(".059") > F(".279") and F(".684")/2+F(".059") < F(".402")
    assert (1-s)*(1+r)/s+r*F(".402")*(1-F(".279"))/h0 < F(".0044")
    assert h1+2*F(".0044")/3 < F(".681")
    assert F(".0088") < min(F(".8228")-F(".72"), F(".92")-F(".8229"))**2
    assert F(".681")*F(".0044")/2 < F(".039")**2
    assert h0/2-F(".039") > F(".299") and F(".681")/2+F(".039") < F(".38")
    assert F(".08")*F(".299") > r
    assert F(".08")*((2*s/F(".92")-1)*F(".299")-F(".323")) > r*F(".061")
    m = F(".155")
    assert F(".323")**2/(s*h0) < m
    assert (1-s)*F(".681")/F(".72") + r*r/F(".08") + m*r*r*F(".92")/F(".08")**2 < F(".0036")
    assert F(".0036")*F(".92") < min(F(".8228")-F(".76"), F(".89")-F(".8229"))**2
    assert 2*(F(".681")-h1) > F(".0036")
    z, l = F(".89"), F(".11")
    assert 2*s*h0/z**3 > 2*r*r/l**3 + m*r*r*(4/l**3+6*z/l**4)
    assert s*h0 > F(".82")**2
    z, l = F(".84"), F(".16")
    assert 1-F(".681")/z**2 > r*r/l**2 + m*r*r*(1+z)/l**3
    assert r*F(".323")*z/(2*l*s) < F(".009")
    assert r*F(".323")/l**2 + r/l < F(".19")
    assert F(".5")-F(".19")*(F(".5")+F(".009")/h0) > F(".402")
    assert F(".82")*F(".402") > F(".323")
    print("rational inequalities over 0 < rho <= 1/100 pass")


def solve(k):
    r, s = coeffs(k)
    assert r <= F(".01")

    def objective(z, h):
        a = (1-h)**2/(s*h)
        l = 1-z
        val = s*h/z+2*h-3+z-r*r/l-a*r*r*z/l**2
        der = 1-s*h/z**2-r*r/l**2-a*r*r*(1+z)/l**3
        return val, der

    def minimized(h):
        left, right = F(".82"), F(".84")
        for _ in range(78):
            z = (left+right)/2
            val, der = objective(z, h)
            if der < 0:
                left = z
            else:
                right = z
        # Convexity gives this global tangent lower bound. Its distance
        # factor is bounded by 1 on the entire z interval of interest.
        return val-abs(der), val, z

    lo, hi = F(".67712"), F(".681")
    for _ in range(54):
        h = (lo+hi)/2
        lower, upper, trial = minimized(h)
        if upper <= 0:
            lo = h
        else:
            assert lower > 0
            hi = h
    assert minimized(hi)[0] > 0
    _, bound, z = minimized(lo)
    assert bound <= 0 and lo > F(".67712")
    assert hi-lo < F(1, 10**18)
    outcomes = witness(r, s, lo, z)
    print(f"rho={r} attainable d={lo/2} excluded d={hi/2} "
          f"approx={float(lo/2):.14f} draws per mode={outcomes}")


def witness(r, s, h, z):
    l, d = 1-z, h/2
    xi = r*(1-h)*z/(2*l*s)
    p = (d+xi, d-xi)
    b = [s*x/z-(1-h) for x in p]
    y = [(l*b[0]+r*b[1])/(l*l+r*r), (l*b[1]-r*b[0])/(l*l+r*r)]
    # Below the root the inequalities have slack. Increase both private
    # active means to restore x dot y = h/2 at the lower rational bracket.
    bump = (d-sum(x*u for x, u in zip(p, y)))/h
    assert bump >= 0
    y = [u+bump for u in y]
    v = (s*p[0]/z+r*y[1], s*p[1]/z-r*y[0])
    X = (p, (-z*y[1], z*y[0]))
    Y = ((y[0], -v[1]), (y[1], v[0]))
    target = ((d, d*r), (0, d*s))
    assert multiply(X, Y) == target
    R = sum(y)-h
    prob = []
    for i in range(2):
        eligible = 1-h+y[i]-R
        a, b = (z*y[i]-R)/eligible, v[i]/eligible
        assert min(a,b,1-a-b) >= 0
        prob.append((1-a-b, a, b))
    draws = []

    def add(mass, active, flags):
        first = [int(active == i) for i in range(2)]
        second = first if flags is not None else [1, 1]
        extra = (1, 1) if flags is None else flags[::-1]
        bits = (first + [int(f == 1) for f in extra] + second
                + [int(f == 2) for f in extra])
        U, V = draw(bits)
        assert mass >= 0 and multiply(U, V) == ((int(active is not None), 0), (0, 0))
        draws.append((mass, U, V))

    for i in range(2):
        add(y[1-i]-p[1-i], i, None)
        for code, weight in enumerate(prob[i]):
            flags = [0, 0]
            flags[i] = code
            add((h-y[1-i])*weight, i, flags)
    for i, j in product(range(3), repeat=2):
        add((1-h)*prob[0][i]*prob[1][j], None, [i,j])
    assert sum(w for w, _, _ in draws) == 1
    assert mean([(w, u) for w, u, _ in draws]) == X
    assert mean([(w, v_) for w, _, v_ in draws]) == Y
    for w, u, v_ in draws:
        if w:
            for center, rounded in [(X, u), (Y, v_)]:
                for i, j in product(range(2), repeat=2):
                    assert abs(center[i][j]) <= 1
                    assert abs(rounded[i][j] - center[i][j]) < 1
    identity = ((1, 0), (0, 1))
    reflection = ((r, s), (s, -r))
    restored = []
    for left, order in [(identity, identity), (reflection, ((0, 1), (1, 0)))]:
        assert multiply(multiply(left, target), order) == target
        for w, u, v_ in draws:
            restored.append((w/2, multiply(multiply(left, multiply(u,v_)), order)))
    assert mean(restored) == target
    for j in range(2):
        assert sum(w*(m[i][j]-target[i][j])**2 for i in range(2)
                   for w, m in restored) == d-d*d
    return len(draws)


if __name__ == "__main__":
    inequalities()
    for parameter in [200, 2000, 200000]:
        solve(parameter)
