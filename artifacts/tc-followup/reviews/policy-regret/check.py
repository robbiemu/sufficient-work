"""Independent rational checks by piecewise polynomial quadrature."""

from fractions import Fraction as F


def area(f, a=0, b=1):
    weights = (41, 216, 27, 272, 27, 216, 41)
    return F(b-a, 840) * sum(w*f(a+(b-a)*F(i, 6)) for i, w in enumerate(weights))


for power in range(8):
    assert area(lambda x: x**power) == F(1, power+1)

ell, L, q = F(7, 8), F(1, 8), F(1, 16)


def z(x):
    return ell + L*x


d1 = area(lambda x: (1-z(x))**2)
d2 = area(lambda x: (1-z(x)**2)**2)
assert (d1, d2) == (F(1, 192), F(1163, 61440))
assert 1-d2 > F(1, 2)
top = 1-2*q
u = z(top)
lo, hi = 1-3*q/2, 1-q/2
M = 2*area(z, top, 1)
assert hi-lo == q and M == 4*area(z, lo, hi) == F(127, 512)
assert M/2 == F(127, 1024) and 4*ell**2*q == F(49, 256)
spend = 2*area(lambda x: z(x)*(z(x)-u), top, 1)
assert spend == F(191, 98304) <= 8*q*q*L < ell*M
assert 2*area(lambda x: z(x)-u, top, 1) + 4*u*(hi-lo) == M
assert 4*area(lambda x: z(x)**2, lo, hi) < 1-d2
print(f"floors {d1} {d2}, common first total {M}, rule cost {spend}")


def plateau(K):
    a = 2*q-F(1, 4*K)
    end = a+F(1, 2*K)
    assert 0 < a < end < 1

    def price(sign):
        mass = total = opt = F()
        for i, direction in enumerate((1, -1, -1, 1)):
            left, right = i*a/4, (i+1)*a/4
            mid = (left+right)/2

            def p(x):
                return F(1, 2) + sign*direction*min(x-left, right-x)

            for r, s in ((left, mid), (mid, right)):
                mass += area(p, r, s)
                total += area(lambda x: 4*z(x)*p(x), r, s)
                opt += area(lambda x: 4*z(x)*min(p(x), 1-p(x)), r, s)
        ramp = lambda x: K*(end-x)
        assert mass+area(ramp, a, end) == q
        tail = area(lambda x: 4*z(x)*ramp(x), a, end)
        return total+tail, opt+tail

    C, base = price(0)
    assert C == base and price(1) == price(-1)
    same, reduced = price(1)
    assert C == same and base-reduced >= ell*a*a/8
    print(f"K={K} four tents, both price drops {base-reduced}")


for slope in (F(2001, 1000), 4, 32):
    plateau(slope)


def joint(n):
    def integral(kind, f, cut=1, limit=1):
        def piece(i, x):
            t = 2*(n*x-i)-1
            delta = ((35*t**4-30*t*t+3)/8 if kind == 4
                     else kind*(5*t**3-3*t)/2)
            return q*(1+(-1)**i*delta)*f(x)

        value = F()
        for i in range(n):
            left, right = F(i, n), min(limit, F(i+1, n))
            if left >= right:
                break
            middle = max(left, min(right, cut))
            for a, b in ((left, middle), (middle, right)):
                if a < b:
                    value += area(lambda x: piece(i, x), a, b)
        return value

    for j in range(3):
        moments = {integral(k, lambda x: z(x)**j) for k in (-1, 0, 1, 4)}
        assert moments == {q*area(lambda x: z(x)**j)}

    for i in range(n):
        midpoint = F(2*i+1, 2*n)
        rate = 1/z(midpoint)
        cost = lambda x: 4*z(x)**2
        budget = q*area(cost, 0, midpoint)

        def dual(kind, lam):
            return integral(kind, lambda x: min(4*z(x), lam*cost(x)),
                            (1/lam-ell)/L) - lam*budget

        base = dual(0, rate)
        assert base == 4*q*area(z, midpoint, 1)
        assert abs(dual(4, rate)-base) == q*L/(48*n*n)
        improved = []
        for sign in (-1, 1):
            # Use the derivative from the complete prefix, including all earlier cells.
            shift = integral(sign, cost, limit=midpoint)-budget
            assert abs(shift) >= q/(6*n)
            candidate = dual(sign, rate+shift*L/(8*q))
            assert candidate-dual(sign, rate) >= shift*shift*L/(16*q)
            improved.append(candidate)
        assert sum(improved)/2-base >= q*L/(576*n*n)
    print(f"{n} full-law midpoint budgets, joint regret bound {q*L/(576*n*n)}")


for count in (1, 3):
    joint(count)
