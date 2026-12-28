"""Small exact checks of the two conditional models. Display uses decimal rounding."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def centered(rows, selected):
    c = [int(i in selected)-Q(len(selected), len(rows)) for i in range(len(rows))]
    return tuple(dot(c, column) for column in zip(*rows, strict=True))


def top(keys):
    order = sorted(range(len(keys)), key=lambda i: (-keys[i], i))
    assert keys[order[15]] > keys[order[16]]
    return set(order[:16])


def key(numerator, norm2):
    """Signed square preserves the order of the real keys."""
    assert norm2 > 0
    return Q(numerator*abs(numerator), norm2)


def quadratic_minimum(f):
    c = f(0)
    a = Q(f(1)+f(-1)-2*c, 2)
    b = Q(f(1)-f(-1), 2)
    if a > 0 and abs(b) < 2*a:
        return f(-b/(2*a))
    return min(f(-1), f(1))


def cross_bound(beta, gamma, variance, d):
    if min(beta, beta+gamma) <= 0:
        return Q(1)
    return Q(variance, variance+d*(beta**2-min(0, gamma)**2))


def prospective(a, h, radius=40):
    """Enumerate both scores and test directions for every possible hidden dot."""
    d = 64
    rows = [(1, 0, 0, 0)]*15 + [(-1, 0, 0, 0)]*46
    # Last two columns are coefficients of the two hidden unit vectors.
    rows += [(h**3, 1, 0, 0), (0, 1, h**2, 0), (-radius*a, 0, 0, radius)]
    common = set(range(15))
    proposed = top([key(x, x*x+y*y) for x, y, _, _ in rows])
    assert proposed == common | {61}
    u = centered(rows, proposed)
    assert u == (Q(91, 4)+radius*a/4+3*h**3/4, Q(1, 2), -h**2/4, Q(-radius, 4))
    L2 = dot(u[:2], u[:2])
    cheap = (h**4+h**6)/(Q(9, 25)*L2)
    assert 0 < cheap < Q(1, 10**8)
    t = Q(1, 2)/a
    mu, var = t/2, (1-t*t)/d
    high = a+h
    low = mu-var/(high-mu)
    prob = var/(var+(high-mu)**2)
    assert 0 < low < mu < high and 3*mu**2+(a+Q(1, 100))**2 < 1
    assert prob*high+(1-prob)*low == mu
    assert prob*(high-mu)**2+(1-prob)*(low-mu)**2 == var
    assert 1-3*mu**2-prob*high**2-(1-prob)*low**2 == (d-1)*var
    for score, entrant in [(low, 62), (high, 63)]:
        keys = [key(x+b*mu+c*score, x*x+y*y+b*b+c*c) for x, y, b, c in rows]
        full = top(keys)
        assert full == common | {entrant} and full != proposed
        assert (keys[63] <= 0) == (entrant == 62)
        v = centered(rows, full)

        def inner(p, q, s):
            return dot(p, q)+s*(p[2]*q[3]+p[3]*q[2])

        if entrant == 63:
            assert v == (Q(91, 4)-3*radius*a/4-h**3/4, Q(-1, 2),
                         -h**2/4, Q(3*radius, 4))
            assert max(inner(u, v, s) for s in (-1, 1)) < 0
        else:
            assert min(inner(u, v, s) for s in (-1, 1)) > 0
            assert quadratic_minimum(lambda s:
                25*inner(u, v, s)**2-16*inner(u, u, s)*inner(v, v, s)) > 0
    limit = cross_bound(a, Q(-1, 2), 1, d)
    assert limit == var/(var+(a-mu)**2)
    assert mu-var/(a-mu) == (Q(1, 4)-Q(1, d))/a
    bound = cheap+limit
    naive = cheap+cross_bound(a, 0, 1, d)
    assert prob < limit < bound and naive < Q(1, 20)
    assert (bound < Q(1, 20)) == (prob < Q(1, 20)) == (a == Q(4, 5))
    return prob, limit, bound, naive


def radii():
    h = Q(1, 1000)
    assert key(7, 65) > key(11, 32**2+43**2) > key(Q(1, 100), 1)
    assert 0 < h**3-h**4 < h**3+h**4 < 2*h*h < Q(1, 100)
    L2 = (Q(91, 4)+8+3*h**3/4)**2+Q(1, 4)
    assert h**6+(h**4+2*h*h)**2 < Q(9, 25)*L2
    bound = cross_bound(Q(32, 43), Q(-1, 2), 1, 64)
    assert bound == Q(1849, 37801) < Q(1, 20)
    prob = prospective(Q(8, 11), h, radius=44)[0]
    assert prob == Q(255234375, 4835275351) > Q(1, 20)
    print("Radius 43 upper bound and radius 44 realized failure", bound, prob)


def pair_dependence():
    """Two opposite projected errors invalidate the zero-covariance shortcut."""
    beta, high, d = Q(4, 5), Q(81, 100), 20
    p = 1/(1+d*high**2)
    low = -1/(d*high)
    assert -1 < low < 0 < beta < high < 1
    assert p*high+(1-p)*low == 0
    assert p*high**2+(1-p)*low**2 == Q(1, d)
    # Gap beta - X with U_i = -X, U_j = X and both s = 1/2.
    joint = cross_bound(beta, 0, 1, d)
    wrong = cross_bound(beta, 0, Q(1, 2), d)
    assert wrong < Q(1, 20) < p < joint
    print("Opposite scores, zero-covariance shortcut, actual, valid", wrong, p, joint)


def worst_ratio(mu0, mu1, D, L):
    assert min(mu0, mu1) > 0 and min(D, L) >= 0
    if L*mu0 <= 2*D*mu1:
        return Q(D, mu0**2)
    return Q(L**2, 4*mu1*(L*mu0-D*mu1))


def endpoints():
    z, x = Q(1, 1000), Q(67, 25)
    p = 2*x-46*z
    d, k = 64, Q(-3, 5)
    rows = [(z, z, z, 0, 0)]*15 + [(-z, 0, 0, 0, 0)]*47
    rows += [(p, z, 0, 1, 0), (p, 0, z, 0, 1)]
    head = top([key(r[0]+r[1], dot(r[:2], r[:2])) for r in rows])
    full = top([key(r[0]+r[1]+2*r[2], dot(r, r)) for r in rows])
    assert head == set(range(15)) | {62} and full == set(range(15)) | {63}
    u, v = centered(rows, head), centered(rows, full)

    def moments(s):
        X = dot(u, u)+2*s*u[3]*u[4]
        Y = dot(v, v)+2*s*v[3]*v[4]
        Z = dot(u, v)+s*(u[3]*v[4]+u[4]*v[3])
        assert X == Y == x*x+265*z*z+Q(10-6*s, 16)
        assert Z == x*x+264*z*z+Q(-6+10*s, 16)
        return X, Z

    X0, Z0 = moments(0)
    X1, Z1 = moments(1)
    intercept = Z0-Q(4, 5)*X0
    slope = Z1-Q(4, 5)*X1-intercept
    a = intercept/slope
    assert a == Q(140383, 231250) and slope == Q(37, 40)
    ratio = worst_ratio(a, a+k, 1, 2)
    assert ratio == 1/(a*a-k*k)
    assert ceil(19*ratio) == 2230 and ceil(19/(a*a)) == 52
    risk = ratio/(ratio+d)
    assert 1/(1+d*a*a) < Q(1, 20) < risk
    b, r = Q(99, 101), Q(20, 101)
    assert b*b+r*r == 1
    bad = []
    cosines = []
    for e, f in product((-1, 1), repeat=2):
        plane1 = (b, r*e/8)
        plane2 = ((-3*b+4*r*f/8)/5, (4*b+3*r*f/8)/5)
        assert dot(plane1, plane1) == dot(plane2, plane2) == 1-63*r*r/64
        s = dot(plane1, plane2)
        assert s == k*b*b+b*r*(e+f)/10+3*r*r*e*f/320
        X, Z = moments(s)
        cosines.append(Z/X)
        assert (5*Z < 4*X) == (s < -a)
        if s < -a:
            bad.append((e, f))
    assert bad == [(-1, -1)]
    print("Two endpoints, threshold, first dimensions", a, 52, 2230)
    print("Bounds at zero strength and over all strengths",
          f"{float(1/(1+d*a*a)):.9f}", f"{float(risk):.9f}")
    print("Actual 1/4, four cosines", *(f"{float(c):.9f}" for c in cosines))


def exact_moments():
    """Independent biased unit vectors in a common plane, all 64 joint outcomes."""
    theta, d = Q(9, 25), 2
    # (probability, first coordinate, second coordinate), mean (3/5,0).
    base = [(Q(2, 5), 1, 0), (Q(1, 10), -1, 0),
            (Q(1, 4), Q(3, 5), Q(4, 5)), (Q(1, 4), Q(3, 5), Q(-4, 5))]
    assert sum(p*x for p, x, y in base) == Q(3, 5)
    assert sum(p*y for p, x, y in base) == sum(p*x*y for p, x, y in base) == 0
    assert sum(p*x*x for p, x, y in base)-theta == (1-theta)/d
    assert sum(p*y*y for p, x, y in base) == (1-theta)/d
    K = ((1, 0, -1), (0, 1, 0), (-1, 0, 1))
    A = ((0, 3, 4), (3, 0, -2), (4, -2, 0))
    n, m = 3, 3
    pairs = list(combinations(range(n), 2))
    D = sum(A[i][j]**2 for i, j in pairs)
    L = sum(A[i][j]*K[j][k]*A[k][i] for i, j, k in product(range(n), repeat=3))
    mu = theta*sum(A[i][j]*K[i][j] for i, j in pairs)
    mass = mean = var = e1 = e2 = 0
    for (p, a, b), (q, x, y), (r, f, g) in product(base, repeat=3):
        weight = p*q*r
        U = ((a, b), (-y, x), (-f, -g))
        assert all(dot(u, u) == 1 for u in U)
        w = [dot(U[i], U[j]) for i, j in pairs]
        test = sum(A[i][j]*v for (i, j), v in zip(pairs, w, strict=True))
        error = sum((v-theta*K[i][j])**2 for (i, j), v in zip(pairs, w, strict=True))/m
        mass += weight
        mean += weight*test
        var += weight*(test-mu)**2
        e1 += weight*error
        e2 += weight*error**2
    assert mass == 1 and mean == mu
    assert d*var == (1-theta)**2*D+theta*(1-theta)*L
    f = g = Q(1, 3)
    lam = 2
    cap = (1-theta**2)*(1+2*g*theta+(f+6*lam)*theta**2)/(m*d)
    cap += 3*(1-theta)**2/(n*d*d)
    assert e1 == (1-theta**2)/d and 0 < e2-e1**2 <= cap
    print("64 draws, exact mean and sharp variance", mean, var)
    print("Mean discrepancy, variance, audit variance bound", e1, e2-e1**2, cap)


if __name__ == "__main__":
    assert __debug__
    for a in (Q(4, 5), Q(7, 10)):
        for h in (Q(1, 100), Q(1, 1000), Q(1, 10**6)):
            prob, limit, bound, naive = prospective(a, h)
            print("a", a, "h", h, "limit", limit, "actual, bound, no bias",
                  *(f"{float(x):.10f}" for x in (prob, bound, naive)))
    radii()
    pair_dependence()
    endpoints()
    exact_moments()
