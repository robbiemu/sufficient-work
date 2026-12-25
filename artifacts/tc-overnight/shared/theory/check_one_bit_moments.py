"""Exact source checks, all ternary book splits, and joint and local lower bounds."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod


def samples(n, eta):
    z = [Q(3, 4)+Q(i, 4*(n-1)) for i in range(n)]
    w = [1/prod(a*a-b*b for b in z if a != b) for a in z]
    total = sum(map(abs, w))
    data = []
    for a, c in zip(z, w, strict=True):
        neg = Q(2+eta*(1 if c > 0 else -1), 64)
        for r, s in product((-1, 1), repeat=2):
            p = abs(c)/total*(neg if s < 0 else 1-neg)/2
            data.append((r*a, s, p))
    assert sum(p for _, _, p in data) == 1
    return data


def stats(data):
    return sum(p*(1-abs(x))**2 for x, s, p in data), sum(4*p*abs(x) for x, s, p in data if s == -1)


def moments(data, k):
    return [sum(p*x**i*s**j for x, s, p in data) for i in range(k+1) for j in range(2)]


def books():
    words = [b for n in (1, 2) for b in combinations((-1, 0, 1), n)]
    for u, v, w in product(words, repeat=3):
        if len(u)*len(v)*len(w) <= 2:
            yield u, v, w


def replay(data):
    base, extra = stats(data)
    trials = 0
    for us, vs, ws in books():
        # Joint minimum at price one by minimizing each atom's sum.
        joint = sum(p*min((x*s-u*v)**2+(x-u*w)**2 for u, v, w in product(us, vs, ws))
                    for x, s, p in data)
        assert joint >= 2*base+extra
        # Separate first loss. At most one field can be nonconstant.
        groups = {}
        for x, s, p in data:
            key = x if len(us) == 2 else s if len(vs) == 2 else None
            groups.setdefault(key, []).append((x*s, p))
        separate = sum(min(sum(p*(target-u*v)**2 for target, p in group)
                           for u, v in product(us, vs)) for group in groups.values())
        assert separate >= base+extra
        trials += 1
    for step in range(9):
        a = Q(step, 8)
        d1, d2 = 0, 0
        for x, s, p in data:
            alpha = a if s == -1 else 0
            for sign, mass in ((1, 1-alpha), (-1, alpha)):
                u = (1 if x > 0 else -1)*sign
                d1 += mass*p*(x*s-u)**2
                d2 += mass*p*(x-u)**2
        assert (d1, d2) == (base+(1-a)*extra, base+a*extra)
    return trials


def study():
    tried = 0
    for n in range(2, 18):
        a, b = samples(n, 1), samples(n, -1)
        # The identities include all required powers of x, even before
        # the additional sign factor is charged to the monomial degree.
        assert moments(a, 2*n-3) == moments(b, 2*n-3)
        assert moments(a, 2*n-2) != moments(b, 2*n-2)
        (d, cost), (e, other) = stats(a), stats(b)
        assert d == e and cost != other
        if n <= 5:
            tried += replay(a)+replay(b)
        if n == 3:
            assert (d, d+cost, d+other) == (Q(11, 448), Q(477, 3584), Q(479, 3584))
            print("matched to degree 3, floor", d, "first minima", d+cost, d+other)
    print("16 pairs with moment checks up to degree 31, all separated")
    print("source/book cases with independent lower bounds", tried)
    print("attaining joint schedules", 8*9)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    study()
