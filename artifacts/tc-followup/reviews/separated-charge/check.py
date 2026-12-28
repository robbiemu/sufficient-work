"""Independent rational checks for the separated-plane review. Python 3.11."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product


def beta_squared(k):
    q = 2*k / (k*k+1)
    return (1-q)**2 / (4*(1+q))


def mixing():
    # Three positive levels with both adjacent ratios tight, plus unused mass.
    strict = equal = 0
    for k in (F(9, 8), F(2), F(12), F(2000)):
        levels = (k*k, k, 1, 0)
        for i, j, l in combinations(range(15), 3):
            p = [F(x, 12) for x in (i, j-i-1, l-j-1, 14-l)]
            assert sum(p) == 1 and min(p) >= 0
            second = sum(w*h*h for w, h in zip(p, levels))
            mean = sum(w*h for w, h in zip(p, levels))
            s = sum(w*(1-w)*h for w, h in zip(p, levels))
            if s:
                b = beta_squared(k)*s*s
                gap = second-mean*mean-b
                assert gap > 0 and gap*gap > 4*mean*mean*b
                strict += 1
            else:
                assert max(p) == 1 and second == mean*mean
                equal += 1
    print("scalar mixtures", strict, "strict", equal, "equal")


def charge():
    checks = kinks = 0
    for a, b, d in ((4, 3, 5), (12, 5, 13), (24, 7, 25), (60, 11, 61)):
        # Rational half angles make the stated kappa rational too.
        u, v = F(a, d), F(b, d)
        c, s = u*u-v*v, 2*u*v
        total = 1+c+s
        kappa = (1+c)*(1-v)/(2*total)
        directions = [(u, v), (s, -c), (c, s)]
        for i in range(-16, 17):
            r = F(i, 16)
            directions.append(((1-r*r)/(1+r*r), 2*r/(1+r*r)))
        for x, y in directions:
            assert x*x+y*y == 1
            xi, eta = abs(x), abs(c*x+s*y)
            t, z = xi*eta, xi+eta
            weights = [0, F(1, 2), 1]
            if t > c:
                weights.append(c/t)
                kinks += 1
            for p in weights:
                cost = (p*(xi*xi+eta*eta+s*(1+c))+2*min(c, p*t))/total
                limit = p*z*(1+kappa*(1-p))
                assert cost <= limit
                if 0 < p < 1:
                    assert cost < limit
                if p == 1:
                    assert (cost == z) == (z in (s, 1+c))
                checks += 1
    print("charge tests", checks, "including", kinks, "interior cap switches")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def endpoint_prices():
    angles = [(F(4, 5), F(3, 5)), (F(7, 25), F(24, 25))]
    planes = [(r*b, b, c, s) for r, b, (c, s) in
              product((1, 2, 4), (F(1, d) for d in (4, 16, 64, 256)), angles)]

    def relation(pair, price, k):
        bounds = []
        for a, b, c, s in pair:
            m = min(a, price*b)
            assert ((1+c)/(2*(1+c+s)))**2 < beta_squared(k)
            bounds.append(((m*s)**2, k*k*(a*a+(price*b)**2+2*c*a*price*b), (m, c)))
        (lo, hi, key), (other_lo, other_hi, other_key) = bounds
        if key == other_key:
            return 0
        if lo >= other_hi:
            return 1
        if other_lo >= hi:
            return -1
        return None

    grouped = ordered = 0
    for pair in combinations_with_replacement(planes, 2):
        first = relation(pair, 1, F(12))
        last = relation(pair, 4, F(13))
        if first is None or last is None:
            continue
        assert first == last and (first == 0) == (pair[0] == pair[1])
        for j in range(3, 8):
            assert relation(pair, F(j, 2), F(12)) == first
        grouped += first == 0
        ordered += first != 0
    print("pairs passing both endpoints", grouped, "grouped", ordered, "ordered")


def groups():
    # Four equal angles and a singleton. At price one the separation is tight.
    c, s = F(4, 5), F(3, 5)
    cosines, sines = [c]*4+[F(7, 25)], [s]*4+[F(24, 25)]
    m, tiny, k = F(1, 2), F(1, 64), F(12)
    a, b = [1, m, m, m, tiny], [m, 1, m, m, tiny]
    assert (m*s)**2 == k*k*tiny*tiny*(2+2*cosines[4])
    assert max(((1+x)/(2*(1+x+y)))**2
               for x, y in zip(cosines, sines)) < beta_squared(k)
    # Neither order of the first two planes works at the smallest break.
    price = min(x/y for x, y in zip(a, b))
    minima = [min(x, price*y) for x, y in zip(a, b)]
    assert price == m and minima[0] != minima[1]
    assert minima[0]*s < a[1] and minima[1]*s < a[0]

    # Rotate the tied directions simultaneously inside the two task frames.
    basis = [[F(i == j) for j in range(5)] for i in range(5)]
    basis[2][2:4], basis[3][2:4] = [c, s], [-s, c]
    assert all(dot(x, y) == (i == j) for i, x in enumerate(basis)
               for j, y in enumerate(basis))
    contacts = set()
    for left, right in product((0, 1), repeat=2):
        align_first = [1, 0, left, right, 1]
        rows = []
        for e, x, y, first in zip(basis, cosines, sines, align_first):
            for l, r in ((1, x), (0, y)):
                if not first:
                    l, r = r, l
                rows.append(([l*z for z in e], [r*z for z in e]))
        frames = list(zip(*rows))
        u, v = [list(zip(*frame)) for frame in frames]
        assert sum(x != 0 or y != 0 for x, y in zip(u[2], v[2])) == 4
        for i, j in product(range(5), repeat=2):
            assert dot(u[i], u[j]) == dot(v[i], v[j]) == (i == j)
            assert dot(u[i], v[j]) == (i == j)*cosines[i]
        excess = []
        for frame, scales in zip(frames, (a, b)):
            cost = 0
            for row in frame:
                weighted = [x*y for x, y in zip(row, scales)]
                private = [dot(weighted, direction) for direction in basis]
                assert sum(z != 0 for z in private) <= 1
                cost += sum(map(abs, private))
            excess.append(cost-sum(scales))
        count = sum(align_first[:4])
        assert excess == [F(4-count, 5), F(count, 5)+F(3, 800)]
        contacts.add(excess[1])
    print("grouped second excesses", *sorted(contacts))
    print("group test passes at price 1 and fails at", price)


if __name__ == "__main__":
    mixing()
    charge()
    endpoint_prices()
    groups()
