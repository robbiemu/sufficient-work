"""Independent small rational tests of the flag and budget formulas."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def angle(d):
    return Q(d*d - 1, d*d + 1), Q(2*d, d*d + 1)


def minus(p, x):
    c, s = p
    u, v = x
    return c*u + s*v, s*u - c*v


def f(p):
    c, s = p
    assert c*c + s*s == 1 and c >= s >= 0
    return c + s - 1


def diag(a):
    return [[x if i == j else Q(0) for j in range(len(a))] for i, x in enumerate(a)]


def mul(a, b):
    assert len(a[0]) == len(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def rotate(n, turns):
    u = diag([Q(1)] * n)
    for i, j, (c, s) in turns:
        assert c*c + s*s == 1
        u[i], u[j] = mul([[c, -s], [s, c]], [u[i], u[j]])
    return u


def upper(x):
    n, d = x.numerator, x.denominator
    k = isqrt(n*d)
    if k*k == n*d:
        return Q(k, d)
    return Q(1 + isqrt((n << 512) // d), 1 << 256)


def gaps(s):
    t = sorted(set(s) | {Q(0)})
    return [b-a for a, b in zip(t, t[1:])]


def tau(s):
    return min(s) / (10000 * max(s) * sum(1/x for x in gaps(s)))


def flags(m, n, s, left, right, exact=False):
    r = len(s)
    u = [row[:r] for row in reversed(rotate(m, left))]
    v = [row[:r] for row in rotate(n, right)]
    v[0] = [-x for x in v[0]]
    a = mul(mul(u, diag(s)), list(zip(*v)))
    entries = sorted((-abs(a[i][j]), i, j) for i in range(m) for j in range(n))

    def match(rows, cols):
        for neg, i, j in entries:
            if neg < 0 and i in rows and j in cols:
                rows.remove(i)
                cols.remove(j)
                yield i, j

    pivots = list(match(set(range(m)), set(range(n))))[:r]
    assert len(pivots) == r
    used, active = map(set, zip(*pivots))
    keep = pivots + list(match(set(range(m)) - used, active))
    total = sum(-x for x, i, j in entries)
    lost = total - sum(abs(a[i][j]) for i, j in keep)
    e = total - sum(s)
    assert 0 < e <= tau(s)
    charge = Q(0)
    for k, (x, y) in enumerate(zip(s, s[1:] + [0]), 1):
        if x > y:
            for row in u:
                z = sum(t*t for t in row[:k])
                charge += (x-y)*(upper(z) + upper(1-z) - 1)/2
    # 0.707 < 1/sqrt(2), so this tests slightly more than eta/2.
    assert e - charge >= Q(293, 2000)*s[-1]*lost/s[0]
    assert (lost == 0) == (charge == e) == exact


def lift(a, b, p, shares):
    # A has one kernel direction. The second ordinary angle is complemented.
    scales = list(map(Q, range(2, 8)))
    weight = diag(scales + [0])
    turns = []
    for i, (t, x) in enumerate(zip(p, shares)):
        c, s = minus(t, x)
        turns.append((2*i, 2*i+1, (c, s if i == 1 else -s)))
    l = rotate(7, turns)
    g = mul(diag([1/t for t in scales] + [10]), list(zip(*l)))
    inv = mul(l, diag(scales + [Q(1, 10)]))
    assert mul(g, inv) == diag([1]*7)
    w = mul(mul(l, weight), g)
    assert w == diag([1]*6 + [0])
    losses = []
    for spec, width in [(a, 3), (b, 5)]:
        raw = [[Q(0)] * width for _ in scales]
        raw.append([j+2 for j in range(width)])
        for i, amplitude in enumerate(spec):
            direction = (1, 0) if width == 3 else p[i][::-1] if i == 1 else p[i]
            for j, t in enumerate(direction, 2*i):
                raw[j][i] = amplitude*t/scales[j]
        v = mul(inv, raw)
        target = mul(l, mul(weight, raw))
        assert max(abs(x) for row in v for x in row) <= 1
        assert mul(w, v) == target
        loss = sum(abs(x) - x*x for row in target for x in row)
        losses.append(loss - sum(t - t*t for t in spec))
    return losses


def compare(p, z, required, strict=False):
    # Compare f(p - inverse_f(z)) against a rational by squaring.
    c, s = p
    assert 0 < z < f(p)
    rhs = 1 + required - s*(1 + z)
    diff = c*c*(2 - (1 + z)**2) - rhs*rhs
    assert rhs < 0 or diff > 0 or (not strict and diff == 0)


def budgets(tiny):
    a = [Q(1), Q(3, 5), Q(4, 5)]
    b = [Q(2, 3), Q(1, 2), Q(1)]
    d = 1 << 43
    p = [angle(d << i) for i in range(3)]
    zero = (Q(1), Q(0))
    costs = list(map(f, p))
    ratios = [x/y for x, y in zip(a, b)]
    assert ratios[0] > ratios[1] > ratios[2]
    checked = 0
    for i in range(3):
        u, v = [x/a[i] for x in a], [y/b[i] for y in b]
        g = min(gaps(u) + gaps(v))
        gamma = min([Q(1)] + [abs(u[j]-v[j]) for j in range(3) if j != i])
        assert Q(2, d) <= min(u+v)*gamma*g/(2**20*9*max(u+v)**3)
        assert sum(x*y for x, y in zip(a, costs)) <= tau(a)
        assert sum(x*y for x, y in zip(b, costs)) <= tau(b)
        for x in (zero, tiny, minus(p[i], tiny), p[i]):
            shares = p[:i] + [x] + [zero]*(2-i)
            first, budget = lift(a, b, p, shares)
            y = minus(p[i], x)
            assert first == sum(a[j]*costs[j] for j in range(i+1, 3)) + a[i]*f(y)
            assert budget == sum(b[j]*costs[j] for j in range(i)) + b[i]*f(x)
            price = sum(min(a[j], ratios[i]*b[j])*costs[j] for j in range(3))
            gap = first + ratios[i]*budget - price
            assert gap == a[i]*(f(x) + f(y) - costs[i])
            assert (gap > 0) == (x != zero and x != p[i])
            for bits in product([0, 1], repeat=3):
                cost = sum(a[j]*costs[j] for j in range(3) if not bits[j])
                spent = sum(b[j]*costs[j] for j in range(3) if bits[j])
                if spent <= budget:
                    assert cost >= first
                for j in range(3):
                    z = (budget-spent)/b[j]
                    if not bits[j] and 0 < z < costs[j]:
                        compare(p[j], z, (first-cost)/a[j] + costs[j])
                        checked += 1
    print("12 common lifts, 6 strict chord gaps, feasible interior splits checked", checked)


def ties(t, tiny):
    a = [Q(1), Q(1), Q(1, 2)]
    p = [t, t, tiny]
    whole = sum(x*f(y) for x, y in zip(a, p))
    assert whole <= tau(a)
    for bits in product([0, 1], repeat=3):
        shares = [y if bit else (Q(1), Q(0)) for bit, y in zip(bits, p)]
        first, second = lift(a, a, p, shares)
        assert second == sum(x*f(y) for x, y in zip(a, shares))
        assert first + second == whole
    print("Repeated scales at a common price, 8 whole-plane lifts on the chord")
    assert Q(3, 2)*f(t) <= tau([Q(1), Q(1, 2)])
    compare(t, f(t)/2, f(t)/2, strict=True)
    print("Tied prices, either fixed order loses at one of the two whole-plane budgets")


if __name__ == "__main__":
    t, tiny = angle(1 << 37), angle(1 << 130)
    s = [Q(1), Q(1), Q(1, 2)]
    flags(3, 6, [Q(1), Q(1, 2), Q(1, 4)], [(0, 2, t)], [(1, 5, t)])
    flags(6, 3, s, [(0, 4, t), (1, 4, t), (2, 5, tiny)], [])
    flags(5, 7, [Q(1), 1-Q(1, 2**16)], [(0, 3, t), (1, 3, tiny)], [(1, 6, t)])
    flags(4, 5, [Q(1)], [(0, 2, t), (0, 3, tiny)], [(0, 4, tiny)])
    flags(6, 4, s, [(0, 3, t), (1, 4, tiny), (2, 5, t)], [], exact=True)
    print("5 rectangular flags, 4 positive remainders, 1 exact equality")
    budgets(tiny)
    ties(t, tiny)
