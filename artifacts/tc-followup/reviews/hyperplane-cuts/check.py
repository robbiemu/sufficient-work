"""Independent tests for one extra row. All comparisons are exact."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import ceil, floor, isqrt


def common_draw():
    # Each tuple gives a state mass in 119ths and three conditional laws.
    # The integer multiplicities in each law are normalized separately.
    x = (Q(7, 17), -Q(1, 7))
    columns = ((Q(17, 52), Q(49, 52)), (Q(17, 28), -Q(1, 4)),
               (Q(17, 119), Q(56, 119)))
    zero = ((1, 0, 0),)
    states = {
        (0, 0): (68, ((1243, 1, 1), (2040, 0, 1), (253, 0, 0)),
                 ((9, 1, 0), (7, 0, -1)), ((4, 1, 1), (13, 1, 0), (51, 0, 1))),
        (0, -1): (2, zero, zero, ((1, 0, 1), (1, 0, 0))),
        (1, 0): (34, ((1, 0, 1),), ((1, 1, 0),), zero),
        (1, -1): (15, ((1, 1, 1),), zero, zero),
    }
    t = sum(a*a/(1-a*a) for a in x)
    assert (1 - Q(states[0, 0][0], 119))**2 == t/(1+t)

    def fields(u, vs):
        values = list(u)
        for a, b in vs:
            values.extend((a, b, u[0]*a + u[1]*b))
        return values

    targets = fields(x, columns)
    draws = []
    for u, (count, *laws) in states.items():
        weight = Q(count, 119)
        for law in laws:
            weight /= sum(n for n, _, _ in law)
        for outcome in product(*laws):
            p = weight
            for n, _, _ in outcome:
                p *= n
            draws.append((p, fields(u, [v[1:] for v in outcome])))
    assert all(p > 0 for p, _ in draws) and sum(p for p, _ in draws) == 1
    for j, t in enumerate(targets):
        assert all(row[j] in (floor(t), ceil(t)) for _, row in draws)
        assert sum(p*row[j] for p, row in draws) == t
    print("common draw, atoms", len(draws), "signed product means", *targets[4::3])
    for task in (slice(2, 5), slice(5, 11)):
        norm = sum(v*v for v in targets[task])
        assert norm <= 1
        loss = sum(p*sum((r-v)**2 for r, v in zip(row[task], targets[task], strict=True))
                   for p, row in draws)
        assert loss == sum(abs(v) for v in targets[task]) - norm
        print("task squared norm", norm, "loss", loss)


@cache
def support(c, left, right, sign):
    # In each state list every admissible pair of signed decoded entries
    # together with its product. Test directions include every comparison ray.
    states = []
    for (i, j), n in zip(product((0, 1), repeat=2), (53+c, 17-c, 49-c, c), strict=True):
        outcomes = [(a, b, i*a-j*b) for a, b in product((0, left), (0, right))
                    if i*a-j*b in (0, sign)]
        states.append((n, outcomes))
    directions = []
    for u, v, w in product(range(-2, 3), repeat=3):
        h = sum(n*max(u*a + v*b + w*s for a, b, s in outcomes)
                for n, outcomes in states)
        directions.append((u, v, w, h))
    return directions


def cuts(c, p, q, d):
    # Test (4) in both directions. Use masses in units of 1/(119d).
    s = 49*p - 17*q
    z = (119*abs(p), 119*abs(q), abs(s))
    a = (49*d, 17*d, 119*d)
    lo = [max(0, u+v-119*d) for u, v in zip(z, a)]
    hi = [min(u, v) for u, v in zip(z, a)]
    sides = (p >= 0, q <= 0, s < 0)
    states = ((53+c, 4), (17-c, 6), (49-c, 5), (c, 7))
    for side in (True, False):
        P = sum(1 << i for i in range(3) if sides[i] == side)
        for mask in range(8):
            A, B = mask & P, mask & ~P
            lhs = sum(lo[i] for i in range(3) if A >> i & 1)
            lhs -= sum(hi[i] for i in range(3) if not ((P | B) >> i & 1))
            rhs = d*sum(n*min((A & w).bit_count(), (B & w).bit_count())
                        for n, w in states)
            if lhs > rhs:
                return False
    return True


def grid():
    def sign(a):
        return (a > 0) - (a < 0)

    # c is the both-active count out of 119. Include the two Fréchet limits.
    tests = [(i, j, 16) for i, j in product(range(-16, 17), repeat=2)]
    tests += [(17, 49, 52), (17, 49, 49)]
    for c in (0, 7, 15, 17):
        counts = [0, 0]
        failures = [0, 0]
        for p, q, d in tests:
            s = 49*p - 17*q
            outside = 119**2*(p*p + q*q) + s*s > (119*d)**2
            dirs = support(c, sign(p), sign(q), sign(s))
            feasible = all(119*(u*p + v*q) + w*s <= d*h for u, v, w, h in dirs)
            assert feasible == cuts(c, p, q, d)
            counts[outside] += 1
            failures[outside] += not feasible
        print("both-active", c, "/119, failures inside/outside", failures, "of", counts)
        assert c != 15 or failures[0] == 0
    assert not cuts(7, 17, 49, 52) and cuts(15, 17, 49, 52)
    assert not cuts(15, 17, 49, 49) and cuts(17, 17, 49, 49)


def radical_checks():
    # Invert the CDF of the active subset with directed rounding.
    a = [Q(1, 9), Q(1, 2), Q(1, 2), Q(3, 5), Q(4, 5), Q(99, 100)]
    size = 1 << len(a)
    scale = 1 << 128
    low, high = [], []
    for mask in range(size):
        t = sum((x*x/(1-x*x) for i, x in enumerate(a) if not (mask >> i & 1)), Q(0))
        r = scale**2*t/(1+t)
        b = isqrt(floor(r))
        low.append(scale - b - (b*b != r))
        high.append(scale - b)
    for i in range(len(a)):
        for w in range(size):
            if w >> i & 1:
                v = w ^ (1 << i)
                low[w] -= high[v]
                high[w] -= low[v]
    assert min(low) > 0 and sum(low) <= scale <= sum(high)
    a += [Q(1), Q(0)]
    states = [(w | size, p) for w, p in enumerate(low)]
    branches = [0]*4
    for labels in product(range(3), repeat=len(a)):
        A, B = [sum(1 << i for i, k in enumerate(labels) if k == j) for j in (1, 2)]
        m = A.bit_count()
        if not m:
            continue
        centers = [x for i, x in enumerate(a) if A >> i & 1]
        R = sum((x*x for i, x in enumerate(a) if B >> i & 1), Q(0))
        if m == 1:
            x = centers[0]
            branches[int(x*x+R < x)] += 1
            lam = min(1, x/(x*x+R)) if x else 0
        else:
            branches[2 + int((m-1)*R >= m)] += 1
            lam = m/(m+R)
        rhs = m - sum(centers) + Q(sum(p*min((w & A).bit_count(), (w & B).bit_count())
                                      for w, p in states), scale)
        assert rhs*rhs >= sum((1-lam*x)**2 for x in centers) + lam**2*R
    print("positive states", len(low), "certified cuts by branch", branches)


if __name__ == "__main__":
    common_draw()
    grid()
    radical_checks()
