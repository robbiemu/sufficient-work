"""Exact checks of the tagged product construction, including changed assignments."""
from fractions import Fraction as Q
from itertools import product


def transpose(a):
    return tuple(zip(*a, strict=True))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mm(a, b):
    cols = transpose(b)
    return tuple(tuple(dot(row, col) for col in cols) for row in a)


def loss(a, b):
    return sum((x-y)**2 for u, v in zip(a, b, strict=True) for x, y in zip(u, v, strict=True))


def block(a, b):
    return tuple(row + (0,)*len(b[0]) for row in a) + tuple(
        (0,)*len(a[0])+row for row in b)


def tag(i, m=1):
    return tuple(tuple(m*(1 if r < 3 else i)*int(r % 3 == j) for j in range(3)) for r in range(6))


def col(x):
    return transpose((x,))


def invcols(f, g):
    a, c = f
    b, d = g
    s = Q(1, a*d-b*c)
    return ((s*d, -s*b), (-s*c, s*a), (0, 0))


def power(n):
    return 2**(n-1).bit_length()


def source(angles):
    t = len(angles)
    n = 6*t+4
    p, q = power(2*t+1), power(n)
    assert t and len({c for c, s in angles}) == t
    entries, used = [], []
    for c, s in angles:
        assert c*c+s*s == 1 and c > 0 and s > 0
        for sign in (-1, 1):
            used.append(len(entries)+1)
            entries.extend(((0, c, sign*s), (0, s, -sign*c), (1, 0, 0)))
    entries.extend(((1, -1, 0), (0, 0, 1), (0, 0, 1)))
    entries.extend([(1, 0, 0)]*(q-n+1))
    data = [(1, j, f, (1, 1, 0), Q(1, 2*n*(1 if j < n else q-n+1)))
            for j, f in enumerate(entries, 1)]
    data.extend((i, used[(i-2) % len(used)], (1, 0, 0), (0, 1, 0), Q(1, 2*(p-1)))
                for i in range(2, p+1))
    assert len(data) == p+q-1 and sum(r[-1] for r in data) == 1
    assert min(r[-1] for r in data) >= Q(1, 2*q*q)
    assert {r[1] for r in data[q:]} == set(used)
    return n, p, q, used, data


def verify(angles, angle, first, delta):
    n, p, q, used, data = source(angles)
    m = 16*q*q
    t = len(angles)
    x, y = map(Q, angle)
    assert x*x+y*y == 1
    if first:
        plane = ((1, 0, 0), (0, x, y))
        budget = y*y/2
        value = (2*t+2-2*budget)/(2*n)
        mu = 1
    else:
        assert x > y >= 0
        plane = ((x, -y, 0), (0, 0, 1))
        budget = (1+2*x*y)/2
        value = (2*t+1+y*y-2*x*y)/(2*n)
        mu = 1-x*y/(x*x-y*y)
        assert 0 <= mu <= 1
    g = tuple(dot(z, (1, 1, 0)) for z in plane)
    v = {j: tuple(dot(z, f) for z in plane) for i, j, f, _, _ in data if i == 1}
    zero = {j for j in used if not any(v[j])}
    bad = budget in {c*c/2 for c, _ in angles}
    assert len(zero) == int(bad)
    for j in zero:
        v[j] = (0, delta)
    actual = [Q(0), Q(0)]
    predicted = {}
    for i, j, f, b, mass in data:
        X = block(tag(i, m), transpose((f, b)))
        Y1 = block(transpose(tag(j)), col((1, 0)))
        Y2 = col((0, 0, 0, 0, 1))
        U = block(tag(i, m), transpose(plane) if i == 1 else invcols(v[j], g))
        V = block(transpose(tag(j)), col(v[j]))
        W = col((0, 0, 0)+g)
        assert (len(X), len(X[0]), len(Y1), len(Y1[0]), len(Y2), len(Y2[0])) == (9, 5, 5, 7, 5, 1)
        for key, word in ((("x", i), U), (("v", j), V), (("w", 1), W)):
            assert predicted.setdefault(key, word) == word
        for k, (orig, code) in enumerate(((Y1, V), (Y2, W))):
            err = loss(mm(X, orig), mm(U, code))
            if i > 1:
                assert not err
            actual[k] += mass*err
    assert len(predicted) == p+q+1
    assert actual == [value+bad*delta*delta/(2*n), budget]
    # Verify the full supporting inequality by testing the 2-by-2 principal block
    # and the remaining diagonal after subtracting the proposed eigenvalue.
    lam = 2*n*value+2*mu*budget
    a, c, d = 2*t+2+mu-lam, 2*t+1+mu-lam, 2*t+2-lam
    assert min(a, c, d) >= 0 and a*c >= (mu-1)**2 and d*(a*c-(mu-1)**2) == 0
    return bad, value, tuple(actual)


def study():
    sets = [((Q(3, 5), Q(4, 5)),), ((Q(4, 5), Q(3, 5)),)]
    sets += [sets[0]+sets[1], sets[0]+sets[1]+((Q(5, 13), Q(12, 13)),)]
    total = missing = splits = collision = 0
    for angles in sets:
        n, p, q, _, data = source(angles)
        assert p <= q and 2*q*q+2 < 4*q*q
        surviving = []
        for a in range(1, p*q+1):
            for d in range(1, p*q//a+1):
                for e in range(1, p*q//(a*d)+1):
                    splits += 1
                    if a >= p and d >= q:
                        surviving.append((a, d, e))
        assert surviving == [(p, q, 1)]
        for r in (p, q):
            for i, j in product(range(1, r+1), repeat=2):
                if i != j:
                    assert (16*q*q*(i-j))**2 > (i*i+j*j+2)*8*q*q
                    collision += 1
        for c, s in [(Q(1), Q(0)), (Q(0), Q(1)), *angles]:
            for sign, den in product((-1, 1), (2, 11)):
                bad, _, _ = verify(angles, (s, sign*c), True, Q(1, den))
                total += 1
                missing += int(bad)
        for z in (0, Q(1, 10), Q(1, 5), Q(1, 4)):
            verify(angles, (Q(1-z*z, 1+z*z), Q(2*z, 1+z*z)), False, Q(1, 7))
            total += 1
    print("allocations", splits, "ordered tag tests", collision)
    print("full rational product schedules", total, "at missing budgets", missing)
    for angles in sets[:2]:
        v = verify(angles, (Q(4, 5), Q(3, 5)), True, Q(1, 10))
        print("t=1 budget 9/50 hole", v[0], "infimum", v[1], "attaining or perturbed", *v[2])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    study()
