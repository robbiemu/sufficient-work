"""Rational certificates for the scale and fold test in README.md."""
from fractions import Fraction as F
from itertools import combinations, product


def pair_margin(a, b, wa, wb, L):
    """Polynomial after clearing a strictly positive factor on the interior."""
    assert a > 1 and 0 <= b < a
    head = (L-1)*(a-b) + wa*(L+b)
    if b >= 1:
        return head - wb*(a+L)
    return head*(L-b) - wb*b*(L-1)*(a+L)


def certify(a, b, wa, wb):
    """Return (supports slope, strict for interior mixtures). Inputs rational."""
    poly = lambda x: pair_margin(a, b, wa, wb, x)
    lo, hi = max(F(1), b), a
    values = [poly(lo), poly(hi)]
    c = poly(F(0))
    A = (poly(F(1)) + poly(F(-1))-2*c)/2
    B = (poly(F(1)) - poly(F(-1)))/2
    if A > 0 and lo < -B/(2*A) < hi:
        values.append(poly(-B/(2*A)))
    ok = min(values) >= 0
    return ok, ok and not (A == B == c == 0 or (len(values) == 3 and values[2] == 0))


def test(scales, folds):
    """Check every pair, including the zero that covers unused private mass."""
    checks = []
    pairs = [*zip(scales, folds, strict=True), (F(0), F(0))]
    for (a, wa), (b, wb) in product(pairs, repeat=2):
        if a > 1 and b < a:
            checks.append(certify(a, b, wa, wb))
    return all(t[0] for t in checks), all(t[1] for t in checks), len(checks)


def switch(a, b, folds, price):
    """Use either valid orientation, trying the larger priced minimum as P."""
    v = [price*x for x in b]
    if min(v) >= min(a):
        m, n = a, v
    else:
        m, n = v, a
    assert all(min(x, y) == min(x, min(n)) for x, y in zip(m, n))
    return test([x/min(n) for x in m], folds)


def vertices(a, b, w):
    k = len(a)
    assert len(b) == len(w) == k
    assert all(x > 0 for x in a+b+w)
    assert all(x == min(a) or y == min(b) for x, y in zip(a, b))
    ratios = [x/y for x, y in zip(a, b)]
    prices = sorted(set(ratios), reverse=True)
    x, y = F(0), sum(u*t for u, t in zip(a, w))
    points = [(x, y)]
    contacts = set()
    for price in prices:
        ok, exact, count = switch(a, b, w, price)
        assert ok and exact
        fixed = [i for i, z in enumerate(ratios) if z > price]
        group = [i for i, z in enumerate(ratios) if z == price]
        print("price", price, "checks", count, "switching", *group)
        for d in range(len(group)+1):
            for subset in combinations(group, d):
                idx = set(fixed) | set(subset)
                contacts.add((sum((b[i]*w[i] for i in idx), F(0)),
                              sum((a[i]*w[i] for i in range(k) if i not in idx), F(0))))
        x += sum(b[i]*w[i] for i in group)
        y -= sum(a[i]*w[i] for i in group)
        points.append((x, y))
        support = sum(min(a[i], price*b[i])*w[i] for i in range(k))
        assert x*price + y == support
        assignments = []
        for mask in product((0, 1), repeat=k):
            j = sum((b[i]*w[i] for i in range(k) if mask[i]), F(0))
            h = sum((a[i]*w[i] for i in range(k) if not mask[i]), F(0))
            assert j*price+h >= support
            if j*price+h == support:
                assignments.append((j, h))
        assert set(assignments) == {(j, h) for j, h in contacts if j*price+h == support}
    assert y == 0 and set(points) <= contacts
    return points, contacts


def examples():
    half = [F(1), F(1), F(4, 5), F(3, 5)]
    a = half+[F(1, 5)]*4
    b = a[::-1]
    cos = [F(3, 5), F(4, 5), F(12, 13), F(7, 25)]
    sin = [F(4, 5), F(3, 5), F(5, 13), F(24, 25)]
    assert all(c*c+s*s == 1 for c, s in zip(cos, sin))
    w = [c+s-1 for c, s in zip(cos+sin[::-1], sin+cos[::-1])]
    assert all(0 < x <= 1 for x in a+b)
    points, contacts = vertices(a, b, w)
    assert len(contacts) == 9
    print("floors", *[sum(x-x*x for x in seq) for seq in (a, b)])
    for x, y in points:
        print("vertex", x, y)
    mix = tuple((3*s+t)/4 for s, t in zip(*points[:2]))
    assert mix not in contacts and mix == (F(1, 25), points[0][1]-F(1, 5))
    print("contacts", len(contacts), "first quarter", *mix)
    boundary = F(61, 39)
    for alpha in (boundary, boundary+F(1, 1000)):
        A = [alpha, F(1), F(1, 4)]
        W = [F(4, 13), F(6, 25), F(2, 5)]
        result = test(A, W)
        assert result[:2] == (alpha == boundary,)*2
        L = F(10001, 10000)
        h = (L*L-1)/(alpha*alpha-1)
        gap = (L-1)*(L-h*alpha-1+h) + h*W[0]*(alpha-L)+(1-h)*W[1]*(1-L)
        assert gap*(alpha*alpha-1) == (alpha-L)*(L-1)*pair_margin(alpha, F(1), *W[:2], L)
        assert (gap < 0) == (alpha > boundary)
        print("ratio", alpha, "test", result[0], "test margin", gap)


def algebra():
    angular = [F(6, 25), F(4, 13), F(2, 5)]
    total = 0
    for i, j in combinations(range(16), 2):
        a, b = F(j, 5), F(i, 5)
        if a <= 1:
            continue
        for wa, wb in product(angular, repeat=2):
            ok, strict = certify(a, b, wa, wb)
            sufficient = (1+b)**2 <= 2 or 2*b*wa >= (a+b)*wb
            assert not sufficient or strict
            for l in range(1, 10):
                L = (a*l+max(F(1), b)*(10-l))/10
                z = (L*L-b*b)/(a*a-b*b)
                val = (L-1)*(L-z*a-(1-z)*b) + z*wa*(a-L)+(1-z)*wb*(b-L*min(1, b))
                assert val*(a*a-b*b)*(1 if b >= 1 else L-b) == (
                    (a-L)*(L-b)*pair_margin(a, b, wa, wb, L))
                assert (not ok or val >= 0) and (not strict or val > 0)
                total += 1
    print("interior scalar controls", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    algebra()
    examples()
