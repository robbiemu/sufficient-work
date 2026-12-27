"""Exact checks of a pivot with zero column tail and a tied price."""

from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def pivot(d, q):
    # U lives on the first two axes. V = (3U + 4U_perp)/5.
    assert d*d + q*q == 1
    u = [(F(4, 5), F(3, 5)), (F(-3, 5), F(4, 5))]
    r = [(3*d/5, 4*d/5), (F(-4, 5), F(3, 5)), (-3*q/5, -4*q/5)]
    a, b = zip(*r, strict=True)
    assert dot(a, a) == dot(b, b) == 1 and dot(a, b) == 0
    m = [[dot((16*x/9, y), row) for row in r] for x, y in u]
    assert m == [[4*d/3, F(-7, 9), -4*q/3], [0, F(4, 3), 0]]
    polar = [[dot(v, row) for row in r] for v in u]
    g = [[k*z/5 for z in row] for k in (7, 1) for row in polar]
    overflow = sum(max(abs(z)-1, 0) for row in g for z in row)
    excess = sum(abs(z) for row in m for z in row) - F(25, 9)
    assert excess + overflow >= F(4, 5) >= overflow
    length, y = m[0][0], m[0][1:]
    assert length > 1 and g[0][0] > 1
    gap = (length-1)*(g[0][0]-1) - F(7, 9)*F(2, 5)*a[0]**2
    assert F(4, 25)*dot(y, y) < (length-1)**2
    # The row length is at least 7/9, with equality for q=0.
    paid = F(2, 5)*(F(7, 9)-dot(y, g[0][1:]))
    assert 0 < gap < paid
    k = [z-b[0]*v/(length+1) for z, v in zip(g[0], b, strict=True)]
    assert dot(k[1:], k[1:]) < (2-polar[0][0])**2
    print("right projection mass", d*d, "gap", gap, "row payment at least", paid)
    return gap, paid


A = (F(1), F(1, 2), F(1, 2), F(1, 2))
B = (F(1, 2), F(1, 2), F(1, 2), F(3, 4))
CS = ((F(3, 5), F(4, 5)), (F(12, 13), F(5, 13)),
      (F(4, 5), F(3, 5)), (F(7, 25), F(24, 25)))


def transmit(mask):
    # Omit zero fields. The partial identity copies eight active fields
    # from four separate columns in each task and drops its kernel row.
    fields = [[], []]
    for take, a, b, (c, s) in zip(mask, A, B, CS, strict=True):
        assert c*c + s*s == 1
        axes = ((1, 0), (0, 1)) if take else ((c, s), (-s, c))
        for row in axes:
            fields[0].append(2*dot(row, (a/2, 0)))
            fields[1].append(2*dot(row, (b*c/2, b*s/2)))
    fields[0].extend([F(17, 37)]*4)
    fields[1].extend([F(-37, 37)]*5)
    cuts = sorted({0, 1, *(abs(x) for block in fields for x in block)})
    assert cuts[-1] == 1
    losses = [0, 0]
    for t, block in enumerate(fields):
        for j, x in enumerate(block):
            mean = 0
            for lo, hi in zip(cuts[:-1], cuts[1:], strict=True):
                z = int(x >= hi) - int(x <= -hi)
                mean += (hi-lo)*z
                if j < 8:
                    losses[t] += (hi-lo)*(z-x)**2
            assert mean == x
    return losses[1] - sum(B) + dot(B, B), losses[0] - sum(A) + dot(A, A)


def prices():
    points = {mask: transmit(mask) for mask in product((0, 1), repeat=4)}
    for price in (0, F(1, 2), F(2, 3), F(3, 4), 1, F(3, 2), 2, 3):
        target = sum(min(a, price*b)*(c+s-1)
                     for a, b, (c, s) in zip(A, B, CS, strict=True))
        for mask, (x, y) in points.items():
            hit = all(a == price*b or take == (a > price*b)
                      for take, a, b in zip(mask, A, B, strict=True))
            assert y + price*x >= target and (y + price*x == target) == hit
    contacts = sorted(p for mask, p in points.items() if mask[0] and not mask[3])
    assert [65*x for x, _ in contacts] == [13, 23, 26, 36]
    mid = tuple((x+y)/2 for x, y in zip(contacts[0], contacts[-1], strict=True))
    assert mid == (F(49, 130), F(193, 650)) and mid not in points.values()
    print("price one, second excesses", *(x for x, _ in contacts))
    print("face midpoint", *mid)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert pivot(F(1), F(0)) == (F(1, 375), F(1064, 5625))
    assert pivot(F(575, 577), F(48, 577))[0] == F(1601, 4993935)
    prices()
