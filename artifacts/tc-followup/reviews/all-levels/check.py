"""Independent rational checks of the matching, local cases, variance and costs."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import isqrt


EPS = Q(1, 500)
B = 1 + EPS
X, Y = Q(4, 5), Q(3, 5)


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def lower_root(x):
    scale = 10**15
    k = isqrt(x.numerator * scale**2 // x.denominator)
    assert k*k <= x * scale**2 < (k+1)**2
    return Q(k, scale)


def strict_mask():
    v, z, r = (X, Y), (Y, -X), (X, Y)
    u = [Y*a+X*b for a, b in zip(v, z)]
    assert sum(t*t for t in u) == 1 and sum(a*b for a, b in zip(u, v)) == Y
    g = [(a+b)*t for a, b in zip(v, z) for t in r]
    assert g[0] > 1 > max(map(abs, g[1:]))
    assert v[0]*r[0] < v[0] and z[0]*r[0] < z[0]
    assert g[0]-1 == Q(3, 25) < sum(v)-1 == Q(2, 5)
    print("strict mask bound", g[0]-1, sum(v)-1)


def tilted_pivot():
    # One active plane at B with one private null direction on each side.
    # An isolated second plane at b=1 supplies the normalization.
    beta, sigma = 1+EPS*X*X, EPS*X*Y
    c, s = Q(12, 13), Q(5, 13)
    loss = (B-beta)*(c+s-1)
    assert loss == Q(9, 40625) == (B-beta)*((c+s-1)/c)*c
    print("isolated pivot shortfall without correction", loss)
    r, k = circle(Q(1, 128))
    cases = [Q(32, 99), Q(1, 3), Q(34, 99), Q(1, 10000), Q(9999, 10000)]
    counts = [0, 0, 0, 0]
    for angle in cases:
        c, s = circle(angle)
        d, e = circle(Q(-1 if angle < Q(1, 100) else 1, 14))
        # u=(d,-e), v=(v0,v1), z=(v1,-v0), first private axis (r,k).
        v0, v1 = c*d+s*e, s*d-c*e
        g = (v0+v1)*r
        assert v0*v0+v1*v1 == 1 and v0 > 0 and v1 > 0 and g > 1
        w = c+s-1
        scale = 1 if c <= X else w/c
        for q in [Q(-1, 100), Q(0), Q(1, 20), Q(19, 200), Q(1, 10), Q(1, 5)]:
            pivot = beta/(1-q)
            a = pivot/(d*r)
            x, y = -a*e*r, a*d*k
            tails = (3*(abs(x)-x*(v1-v0)*r)+2*(abs(y)-y*(v0+v1)*k))/5
            active = (3*abs(x)+2*abs(y))/5 < pivot-beta
            assert active == (q >= Q(19, 200))
            correction = max(0, min(B, pivot)-beta)*scale*r*v0 if active else 0
            reserve = sigma*max(0, v0*scale*r-Q(43, 50)) if active else 0
            credit = max(0, a-B)*w*r*r
            assert (pivot-beta)*(g-1) < credit+tails+correction-reserve
            row_gap = B*(v0+v1)*(X+Y-1)
            excess = row_gap+B*(v0+v1-1)
            assert beta*(g-1)+correction-reserve < excess-Q(431, 10000)*row_gap
            counts[0 if not active else 1 if q < Q(1, 10) else 2] += 1
            counts[3] += int(reserve > 0)
    assert counts == [15, 5, 10, 6]
    print("inactive, near, distant and positive reserves", *counts)


def duplicate_rows():
    # V and Z are rows of the two left frames. The selected column is shared.
    v = [(Q(i, 3), Q(j, 3)) for i, j in [(2, 0), (1, 0), (2, 0), (0, 3)]]
    z = [(Q(i, 3), Q(j, 3)) for i, j in [(1, -2), (2, 2), (-2, 1), (0, 0)]]
    rows = [a+b for a, b in zip(v, z)]
    for i, j in product(range(4), repeat=2):
        assert sum(t[i]*t[j] for t in rows) == (i == j)
    r = [(X, -Y), (Y, X)]
    g = [[sum((p+q)*h for p, q, h in zip(a, b, col)) for col in r]
         for a, b in zip(v, z)]
    m = [[3*sum((Y*p+X*q)*h for p, q, h in zip(a, b, col)) for col in r]
         for a, b in zip(v, z)]
    assert [(i, j) for i in range(4) for j in range(2) if abs(g[i][j]) > 1] == [(0, 0), (1, 1)]
    assert g[0][0]+g[1][1]-2 == Q(1, 3)
    for j in range(2):
        column_squared = sum(t[j]**2 for t in m)-m[j][j]**2
        remaining = 5*(m[j][j]-B)-2*abs(m[j][1-j])
        assert remaining > 0 and 9*column_squared < remaining**2
    # Taking absolute sums before deciding activity changes the first decision.
    first_sum = sum(abs(t[0]) for t in m[1:])
    assert (3*first_sum+2*abs(m[0][1]))/5 == Q(41, 25) > m[0][0]-1
    gap_upper = 1-lower_root(Q(5, 9))
    for p, q in [(Q(1), Q(0)), (X, Y), circle(Q(1, 100))]:
        assert p > q >= 0
        beta = 1+EPS*p*p
        charge = sum(beta*(g[j][j]-1)+(B-beta)*r[j][0]*v[j][0] for j in range(2))
        row_gap = (5*B/3+1)*(p+q-1)
        excess = row_gap+2*B/3
        assert charge < excess-Q(431, 10000)*row_gap-(1-2*EPS)*gap_upper
    print("two active rows select one column, three private frames")


def variance():
    # N=I+epsilon vv^T for v=(4,3)/5, so H=N and the polar factor is I.
    sigma = 2*EPS*X*Y
    upper = 2+EPS+sigma-sum(lower_root(1+(B*B-1)*z*z) for z in (X, Y))
    lower = upper-Q(2, 10**15)
    assert 0 < Q(2501, 2500)*upper < sigma < Q(2001, 2000)*lower
    print("sum of deviations over row slack strictly between 1.0004 and 1.0005")


def gap_sum(z):
    return max(sum((v-u)/abs(v+u-2*t) for u, v in zip(z, z[1:])) for t in z)


def earlier_test(b):
    levels = sorted({x*x for x in b})
    assert Q(91, 25) < gap_sum(levels) < Q(3641, 1000)
    z = [levels[i] for i in (0, 1, 4, 10)]
    assert gap_sum(z) < 3
    survival = [(1, 0), (Q(16, 17), Q(4, 17)), (X, Q(2, 5)), (Q(1, 2), Q(1, 2)),
                (Q(1, 5), Q(2, 5)), (Q(1, 17), Q(4, 17)), (0, 0)]
    assert all(p*(1-p) == h*h for p, h in survival)
    count = 0
    for values in combinations_with_replacement(survival, 3):
        tails = [1]+[p for p, _ in values]+[0]
        weights = [a-b for a, b in zip(tails, tails[1:])]
        mean = sum(w*t for w, t in zip(weights, z))
        var = sum(w*(t-mean)**2 for w, t in zip(weights, z))
        integral = sum((v-u)*h for u, v, (_, h) in zip(z, z[1:], values))
        assert integral**2 <= gap_sum(z)*var
        count += 1
    print("four-level survival laws", count, "and eleven-level gap sum above 3.64")


def mode(a, b, angles, mask):
    # The lifted weight is a partial identity. Its two kernel rows disappear.
    tasks = [[], []]
    for x, y, (c, s), pay_second in zip(a, b, angles, mask, strict=True):
        tasks[0].extend((x, 0) if pay_second else (x*c, -x*s))
        tasks[1].extend((y*c, y*s) if pay_second else (y, 0))
    active = tasks[0]+tasks[1]
    fields = active+[Q(17, 32), Q(-29, 32)]
    cuts = sorted({0, 1, *map(abs, fields)})
    assert cuts[-1] == 1
    means = [0]*len(fields)
    errors = [0, 0]
    for l, h in zip(cuts, cuts[1:]):
        for i, y in enumerate(fields):
            decoded = (1 if y > 0 else -1) if abs(y) >= h else 0
            means[i] += (h-l)*decoded
            if i < len(active):
                errors[i//len(tasks[0])] += (h-l)*(y-decoded)**2
    assert means == fields
    return tuple(err-sum(x-x*x for x in scales) for err, scales in zip(errors[::-1], [b, a]))


def contacts():
    b = [Q(10000+2*i+i%2, 20000) for i in range(11)]
    b.append(b[5])
    a = [Q(1), Q(3, 4), Q(2, 3), Q(11, 20), b[4], b[5],
         Q(1, 2), Q(2, 5), Q(3, 10), Q(1, 5), Q(1, 10), b[5]]
    angles = [(X, Y), (Y, X), (Q(7, 25), Q(24, 25)), (Q(12, 13), Q(5, 13))]*3
    angles[-1] = angles[5]
    assert max(b)/min(b) == B and all(c*c+s*s == 1 for c, s in angles)
    earlier_test(b)
    w = [c+s-1 for c, s in angles]
    support = sum(min(x, y)*t for x, y, t in zip(a, b, w))
    hits = []
    for mask in product((0, 1), repeat=len(a)):
        point = (sum(y*t*m for y, t, m in zip(b, w, mask)),
                 sum(x*t*(1-m) for x, t, m in zip(a, w, mask)))
        assert sum(point) >= support
        if sum(point) == support:
            assert point == mode(a, b, angles, mask)
            hits.append(point)
    points = sorted(set(hits))
    assert (len(hits), len(points)) == (8, 6)
    mid = tuple((x+y)/2 for x, y in zip(points[0], points[-1]))
    assert mid not in points
    left, right = points[1], points[3]
    assert left[0] == points[0][0]+b[4]*w[4] and right[0] == left[0]+b[5]*w[5]
    p = (mid[0]-left[0])/(right[0]-left[0])
    assert 0 < p < 1 and mid[1] == (1-p)*left[1]+p*right[1]
    assert 2*27*(26+12+13)+1 == 2755
    print("4096 assignments, 8 minima, 6 costs, midpoint", *mid, "mixing probability", p)


if __name__ == "__main__":
    strict_mask()
    tilted_pivot()
    duplicate_rows()
    variance()
    contacts()
