"""Small independent rational checks for the shared Gaussian product region."""

from fractions import Fraction as F
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def matrix_checks():
    # Rank-one captured covariance on the entire vector has off-block terms.
    def average(rows):
        n, k = len(rows), len(rows[0])
        out = [[sum(r[i]*r[j] for r in rows) / n for j in range(k)]
               for i in range(k)]
        full = 1 - sum(x*x for r in rows for x in r)
        assert 0 < full < 1 and k in (1, 2)
        det = 1 - out[0][0]
        if k == 2:
            det = det*(1-out[1][1]) - out[0][1]**2
        assert full < det**n
        return out

    def vectors(*rows):
        return [[F(x, 10) for x in r] for r in rows]

    g = vectors((3, -1), (2, 4))
    a = average(g)
    for matrix, cols in [
        (((3,), (-1,)), vectors((3,), (-1,), (4,))),
        (((1, 2), (-3, 5)), vectors((1, 2), (3, -2))),
    ]:
        b = average(cols)
        pairs = tuple(product(range(2), range(len(b))))
        value = sum(sum(x[i]*matrix[i][j]*y[j] for i, j in pairs)**2
                    for x in g for y in cols) / (len(g)*len(cols))
        trace = sum(a[i][k]*matrix[k][j]*b[j][l]*matrix[i][l]
                    for i, j in pairs for k, l in pairs)
        assert value == trace
        print(f"Block averaging at {len(g)} rows and {len(cols)} columns gives {value}")


@cache
def log_interval(z):
    """Use -log(1-t) with t at most 1/2 after scaling by powers of two."""
    z = F(z)
    assert z > 0
    if z < 1:
        lo, hi = log_interval(1/z)
        return -hi, -lo
    if z > 2:
        lo, hi = log_interval(z/2)
        a, b = log_interval(2)
        return lo+a, hi+b
    t = 1 - 1/z
    lo = sum(t**k/k for k in range(1, 65))
    return lo, lo + t**65/(65*(1-t))


def ordinary_checks():
    # Compare separately enclosed Lagrangian heights, before cancellation.
    def height(a, b):
        p = F(1, 4) - a/3
        w = F(27, 2) - 20*a
        assert w > 0 and p > 0
        active = [(weight, t) for weight, t in [(1, a), (w, F(4, 5))] if b > t]
        assert (1-b)*sum(weight*(1-t/b) for weight, t in active) == p
        assert sum(weight*(b*b-t) for weight, t in active) > 0
        gain = sum(weight*(b-t) for weight, t in active)
        charges = [(p, 1/(1-b))] + [(weight*t, b/t) for weight, t in active]
        return tuple(gain - sum(cost*log_interval(z)[i] for cost, z in charges)
                     for i in (1, 0))

    for v, sign, bound in [('0.14', 1, 60), ('0.15', -1, 16),
                           ('0.1478892165', 1, 0), ('0.1478892175', -1, 0)]:
        a = F(v)
        first, second = height(a, F(3, 4)), height(a, F(9, 10))
        assert first[0] > 0 and second[0] > 0
        if sign < 0:
            first, second = second, first
        assert first[0] - second[1] > F(bound, 10**6)
        assert (F(3, 4) + F(9, 10))/2 - a == F(33, 40)-a
        assert (F(9, 10) - F(4, 5))/2 == F(1, 20)
    print("Two stationary maxima exchange order inside (0.1478892165, 0.1478892175)")

    # q = 2^(-1/tau). The derivative changes sign at
    # 1-q^2 = (q+3q^2)log(1/q) for rates (1, 1/2).
    assert 2*log_interval(4)[1] < 3
    assert log_interval(4)[0]/3 + log_interval(2)[0] > 1
    left, right = F(1, 4), F(1, 2)
    assert (left+3*left**2)*log_interval(1/left)[1] < 1-left**2
    assert (right+3*right**2)*log_interval(1/right)[0] > 1-right**2
    for _ in range(40):
        q = (left+right)/2
        lo, hi = log_interval(1/q)
        if (q+3*q*q)*hi < 1-q*q:
            left = q
        else:
            assert (q+3*q*q)*lo > 1-q*q
            right = q
    t_lo = log_interval(2)[0]/log_interval(1/left)[1]
    t_hi = log_interval(2)[1]/log_interval(1/right)[0]
    g_lo = t_lo*(1-right)*(1-right**2)
    g_hi = t_hi*(1-left)*(1-left**2)
    assert F('0.7992426125') < t_lo < t_hi < F('0.7992426135')
    assert F('0.3816805565') < g_lo < g_hi < F('0.3816805575')
    assert g_lo > F(3, 8) and t_hi/4 < F(1, 2)
    print("Unequal-rate optimum rounds to fraction 0.799242613 and gain 0.381680557")


def angle_checks():
    # At c = d = delta = 1/2, endpoints and an interior private split tie.
    for d1 in (F(1), F(2, 3), F(1, 2)):
        d2 = F(1, 4)/d1
        top, low = F(3, 4), 2-d1-d2-F(3, 4)
        assert top*low == F(3, 4)*(1-d1)*(1-d2)
        assert 0 <= low <= top/2 and top/2 == F(3, 8)
    # The AM-GM step with z = c-xy must be confined to c > xy.
    x = y = F(1, 2)
    off = -F(1, 8)
    assert (x*y)**2 >= off**2 and (1-x*x)*(1-y*y) > off**2
    assert off >= -x*y and off < max(0, -x*y)
    print("Split tie and zero-z boundary reproduced")

    # At c = 1/2 and R = S = 1, bound eta + k using sqrt(3).
    lower, upper = F('1.732050807'), F('1.732050808')
    assert lower**2 < 3 < upper**2
    assert log_interval(4)[1]*(upper/(2*(4-upper)) + F(1, 3)) < 1
    assert F('0.574759525') < F(1, 4)+3*lower/16
    assert F(1, 4)+3*upper/16 < F('0.574759535')
    print("At c = 1/2 and unit rates, full-use loss rounds to 0.57475953")

    # Check the closed determinant against an envelope allowing overachievement.
    # For actual captures i^2,j^2 the nearest feasible off-diagonal to zero
    # is max(0,c-ij). Include all grid captures plus the rank-one choices.
    grid = (F(0), F(1, 4), F(1, 2), F(3, 4), F(7, 8))
    det_count = plane_count = switch_count = 0
    for c, sine in [(F(0), F(1)), (F(3, 5), F(4, 5)),
                    (F(4, 5), F(3, 5)), (F(1), F(0))]:
        assert c*c + sine*sine == 1
        candidates = sorted(set(grid) | {c*t for t in grid})
        feasible = []
        for i, j in product(candidates, repeat=2):
            if c == 1:
                if i == j:
                    feasible.append((i, j, 1-i*i))
                continue
            off = max(0, c-i*j)
            det = ((1-i*i)*(1-j*j)-off*off)/(1-c*c)
            if det > 0:
                feasible.append((i, j, det))
        for x, y in product(grid, repeat=2):
            best = max(d for i, j, d in feasible if i >= x and j >= y)
            if min(x, y) <= c*max(x, y):
                expected = 1-max(x, y)**2
            else:
                expected = ((1-x*x)*(1-y*y)-max(0, c-x*y)**2)/(1-c*c)
            assert best == expected and 0 < best <= 1
            det_count += 1

        # Bound unbalanced feasible gains by equal-rate tangents at full use.
        # exp(-u) = t^2 and exp(-v) = 1/4. Everything except the logs is rational.
        for t in (F(1, 2), F(1, 3), F(1, 4)):
            delta = t*t
            threshold = (1-c)/(1+c)
            if delta >= threshold:
                h, slope = (1+c)*(1-delta)/2, (1+c)*delta/2
            else:
                h, slope = 1-sine*t, sine*t/2
            if delta == threshold:
                assert h == 1-sine*t and slope == sine*t/2
                switch_count += 1
            p, q = slope*F(3, 4), h/4
            intercept = h*F(3, 4) - p*log_interval(1/delta)[1] - q*log_interval(4)[1]
            if c == 0 and t > F(1, 4):
                assert h*F(3, 4) < p*log_interval(1/delta)[0] + q*log_interval(4)[0]
                continue
            assert intercept > 0
            for i, j, det in feasible:
                for d1, d2 in [(F(1), F(1)), (F(1), F(1, 16)), (F(1, 4), F(1, 4)),
                               (F(1, 8), F(1, 2)), (F(1, 9), F(1, 4))]:
                    gain = (i*i*(1-d1) + j*j*(1-d2))/2
                    lower = (h*F(3, 4) + p*log_interval(delta/det)[0]
                             + q*log_interval(F(1, 16)/(d1*d2))[0]/2)
                    assert gain <= lower
                    plane_count += 1
    assert switch_count == 2
    print(f"Determinant optima {det_count}, plane comparisons {plane_count}, switches {switch_count}")


if __name__ == "__main__":
    matrix_checks()
    ordinary_checks()
    angle_checks()
