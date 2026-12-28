"""Independent exact checks for same-middle.md and weighted-dual.md."""

from fractions import Fraction as Q
from itertools import pairwise, product
from math import isqrt, lcm


def root(x, up=False):
    """Bound a square root on a binary grid, checking both directions."""
    assert isinstance(x, (int, Q)) and x >= 0
    y = Q(isqrt((x.numerator << 64) // x.denominator), 1 << 32)
    z = y + Q(1, 1 << 32)
    assert y*y <= x < z*z
    return z if up else y


def constants():
    """Large h and the fixed point estimates."""
    r, R = root(2), root(2, True)
    assert R / Q("1.8") < Q(".8")
    assert R / 64 < Q(".023") and Q(".988")**2 < 1 - Q(".023")
    assert Q(".854")**2 + Q(".52")**2 < 1
    assert r * (Q(".854") - Q(".52") * R) > Q(".06") * (1 + R)
    assert Q(".854") + Q(".52") > Q("1.37")
    assert Q("1.4") - Q(".988") * Q("1.37") < Q(".047") < Q(".988") * Q(".8") * Q(".06")
    assert r * (Q(".8") - Q(".6") * Q("1.06")) > Q(".06") * Q("2.06")
    assert 32 * Q(".988") * Q(".06") > Q(".8")
    assert 8 / root(10) - Q(12, 5) < Q(".13") < Q(3, 5) * Q(6, 25)
    assert Q(8, 15)**2 < Q(1, 3) and Q(6, 17) / 15 == Q(2, 85)
    assert 4 / (85 * root(17, True)) > Q(".01")
    assert Q(".13") - Q(".01") == Q(1, 2) * Q(6, 25)


def decide(box, cap):
    """Bound (6) multiplied by m, with D=m^2, J=m L and q=1-rho^2."""
    (s, S), (n, N), (r, R), (v, V) = box  # Last pair bounds lambda.
    if (1 - s*s) * (1 - n*n) < 1 - cap*cap or 2 * (v*n*n)**2 > 1:
        return "empty"
    q, Qmax = 1 - R*R, 1 - r*r
    d, D = 1 - Qmax*N*N, 1 - q*n*n
    M = min(Q(1), root(D, True))
    c = root(1 - S*S)
    if cap > Q(1, 2):
        # The bracket of (4) is concave in s for fixed h.
        Hmin = v*n*n
        pair = Hmin + root(1 - Hmin*Hmin)
        bracket = min(root(1 - s*s) * pair + s, c * pair + S)
        if root(d) * bracket + r * (1 / M - 1) >= Q(7, 5):
            return "empty"

    H = min(V*N*N, root(Q(1, 2), True))
    g = root(max(Q(1, 2), 1 - H*H))
    pair = H + root(1 - H*H, True) if 2*H*H <= 1 else root(2, True)
    if c < S * pair:
        return "split"
    first = d * v * 2*g * (c - S*pair) / (1 + pair)
    # (m*(c+s)-rho)/(1+m) increases in m, and c+s increases in s.
    goal = Qmax * (M * (root(1 - S*S, True) + S) - r) / (1 + M)
    if first >= goal:
        return "proved"
    tail = max(0, g * q * root(1 - N*N) - R*V*N)
    # n^2 J^2 = q^2 n^2 (1-n^2) increases with n up to 1/sqrt(2).
    denom = S*D + root((S*D)**2 + (Qmax*N)**2 * (1 - N*N), True)
    return "proved" if (1 - H)*tail*tail >= (goal - first)*denom else "split"


def cover(cap):
    domain = (Q(0), cap)
    intervals = list(pairwise(map(Q, (0, 1, 2, 4, 8, 16, 32))))
    stack = [(domain, domain, (Q(0), Q(1, 2)), band) for band in intervals]
    counts = dict(proved=0, empty=0, split=0)
    while stack:
        box = stack.pop()
        kind = decide(box, cap)
        counts[kind] += 1
        if kind != "split":
            continue
        assert counts[kind] < 50000
        widths = [b - a for a, b in box]
        widths[-1] /= 1 + box[-1][0]
        k = widths.index(max(widths))
        lo, hi = box[k]
        mid = (lo + hi) / 2
        for piece in ((lo, mid), (mid, hi)):
            stack.append((*box[:k], piece, *box[k+1:]))
    assert counts["proved"] + counts["empty"] == counts["split"] + len(intervals)
    print(f"cap {cap}, independent leaves {counts['proved']} proved, {counts['empty']} excluded")


def unit(a, b, n):
    assert a*a + b*b == n*n
    return Q(a, n), Q(b, n)


ZERO = unit(1, 0, 1)
P, X, Y = unit(4, 3, 5), unit(84, 13, 85), unit(15, 8, 17)
T, U = unit(1364, 477, 1445), unit(3477, 236, 3485)
W = unit(40, 9, 41)


def exact_prices(angles, scales, turns, expected):
    """A=I, L rotates each plane, G=L^T. Only two entries per column can be nonzero."""
    a, b = scales
    targets = ([], [])
    for j, ((c, s), (u, v)) in enumerate(zip(angles, turns, strict=True)):
        if c > s:
            v = -v
        targets[0].extend((a[j]*u, a[j]*v))
        targets[1].extend((b[j]*(c*u - s*v), b[j]*(s*u + c*v)))
    size = lcm(*(x.denominator for row in targets for x in row))
    excesses = []
    for row, sigma in zip(targets, scales, strict=True):
        assert sum(x*x for x in row) == sum(y*y for y in sigma)
        loss = 0
        for x in row:
            k = int(size*x)
            assert abs(k) <= size and k == size*x
            total = 0
            for draw in range(size):
                z = size if draw < k else -size if draw < -k else 0
                total += z
                loss += (z-k)**2
            assert total == size*k
        excesses.append(Q(loss, size**3) - sum(y - y*y for y in sigma))
    assert tuple(excesses) == expected

    # Invert from task 1 to check the task 2 spend at each box endpoint.
    e1, e2 = expected
    equal = 0
    for i, full in product(range(2), (0, 1)):
        j = 1-i
        w = sum(angles[j]) - 1
        spent = (e2 - full*b[j]*w) / b[i]
        needed = (e1 - (1-full)*a[j]*w) / a[i]
        if not 0 <= spent <= sum(angles[i]) - 1 or needed < 0:
            continue
        assert needed <= sum(angles[i]) - 1
        c, s = sorted(angles[i], reverse=True)
        lhs = 1 + spent - s * (1 + needed)
        rhs = c*c * (2 - (1 + needed)**2)
        assert lhs >= 0 and lhs*lhs <= rhs
        equal += lhs*lhs == rhs
    assert equal >= 1


def examples():
    a, b = (Q(1), Q(1, 2)), (Q(1, 2), Q(1))
    for turns, costs in [((Y, ZERO), (Q(6, 17), Q(29, 85))),
                         ((X, P), (Q(29, 85), Q(6, 17)))]:
        exact_prices((P, P), (a, a), turns, costs)
        assert sum(costs) - Q(3, 5) == Q(8, 85)
    assert Q(1, 4) + Q(6, 17) == Q(41, 68)
    assert Q(1, 4) + Q(29, 85) == Q(201, 340)
    print("Paired larger scales, losses 41/68 and 201/340 and their reversal, chord gap 8/85")

    aa, bb = (Q(1), Q(1, 5)), (Q(1), Q(2, 5))
    exact_prices((Y, Y), (aa, bb), (T, Y), (Q(498, 1445), Q(12, 85)))
    assert Q(12, 85) == bb[1] * (sum(Y)-1)
    assert sum(Y) - 1 - Q(498, 1445) == Q(12, 1445)
    print("Unequal ratios 5 and 5/2, e2=12/85, split beats whole by 12/1445")

    angles = (W[::-1], Y)
    assert b[0]*angles[0][1] > b[1]*angles[1][1]
    for turns, costs in [((W, Y), (Q(259, 697), Q(0))),
                         ((U, Y), (Q(843, 3485), Q(6, 85))),
                         ((ZERO, Y), (Q(3, 17), Q(4, 41))),
                         ((ZERO, T), (Q(198, 1445), Q(832, 3485))),
                         ((ZERO, ZERO), (Q(0), Q(314, 697)))]:
        exact_prices(angles, (a, b), turns, costs)
    print("Alternating scales, all three vertices and a split on each arc")


def matrix(i, k, A, B, z):
    C, S = i
    c, s = k
    g = abs(c-s)
    return (g*(A-Q(1, 2)) + z*(A*(c+s)-B*C-s), -B*abs(C-S)/2, g/2 + z*(s-B*S))


def dual():
    assert (root(3) - 1)/2 > Q(".36")
    assert 1 / (16 * (1 + root(3)/2)) < Q(".034")
    assert Q(".54") * Q(".146") > Q(1, 16)
    tests = 0
    angles = [unit(d*d-n*n, 2*d*n, d*d+n*n) for n, d in [(1, 100), (1, 9), (1, 4), (4, 15)]]
    for i, k in product(angles, repeat=2):
        if i[1] > k[1]:
            continue
        assert k[1] < Q(1, 2)
        for I, K, A, B, z in product([i, i[::-1]], [k, k[::-1]], [2, 5],
                                      [Q(1, 2), Q(1, 7)], [0, k[1]/(1+k[0])]):
            a, b, d = matrix(I, K, A, B, z)
            assert a > 0 and d > 0 and a*d - b*b > 0
            tests += 1
    print(f"Dual endpoint tests {tests}, including all four complement choices")

    angles = (W[::-1], unit(12, 5, 13), Y[::-1])
    k = angles[-1]
    c, s = k
    g = abs(c-s)
    for z, tight in product((Q(0), Q(1, 8), Q(1, 4)), (True, False)):
        if tight:
            rr, qq = (0, 0, 1), (0, 0, -1)
        else:
            rr, qq = (Q(2, 3), Q(-2, 3), Q(1, 3)), (Q(1, 2), Q(1, 2), Q(-1, 2))
        assert sum(x*x for x in rr) == 1 and sum(x*x for x in qq) <= 1
        gap = cert = signed = 0
        for i, A, B, r, q in zip(angles, (4, 3, 1), (Q(1, 4), Q(1, 3), Q(1)), rr, qq, strict=True):
            a, b, d = matrix(i, k, A, B, z)
            assert a >= 0 and d >= 0 and a*d >= b*b
            cert += a*r*r + 2*b*abs(r*q) + d*q*q
            C, S = i
            margin = (g+z*(c+s))*A*r*r - B*z*(C*r*r+S*q*q)
            gap += margin - B*abs((C-S)*r*q)
            signed += margin - B*(C-S)*r*q
        slack = (g/2 + z*s)*(1 - sum(x*x for x in qq))
        assert signed >= gap == cert + slack >= 0
        assert (signed == 0) == tight == (slack == 0)
    print("Three planes, six tests of signed gain, unused norm and equality")

    for z in (Q(0), Q(1, 4)):
        a, b, d = matrix(Y, Y[::-1], 1, Q(1), z)
        assert a*d - b*b == -(z * Q(7, 17))**2
    assert a*d - b*b == Q(-49, 4624)
    print("Tied scales, complementary equal folds, endpoint determinants 0 and -49/4624")


if __name__ == "__main__":
    constants()
    cover(Q(1, 2))
    cover(Q(3, 5))
    examples()
    dual()
