"""Independent small exact controls for the strict angle decision."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

X = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(X / "cutoff"))
import intervals as test
from encoder import Q, bound, encode, grid

assert __debug__ and Q == 2**192
assert test.THRESHOLDS == (1, -1, 0, 2)


def sign(n):
    return (n > 0) - (n < 0)


def radical(a, b, d):
    """Sign of a + b sqrt(d)."""
    if not b or not d:
        return sign(a)
    if a*b >= 0:
        return sign(b)
    return sign(a) * sign(a*a - b*b*d)


def compare(i, m, a, c, b=0, d=0):
    """Compare x = cos^2(i pi / (2m)) to (a + b sqrt(d)) / c."""
    assert c and d >= 0 and 0 <= i <= m
    if c < 0:
        a, b, c = -a, -b, -c
    # Work with cos(i pi / m) against 2 times the target minus one.
    a, b, s = 2*a - c, 2*b, 1
    while 0 < i < m:
        if i*2 == m:
            return -s * radical(a, b, d)
        if i*2 > m:
            i, a, b, s = m-i, -a, -b, -s
        if radical(a, b, d) <= 0:
            return s
        if radical(a-c, b, d) >= 0:
            return -s
        # Both sides are positive. Doubling the angle is order preserving.
        a, b, c = 2*(a*a+b*b*d)-c*c, 4*a*b, c*c
        m //= 2
    return s * radical((c if i == 0 else -c)-a, -b, d)


def polynomial(i, m, A, B, C):
    """Sign of A x^2 + B x + C at the same x."""
    if not A:
        return sign(B)*compare(i, m, -C, B) if B else sign(C)
    D = B*B - 4*A*C
    if D < 0:
        return sign(A)
    return sign(A)*compare(i, m, -B, 2*A, 1, D)*compare(i, m, -B, 2*A, -1, D)


def endpoint(poly, a, d, vv, target):
    """Compare 4 times the endpoint score key to signed sqrt(abs(target))."""
    # Multiply both sides by sqrt(d). Left side is sign(a) sqrt(Ax)
    # plus sqrt(B(1-x)). Resolve its sign before comparing squares.
    A, B = 16*a*a, 16*vv*d
    s = poly(0, sign(a)*A-B, B)
    if s != sign(target) or s == 0:
        return sign(s-sign(target))
    C = B-abs(target)*d
    p = poly(0, A-B, C)
    if not A*B or poly(-1, 1, 0) == 0:
        return s*p
    if p != -sign(a):
        return s*sign(a)
    # Opposite signs. Compare the squared linear term to 4AB x(1-x).
    return s*p*poly((A+B)**2, 2*(A-B)*C-4*A*B, C*C)


def supremum(a, d, vv, width, j):
    """Return an exact comparison function and an attainment flag."""
    if width == "exact":
        r = j
        def poly(A, B, C):
            return sign(A*d*d + B*d*(d+r) + C*(d+r)**2)
        attained = True
    else:
        m = 2**width
        i = j+1
        if a > 0:
            # Peak at x = a^2 / (a^2 + vv d).
            total = a*a+vv*d
            if compare(j, m, a*a, total) <= 0:
                i = j
            elif compare(j+1, m, a*a, total) < 0:
                return lambda v: sign(16*total-d*v), True
        def poly(A, B, C):
            return polynomial(i, m, A, B, C)
        attained = i == j or a == vv == 0
    return lambda v: endpoint(poly, a, d, vv, v), attained


def check_row(a, d, vv, q, width, j):
    high, _ = supremum(a, d, vv, width, j)
    neg, attained = supremum(-a, d, vv, width, j)
    for z, cmp in ((a, high), (-a, neg)):
        l, u = test.extrema(z, d, vv, width, j)
        assert cmp(16*l*abs(l)) >= 0 and cmp(16*u*abs(u)) <= 0
    it = test.decisions(a, d, vv, q, width, j)
    count = [0, 0, 0, 0]
    for t in test.THRESHOLDS:
        v = t*abs(t)*q
        lo, hi = -neg(-v), high(v)
        answer = 1 if lo > 0 or (lo == 0 and not attained) else -1 if hi <= 0 else 0
        try:
            out = next(it)
        except AssertionError as err:
            assert err.args == ((width, t, "numerical overlap"),)
            count[3] += 1
            break
        assert out == answer
        if out == 0:
            assert lo < 0 < hi
        count[out+1] += 1
    return count


def arithmetic():
    assert compare(1, 4, 2, 4, 1, 2) == compare(3, 4, 2, 4, -1, 2) == 0
    assert polynomial(1, 4, 8, -8, 1) == 0
    ngrid = nword = nrow = 0
    counts = [0]*4
    for w in range(7):
        m = 1 << w
        C = grid(w)
        for i, (l, u) in enumerate(C):
            assert 0 <= l <= u <= Q
            assert compare(i, m, l*l, Q*Q) >= 0 >= compare(i, m, u*u, Q*Q)
            ngrid += 1
        for j in range(m):
            # One interior rational length in each bin, plus its limiting cap.
            d = 100000
            z = C[j][0] + C[j+1][1]
            r = d*((2*Q)**2-z*z)//(z*z)
            assert compare(j, m, d, d+r) > 0 > compare(j+1, m, d, d+r)
            assert encode(d, r, w) == j
            cap = bound(d, C, j)
            assert (cap is None) == (j+1 == m)
            if cap is not None:
                assert compare(j+1, m, d, d+cap) >= 0
            nword += 1
        assert encode(1, 0, w) == 0 and encode(1, 1, w) == m//2
        assert encode(1, 10**60, w) == m-1
    cases = [
        (1, 1, 1, 2), (3, 2, 0, 5), (0, 1, 0, 1), (0, 1, 1, 1),
        (2, 3, 7, 9), (5, 7, 2, 8), (15, 4, 1, 64), (1, 1, 0, 16)
    ]
    for w in [*range(7), "exact"]:
        for j in ([0, Q, 3*Q, 13*Q+1] if w == "exact" else range(2**w)):
            for a, d, vv, q in cases:
                for z in ([a, -a] if a else [a]):
                    result = check_row(z*Q, d*Q, vv*Q, q*Q, w, j)
                    nrow += 1
                    counts = [x+y for x, y in zip(counts, result)]
    print(ngrid, "grid points and", nword, "bins including the unbounded tails")
    print(nrow, "row cases. Reject, strict ambiguity, accept, stopped iterator", *counts)


def boundary():
    for w, j in [(1, 0), ("exact", Q)]:
        it = test.decisions(Q, Q, Q, 2*Q, w, j)
        assert next(it) == 0 and next(it) == 1
        try:
            next(it)
        except AssertionError as err:
            assert err.args == ((w, 0, "numerical overlap"),)
        else:
            raise AssertionError("Expected a stop at contact")
    assert list(test.decisions(Q, Q, Q, 2*Q, 1, 1)) == [0, 0, 0, 0]
    try:
        encode(Q, Q+1, 1)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("Expected an unresolved boundary")
    print("Two census contacts and one unresolved bin stop as expected")


def example_panel():
    """Use only synthetic 64-row panels for the mask and tail branches."""
    from encoder import Bins
    ids = tuple(range(64))
    x = [1 if i <= 16 else -1 for i in ids]
    # Scalar visible entries. Independent unit hidden axes at 16 and 17.
    def part(extra):
        return [[(x[i]*x[j]+int(i == j and i in extra))*Q for j in ids] for i in ids]
    parts, full = [part(()), part((16,))], part((16, 17))
    words = test.columns(parts, full)
    dots = [4*s*Q for s in x]
    for w in test.WIDTHS:
        for k, g in enumerate(parts):
            yes, amb = test.masks(g, dots, 17*Q, Q, w, words[w][k])
            for r, t in enumerate(test.THRESHOLDS):
                assert not yes[r] & amb[r]
                for i in ids:
                    for s in (-1, 1):
                        a = dots[i]+s*Q*(i == 17)
                        truth = 16*a*abs(a) > t*abs(t)*17*Q*full[i][i]
                        if not amb[r] >> i & 1:
                            assert bool(yes[r] >> i & 1) == truth
    # The second pilot has an unbounded common row after the switch is paid.
    for tail in [(16,), (16, 17)]:
        pilot = Bins(parts[0], list(zip(dots, [Q]*64)), Q, 1,
                     [int(i in tail) for i in ids])
        assert pilot.S == frozenset(range(16))
        other = pilot.S ^ {15, 16}
        assert pilot.angle(other) == 0
        def reply(i, prev):
            return dots[i]+Q*(i == 17), Q*(i in tail), [0]*len(prev)
        for i in range(17):
            pilot.buy(i, reply)
        assert pilot.angle(other) == 2 and pilot.mode == "free"
    print("Two projections, seven word types and two tail branches passed")


def finite_codes():
    """Exhaust every binary code on a five-point signed candidate family."""
    rays = [(F(1), F(0)), (F(4, 5), F(3, 5)), (F(7, 25), F(24, 25))]
    points = rays + [(c, -s) for c, s in rays[1:]]
    assert all(c*c+s*s == 1 and c > 0 for c, s in points)
    for t in (F(-3, 5), F(0), F(3, 5)):
        a, b = abs(t), F(4, 5) if t else F(1)
        # For a positive threshold perturb the witness to give a strict pass.
        if t > 0:
            a, b = (9999*a+200*b)/10001, (9999*b-200*a)/10001
        else:
            a, b = -a, -b
        queries = [(c*a-s*b, sign_v*(c*b+s*a))
                   for c, s in rays for sign_v in (-1, 1)]
        def table(q):
            p, v = q
            assert p*p+v*v == 1
            return [(c*p+s*v > t, max(0, abs(c*p-t)-abs(s*v))) for c, s in points]
        tables = list(map(table, queries))
        def cost(i, j):
            return max((max(r[i][1], r[j][1]) for r in tables if r[i][0] != r[j][0]),
                       default=F(0))
        costs = [[cost(i, j) for j in range(5)] for i in range(5)]
        def loss(code):
            return max(costs[i][j] for i, j in combinations(range(5), 2) if code[i] == code[j])
        best = min(map(loss, product(range(2), repeat=5)))
        assert best == loss([0, 0, 1, 0, 1]) == F(3, 5)-(F(200, 10001) if t > 0 else 0)
        print("Cutoff", t, "best loss over 32 sign-aware encoders", best)
        if t == F(-3, 5):
            joint(costs)


def joint(costs):
    """Every joint encoder for the two finite panels, with common query."""
    for alphabet, rays, optimum in [(3, (0, 2), F(6, 5)), (4, (0, 1, 2), F(3, 5))]:
        panels = list(product(rays, repeat=2))
        # Sort expensive collisions first. The first collision gives worst loss.
        pairs = sorted(((max(costs[a][b] for a, b in zip(panels[i], panels[j])), i, j)
                        for i, j in combinations(range(len(panels)), 2)), reverse=True)
        def loss(labels):
            return next(value for value, i, j in pairs if labels[i] == labels[j])
        assert min(map(loss, product(range(alphabet), repeat=len(panels)))) == optimum
        print(alphabet**len(panels), "joint encoders with", alphabet, "symbols. Best loss", optimum)


if __name__ == "__main__":
    arithmetic()
    boundary()
    example_panel()
    finite_codes()
