"""Exact independent oracles and differential checks. Run at the project root."""

from fractions import Fraction as Q
from functools import cache, cmp_to_key
from itertools import combinations, product
from math import comb
from runpy import run_path

if not __debug__:
    raise RuntimeError("This check requires assertions")

# Only the functions being audited come from the supplied replay.
target = run_path("artifacts/tc-overnight/t/theory/direction_general.py")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def compare(a, b):
    """Compare x/sqrt(P) with y/sqrt(R) by crossing denominators."""
    (x, P), (y, R) = a, b
    if (x < 0) != (y < 0):
        return 1 if x >= 0 else -1
    t = x*x*R - y*y*P
    return ((t > 0) - (t < 0)) * (-1 if x < 0 else 1)


def top(keys, k):
    # Stable sorting preserves earlier IDs on ties.
    by_score = cmp_to_key(lambda i, j: compare(keys[j], keys[i]))
    return frozenset(sorted(range(len(keys)), key=by_score)[:k])


def shifted(p, r, D, rho):
    """Independent sign check at the most adverse stationary point."""
    P, R, C = dot(p, p), dot(r, r), dot(p, r)
    h, t = Q(D*D, 4), rho*rho
    if C < h:
        return False
    a, b = 1-t, 2*(C-h)-t*(P+R-2*h)
    c, d = t*D*(P-R), (C-h)**2-t*(P+h)*(R+h)
    if not c:
        return d >= 0 and (b >= 0 or 4*a*d >= b*b)
    if d <= 0:
        return False
    # At min over u>=0 of a*u^4+b*u^2-|c|*u+d, test the derivative
    # where 3*a*u^4+b*u^2=d. See review.md for the sign guards.
    delta = b*b+12*a*d
    right = 27*a*c*c-6*b*delta+8*b**3
    return (b >= 0 or delta > 4*b*b) and (right <= 0 or 4*delta**3 >= right*right)


def angular():
    # In two coordinates the determinant inequality gives two quadratics.
    checks = 0
    for p, r, D, (a, b, h) in product(
            (1, 2, 5), (-2, 0, 1, 2, 3, 5, 12), (0, Q(1, 2), 1, 2, 5, 10),
            ((3, 4, 5), (4, 3, 5), (5, 12, 13))):
        good = all((s*a*(p-r)-b*D)**2 <= 4*b*(b*p*r-s*a*p*D) for s in (-1, 1))
        assert target["passes"]((p,), (r,), D, Q(a, h)) == shifted(
            (p,), (r,), D, Q(a, h)) == good
        checks += 1

    # Non-collinear heads. At D=0 put t=z^2 >= 0 and minimize a quadratic.
    p = (3, 4)
    for r, rho in product(product(range(-2, 8), repeat=2), (Q(1, 3), Q(4, 5))):
        P, R, C = dot(p, p), dot(r, r), dot(p, r)
        a, b, c = 1-rho**2, 2*C-rho**2*(P+R), C*C-rho**2*P*R
        good = C >= 0 and c >= 0 and (b >= 0 or b*b <= 4*a*c)
        assert target["passes"](p, r, 0, rho) == good
        checks += 1
        if P == R:
            for D in (1, 2, Q(5, 2), 6):
                good = 4*(C-rho*P) >= (1+rho)*D**2
                assert target["passes"](p, r, D, rho) == good
                checks += 1
    print("Quartics checked by determinant or quadratic minimization", checks)
    yes = no = 0
    for r, D, rho in product(product(range(-2, 8), repeat=2),
                             (Q(1, 5), 1, Q(11, 4), 6),
                             (Q(1, 6), Q(2, 3), Q(4, 5), Q(49, 50))):
        if dot(r, r) == dot(p, p) or p[0]*r[1] == p[1]*r[0]:
            continue
        expected = shifted(p, r, D, rho)
        assert target["passes"](p, r, D, rho) == expected
        yes += int(expected)
        no += int(not expected)
    print("Unequal-norm noncollinear quartics, pass and fail", yes, no)


def planar_vertices(points):
    def boundary(seq):
        out = []
        for x, y in seq:
            while len(out) >= 2:
                (a, b), (c, d) = out[-2:]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                out.pop()
            out.append((x, y))
        return set(out)

    return boundary(sorted(points)) | boundary(sorted(points, reverse=True))


def projected():
    pts = [(0, 0), (1, 0), (2, 0), (2, 2), (0, 2), (0, 2), (1, 1), (-1, -1)]
    v = {i: (1, 2*x-y, 4*x-2*y, y+7) for i, (x, y) in enumerate(pts)}

    def point(F):
        return tuple(sum(pts[i][j] for i in F) for j in (0, 1))

    total = 0
    for k in range(len(pts)+1):
        full = {point(F) for F in combinations(v, k)}
        got = {point(F) for F in target["exposed"](v, k)}
        assert got == planar_vertices(full)
        total += len(got)
    cube = [tuple(s*(j == i) for j in range(3)) for i in range(3) for s in (-1, 1)]
    v = {i: (3, x, 2*x, y, z, y-z) for i, (x, y, z) in enumerate(cube)}
    got = {tuple(sum(cube[i][j] for i in F) for j in range(3))
           for F in target["exposed"](v, 3)}
    assert got == set(product((-1, 1), repeat=3))
    assert target["exposed"]({i: (2, 2) for i in range(5)}, 2) == {frozenset((0, 1))}
    print("Projected vertices, planar totals and cube", total, len(got))


def projected_panels():
    # Collinear heads. When E=0, the order depends only on |b_i| / h_i.
    # When E=1 and q=1, giving winners +U and losers -U works for every set.
    h = (2, 2, 5, 1, 2, 3, 4, 2)
    caps = (2, 2, 9, 1, 2, 3, 1, 10)
    rows = [((a,), 0, u) for a, u in zip(h, caps, strict=True)]
    ids = range(len(h))
    total = vertices = 0
    for (sign, E), k in product(((1, 0), (-1, 0), (1, 1)), range(1, len(h))):
        panel = target["Panel"]((sign,), E, rows, k)
        S = set(range(k))
        direct = {}
        for sel in combinations(ids, k):
            F = frozenset(sel)
            pivot_pool = set(ids)-F if sign > 0 else F
            t, j = min((Q(caps[i], h[i]), sign*i) for i in pivot_pool)
            limited = F if sign > 0 else set(ids)-F
            D = sum(min(caps[i], t*h[i]) if i in limited and E == 0 else caps[i]
                    for i in F ^ S)
            r = sum(h[i] for i in F) - Q(k*sum(h), len(h))
            direct.setdefault(sign*j, {})[F] = (r, D)
            total += 1
        for case in panel.cases():
            assert case.mode == sign*(1-E)
            expected = direct.pop(case.pivot)
            points = {case.forced.union(a) for a in combinations(case.optional, case.need)}
            assert points == expected.keys()
            assert all(panel.point(case, F) == expected[F] for F in points)
            tested = {expected[F] for F in panel.tests(case)}
            assert tested == planar_vertices(set(expected.values()))
            vertices += len(tested)
        assert not direct
    print("All subsets and per-pivot hull vertices on eight-row panels", total, vertices)


def boundary_cases():
    # Each oracle entry gives the pivot branch and expected exchange supremum.
    near = Q(19249, 1000)
    data = [
        (Q(1, 4), [((4, 0), 0, 3), ((9, 0), 0, 20), ((-34, 0), 0, 66)],
         [(), (Q(77, 4), near), ()], {0: (0, 0), 1: (1, Q(89, 4))}),
        (Q(3, 5), [((4, 3), 0, 5), ((1, 0), 0, 0)],
         [(Q(15, 4),), ()], {0: (1, Q(15, 4)), 1: (0, 0)}),
        (Q(3, 5), [((1, 0), 0, 0), ((4, 3), 0, 5)],
         [(), (Q(15, 4),)], {0: (0, 0)}),
        (Q(1, 2), [((4, 0), 0, 3), ((1, 0), 0, 10)],
         [(), ()], {0: (0, 0), 1: (0, 13)}),
        (Q(0), [((1, 0), 1, 1), ((1, 0), Q(1, 2), 2), ((0, 1), 0, 2)],
         [(), (1, Q(999, 1000)), ()], {0: (1, 0), 1: (1, 2)}),
        (Q(0), [((0, 1), 0, 1), ((0, 2), 1, 1)],
         [(), ()], {0: (0, 0)}),
    ]
    count = completions = 0
    for E, rows, extras, oracle in data:
        n = len(rows)
        for reverse in (False, True):
            k = n-1 if reverse else 1
            if reverse:
                rows = [((-x, -y), L, U) for (x, y), L, U in reversed(rows)]
                extras = extras[::-1]
            expected = {}
            for i, (branch, D) in oracle.items():
                F = set(range(n)) - {n-i-1} if reverse else {i}
                expected[frozenset(F)] = (-branch if reverse else branch, D)
            panel = target["Panel"]((1, 0), E, rows, k)
            S = top([(h[0], dot(h, h)) for h, _, _ in rows], k)
            assert S == panel.S
            found = {}
            for case in panel.cases():
                for sel in combinations(case.optional, case.need):
                    F = case.forced.union(sel)
                    assert F not in found
                    found[F] = (case.mode, panel.point(case, F)[-1])
            assert found == expected
            choices = []
            for (_, L, U), sizes in zip(rows, extras, strict=True):
                assert all(L <= s <= U for s in sizes)
                choices.append({(Q(z*x, 5), Q(z*y, 5)) for z in (L, U, *sizes)
                                for x, y in ((5, 0), (-5, 0), (0, 5), (3, 4), (-3, 4))})
            seen = set()
            for b in product(*choices):
                for e in {0, E}:
                    keys = [(h[0]+e*v[0], dot(h, h)+dot(v, v))
                            for (h, _, _), v in zip(rows, b, strict=True)]
                    F = top(keys, k)
                    seen.add(F)
                    diff = [sum(b[i][j] for i in S) - sum(b[i][j] for i in F)
                            for j in (0, 1)]
                    assert dot(diff, diff) <= expected[F][1]**2
                    completions += 1
            assert seen == expected.keys()
            count += 1
    print("Priority and boundary panels, two-coordinate completions", count, completions)


def asymmetric():
    rho, D = Q(171, 1000), Q(89, 4)
    assert 4*176 > D*D
    # The impossible third row permits every correction through radius 22.
    assert (22 - Q(23, 6))**2 >= (25+D*D)/(2*(1-rho))

    def ok(x, y):
        c = 176+x*y
        return c >= 0 and c*c >= rho*rho*(121+x*x)*(256+y*y)

    assert ok(-D/2, D/2)
    assert not ok(-D/2-Q(3, 8), D/2-Q(3, 8))
    assert not target["passes"]((11,), (16,), D, rho)
    for t, winner in ((Q(77, 4), 0), (Q(19249, 1000), 1)):
        body = (-3, t, (t-Q(3, 4))/2)
        h = (4, 9, -34)
        keys = [(a+Q(b, 4), a*a+b*b) for a, b in zip(h, body, strict=True)]
        assert top(keys, 1) == {winner}
        mean = sum(body)/3
        assert not ok(body[0]-mean, body[1]-mean)
    print("Asymmetric target", rho, "passes at zero center and fails at center -3/8")


def family():
    # Realize a tilted side direction. Each one-coordinate logit change
    # equals its derivative since the logit is affine along that coordinate.
    heads = [(1, 0, 3), (1, 0, -3), (1, -24, 0), (3, 1, Q(1, 18))]

    @cache
    def gradient(i, z):
        side = (Q(3*z, 5), Q(4*z, 5))

        def logit(params):
            w, theta = params[:3], params[3:]
            return dot(w, heads[i]) + w[0]*dot(theta, side)

        base = (1, 0, 0, 0, 0)
        a = logit(base)
        assert a == heads[i][0]
        scale = Q(1, 1+2**int(a))  # negative loss derivative, omitting log(2)
        return tuple(scale*(logit([x+(j == t) for j, x in enumerate(base)])-a)
                     for t in range(5))

    q = gradient(3, Q(1, 3))
    assert dot(q, q) == Q(3277, 18**2 * 9**2)
    cut = (63, 16*3277)

    def evaluate(m, body):
        caps = [1]*m + [10]*m + [2]*(2*m)
        assert all(abs(z) <= cap for z, cap in zip(body, caps, strict=True))
        g = [gradient(min(i//m, 2), z) for i, z in enumerate(body)]
        keys = [(dot(q, v), dot(q, q)*dot(v, v)) for v in g]
        return top(keys, m), {i for i, key in enumerate(keys) if compare(key, cut) > 0}

    all_small = 0
    for m in (1, 2, 3, 4):
        for F in combinations(range(2*m), m):
            body = [0 if i in F else (-1 if i < m else -10) for i in range(2*m)]
            assert evaluate(m, body+[0]*(2*m))[0] == set(F)
            all_small += 1
    m = 16
    assert sum(comb(m, j)**2 for j in range(m+1)) == 601080390
    S = set(range(m))
    base = [Q(-4, 5)]*m + [Q(-1, 4)]*m + [0]*(2*m)
    assert evaluate(m, base) == (S, S)
    for i in range(2*m):
        alt = base.copy()
        alt[i] = -1 if i < m else 0
        F, decisions = evaluate(m, alt)
        assert i in F ^ S and decisions ^ S == {i}
    print("Small sets realized, 64-row single changes", all_small, 2*m)

    rho, D = Q(1627, 1973), Q(22, 5)
    assert (135-D**2/4) == rho*(153+D**2/4)
    assert (4*135-121) == Q(419, 733)*(4*153+121)
    previous = 1
    for z in (Q(3), Q(3399, 1000), Q(17, 5)):
        body = (-1, z, (z-1)/2, (z-1)/2)
        assert evaluate(1, body)[0] == ({1} if z < Q(17, 5) else {0})
        g = [gradient(i, t) for i, t in zip((0, 1, 2, 2), body, strict=True)]
        mean = [sum(col)/4 for col in zip(*g, strict=True)]
        x, y = [tuple(a-b for a, b in zip(row, mean, strict=True)) for row in g[:2]]
        assert dot(x, x) == dot(y, y) and x[3:] == tuple(-a for a in y[3:])
        cosine = dot(x, y)/dot(x, x)
        assert rho <= cosine < previous
        previous = cosine
    assert previous == rho  # hypothetical B selection at the tie
    # When C bodies vanish, delta <= 4 or ||u|| >= 1/2. Also J < 160.
    assert (1+rho)*(D**2-16) >= 1-rho
    assert 153+D**2/4+D**2/16 < 160
    assert rho+(1-rho)/640 > Q(8249, 10000) > rho
    # If validation sign follows A instead, A's minimum beats B's maximum.
    assert Q(19**2, 360) > Q(17**2, 360) + Q(1, 9)
    print("Sharp cosine", rho, "zero-C lower bound", rho+(1-rho)/640)


angular()
projected()
projected_panels()
boundary_cases()
asymmetric()
family()
