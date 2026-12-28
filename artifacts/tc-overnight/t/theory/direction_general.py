"""Exact examples for direction-general.md. Only the standard library is used."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt
from typing import NamedTuple


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def sq(a):
    return dot(a, a)


def sqrt_q(x):
    # Inputs here are chosen to give rational radicals in the length limits.
    r = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert r * r == x
    return r


def key(a, n, i):
    return Q(a * abs(a), n), -i  # signed square and ID priority


def first(keys, k):
    return frozenset(sorted(range(len(keys)), key=keys.__getitem__, reverse=True)[:k])


def centered(rows, F):
    c = Q(len(F), len(rows))
    return tuple(sum((int(i in F) - c) * x for i, x in enumerate(col))
                 for col in zip(*rows, strict=True))


# Polynomials in ascending coefficient order. Nonnegative quartics may have
# double or quadruple roots. Count the odd multiplicities exactly.
def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return a


def prod(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return trim(c)


def deriv(a):
    return [i*a[i] for i in range(1, len(a))]


def divrem(a, b):
    r = list(a)
    q = [0] * (len(a) - len(b) + 1)
    while len(r) >= len(b):
        j = len(r) - len(b)
        q[j] = Q(r[-1], b[-1])
        for i, x in enumerate(b):
            r[i+j] -= q[j]*x
        r = trim(r)
    return q, r


def exact(a, b):
    q, r = divrem(a, b)
    assert not r
    return q


def gcd(a, b):
    while b:
        a, b = b, divrem(a, b)[1]
    return [Q(x, a[-1]) for x in a]


def real_roots(p):
    if len(p) < 2:
        return 0
    chain = [p, deriv(p)]
    while len(chain[-1]) > 1:
        r = divrem(chain[-2], chain[-1])[1]
        assert r  # p is squarefree
        chain.append([-x for x in r])

    def variations(s):
        signs = [f[-1] * s**(len(f)-1) > 0 for f in chain]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return variations(-1) - variations(1)


def nonnegative(f):
    f = trim(f)
    if not f:
        return True
    if f[-1] < 0 or len(f) % 2 == 0:
        return False
    while len(f) > 1:
        g = gcd(f, deriv(f))
        h = gcd(g, deriv(g))
        simple = exact(exact(f, g), exact(g, h))
        if real_roots(simple):
            return False
        f = h  # drop two copies of each repeated factor
    return True


def passes(p, r, D, rho):
    assert sq(p) > 0 and D >= 0 and 0 < rho < 1
    C = dot(p, r)
    if 4*C < D*D:
        return False
    margin = [C, -D, 1]
    norms = prod([sq(p), 0, 1], [sq(r)+D*D, -2*D, 1])
    quartic = sub(prod(margin, margin), [rho*rho*t for t in norms])
    return nonnegative(quartic)


# Generic exact directions in the span of pair differences.
def echelon(rows, width):
    a = [list(row) for row in rows]
    pivots = []
    for j in range(width):
        i = len(pivots)
        pivot = next((t for t in range(i, len(a)) if a[t][j]), None)
        if pivot is None:
            continue
        pivots.append(j)
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [Q(x, a[i][j]) for x in a[i]]
        for t, row in enumerate(a):
            if t != i and row[j]:
                a[t] = list(sub(row, [row[j]*x for x in a[i]]))
    return a, pivots


def solve(A, b):
    n = len(A[0])
    rows, pivots = echelon([tuple(row)+(y,) for row, y in zip(A, b, strict=True)], n)
    if len(pivots) < n or any(row[-1] for row in rows[n:]):
        return None
    return tuple(row[-1] for row in rows[:n])


def exposed(v, need):
    ids = sorted(v)
    if need == 0 or need == len(ids):
        return {frozenset(ids[:need])}
    unique = sorted(set(v.values()))
    diffs = [sub(a, b) for a, b in combinations(unique, 2)]
    _, cols = echelon(diffs, len(unique[0]))
    rank = len(cols)
    if not rank:
        return {frozenset(ids[:need])}
    projected = {i: tuple(x[j] for j in cols) for i, x in v.items()}
    normals = set()
    for d in diffs:
        h = [d[j] for j in cols]
        lead = next(x for x in h if x)
        normals.add(tuple(Q(x, lead) for x in h))
    results = set()
    for matrix in combinations(sorted(normals), rank):
        for signs in product((-1, 1), repeat=rank):
            w = solve(matrix, signs)
            if w is not None and all(dot(w, h) for h in normals):
                order = sorted(ids, key=lambda i: (-dot(w, projected[i]), i))
                results.add(frozenset(order[:need]))
    assert results
    return results


def in_hull(x, vertices):
    # Independent check by enumerating affinely independent supports.
    if x in vertices:
        return True
    for n in range(2, min(len(x)+1, len(vertices))+1):
        for points in combinations(sorted(vertices), n):
            weights = solve(list(zip(*points)) + [(1,)*n], x+(1,))
            if weights is not None and min(weights) >= 0:
                return True
    return False


class Case(NamedTuple):
    mode: int  # 1 if t_- > E, -1 if t_+ < -E, 0 otherwise
    pivot: int
    forced: frozenset
    optional: frozenset
    need: int


class Panel:
    def __init__(self, q, E, rows, k):
        self.E, self.k = E, k
        self.ids = range(len(rows))
        self.H, self.L, self.U = zip(*rows)
        self.a = [dot(q, h) for h in self.H]
        self.n = [sq(h) for h in self.H]
        self.S = first([key(self.a[i], self.n[i], i) for i in self.ids], k)
        self.p = centered(self.H, self.S)
        self.best, self.bz = zip(*(self.endpoint(i, 1) for i in self.ids))
        self.worst, self.wz = zip(*(self.endpoint(i, -1) for i in self.ids))

    def value(self, i, b, E):
        return key(self.a[i]+E*b, self.n[i]+b*b, i)

    def endpoint(self, i, sign):
        zs = [self.L[i], self.U[i]]
        a = sign*self.a[i]
        if a > 0:
            z = Q(self.E*self.n[i], a)
            if self.L[i] < z < self.U[i]:
                zs.append(z)
        return (max if sign == 1 else min)(
            (self.value(i, sign*z, self.E), z) for z in zs)

    def cases(self):
        for j in self.ids:
            for inside in (False, True):
                if inside:
                    pivot = self.best[j]
                    if pivot[0] >= -self.E**2:
                        continue
                    mode = -1
                else:
                    pivot = self.worst[j]
                    mode = int(pivot[0] > self.E**2)
                can_win = {i for i in self.ids if i != j and self.best[i] > pivot
                           and (mode or self.best[i][0] >= -self.E**2)}
                can_lose = {i for i in self.ids if i != j and self.worst[i] < pivot}
                (can_win if inside else can_lose).add(j)
                if len(can_win | can_lose) < len(self.ids):
                    continue
                forced = frozenset(can_win - can_lose)
                optional = frozenset(can_win & can_lose)
                need = self.k - len(forced)
                if 0 <= need <= len(optional):
                    yield Case(mode, j, forced, optional, need)

    def limit(self, case, i, wins):
        if case.mode == (1 if wins else -1):
            pivot = (self.worst if wins else self.best)[case.pivot]
            T2 = abs(pivot[0])
            a = case.mode*self.a[i]
            delta = T2 - self.E**2
            assert a > 0 and delta > 0
            root = sqrt_q(T2*(a*a-delta*self.n[i]))
            return min(self.U[i], Q(a*self.E+root, delta))
        return self.U[i]

    def point(self, case, F):
        D = sum(self.limit(case, i, i in F) for i in self.S ^ F)
        return centered(self.H, F)+(D,)

    def tests(self, case):
        v = {}
        for i in case.optional:
            charge = (-self.limit(case, i, False) if i in self.S
                      else self.limit(case, i, True))
            v[i] = self.H[i]+(charge,)
        return {case.forced | selected for selected in exposed(v, case.need)}

    def approach(self, case, F, eps):
        b = []
        for i in self.ids:
            win = i in F
            z = self.limit(case, i, win)
            if case.mode == 1 and win:
                if self.value(i, z, self.E) <= self.worst[case.pivot]:
                    z += eps * (self.bz[i] - z)
            if case.mode == -1 and not win:
                if self.value(i, -z, self.E) >= self.best[case.pivot]:
                    z += eps * (self.wz[i] - z)
            assert self.L[i] <= z <= self.U[i]
            b.append(z if win else -z)
        assert first([self.value(i, b[i], self.E) for i in self.ids], self.k) == F
        return sum(abs(b[i]) for i in self.S ^ F)


def angle_checks():
    n = 0
    for exponents in product(range(5), repeat=4):
        if sum(exponents[:3]) + 2*exponents[3] > 4:
            continue
        f = [1]
        for a, m in zip(([2, 1], [0, 1], [-1, 1], [1, 1, 1]), exponents):
            for _ in range(m):
                f = prod(f, a)
        assert nonnegative(f) == all(m % 2 == 0 for m in exponents[:3])
        n += 1
    assert passes((2,), (1,), Q(1, 10), Q(9, 10))
    assert not passes((2,), (1,), 0, Q(19, 20))
    assert not passes((2,), (0,), 0, Q(1, 100))
    assert not passes((2,), (-2,), 0, Q(1, 2))
    print(f"Polynomial factor checks {n}, asymmetric and zero-direction checks 4")


def panel_checks():
    # Common a_i^2/n_i on nonzero numerators makes (1) rational in this grid.
    positive = [((1, 1), 0, Q(1, 2)), ((2, -2), 0, 6),
                ((1, -1), 0, 3), ((2, 2), Q(1, 2), 3),
                ((1, 1), Q(1, 2), Q(1, 2)), ((0, 1), 0, 2)]
    mixed = [((1, 1), 0, 12), ((-1, -1), 0, 8), ((0, 1), 1, 2),
             ((0, -2), 0, 2), ((2, -2), 1, 9), ((-2, 2), 0, 1)]
    collinear = [((i, 0), 0, 2*i) for i in range(1, 7)]
    cases = [0, 0, 0]
    possible = vertices = grid = adjusted = 0
    for rows, E, sign, k in [
            (positive, Q(1, 4), 1, 3), (positive[::-1], Q(1, 4), -1, 3),
            (positive, Q(0), 1, 2), (positive, Q(0), -1, 4),
            (mixed, Q(1, 2), 1, 3), (mixed, Q(0), 1, 3),
            (collinear, Q(1), 1, 3)]:
        a = Panel((sign, 0), E, rows, k)
        direct = set()
        for fs in combinations(a.ids, k):
            F = frozenset(fs)
            if min(a.best[i] for i in F) > max(a.worst[i] for i in a.ids if i not in F):
                direct.add(F)
        covered = {}
        for case in a.cases():
            cases[case.mode+1] += 1
            tests = a.tests(case)
            hull = {a.point(case, F) for F in tests}
            vertices += len(tests)
            all_pts = set()
            for choices in combinations(sorted(case.optional), case.need):
                F = case.forced.union(choices)
                assert F not in covered
                pt = a.point(case, F)
                assert in_hull(pt, hull)
                all_pts.add(pt)
                D = pt[-1]
                covered[F] = D
                attained = a.approach(case, F, Q(1, 1000))
                assert attained <= D
                assert D-attained <= Q(1, 1000)*sum(a.U[i] for i in F ^ a.S)
                adjusted += attained < D
            assert tests <= direct
            for rho in (Q(1, 10), Q(4, 5)):
                def check(points):
                    return all(passes(a.p, x[:-1], x[-1], rho) for x in points)
                assert check(hull) == check(all_pts)
        assert direct == covered.keys()
        possible += len(direct)

        choices = [sorted({-l, l, -u, u}) for _, l, u in rows]
        for body in product(*choices):
            for actual in sorted({0, E}):
                F = first([a.value(i, body[i], actual) for i in a.ids], k)
                diff = abs(sum(body[i] for i in a.S - F) - sum(body[i] for i in F - a.S))
                assert diff <= covered[F]
                grid += 1
    assert min(cases) and adjusted and vertices < possible
    print(f"Pivot groups negative, central, positive {tuple(cases)}")
    print(f"Possible sets {possible}, projected representatives {vertices}, "
          f"strict-limit cases {adjusted}, direct scalar completions {grid}")


def gradient(h, b):
    # Negative log-loss gradient with log(2) removed. The base logits are
    # integer multiples of log(2), so the residuals are rational.
    residual = Q(1, 1 + 2**h[0])
    g = tuple(residual*x for x in h+(b,))

    def forward(delta):
        w0, w1, w2, t = delta
        return (1+w0)*(h[0]+b*t) + w1*h[1] + w2*h[2]

    # The logit is quadratic, so this symmetric difference is exact.
    delta = (2, -3, Q(1, 7), Q(4, 5))
    slope = Q(forward(delta) - forward(tuple(-x for x in delta)), 2)
    assert dot(delta, g) == residual*slope
    return g


def family(m):
    A, B, C = (1, 0, 3), (1, 0, -3), (1, -24, 0)
    q = (3, 1, Q(1, 18))
    E = Q(1, 3)
    rows = [(A, 0, 1)]*m + [(B, 0, 10)]*m + [(C, 0, 2)]*(2*m)
    panel = Panel(q, E, rows, m)
    S = frozenset(range(m))
    Bset = frozenset(range(m, 2*m))
    assert panel.S == S
    assert panel.worst[0][0] == Q(289, 396)
    assert max(p[0] for p in panel.best[2*m:]) < E*E
    assert panel.p == (0, 12*m, 3*m)
    rho = Q(1627, 1973)
    assert rho > Q(82, 100)
    count = 0
    for case in panel.cases():
        count += comb(len(case.optional), case.need)
        assert (case.forced | case.optional) <= S | Bset
        for F in panel.tests(case):
            j = len(F-S)
            assert panel.point(case, F) == (0, 12*m, 3*m-6*j, Q(22*j, 5))
    assert count == comb(2*m, m)
    p, r, D = panel.p, centered(panel.H, Bset), Q(22*m, 5)
    assert sq(p) == sq(r) == 153*m*m and dot(p, r) == 135*m*m
    assert passes(p, p, 0, rho) and passes(p, r, D, rho)
    assert not passes(p, r, D, rho+Q(1, 10**9))
    assert passes(p, r, 11*m, Q(419, 733))
    assert not passes(p, r, 11*m, Q(4, 5))

    # Direct model computations below are separate from the diagnostic.
    query = gradient(q, E)
    assert 81*sq(query) == Q(3277, 324)
    cutoff2 = Q(63**2, 16*3277)
    assert cutoff2 * 81*sq(query) == Q(49, 64)

    def score(body):
        assert all(l <= abs(b) <= u for (_, l, u), b in zip(rows, body, strict=True))
        g = [gradient(h, b) for (h, _, _), b in zip(rows, body, strict=True)]
        keys = [key(dot(query, x), sq(query)*sq(x), i) for i, x in enumerate(g)]
        return g, first(keys, m), keys

    def witness(z):
        return score([-1]*m + [z]*m + [(z-1)/2]*(2*m))

    z = Q(3399, 1000)
    g, F, _ = witness(z)
    assert F == Bset
    x, y = centered(g, S), centered(g, F)
    assert x[-1] == -y[-1]
    signed = key(dot(x, y), sq(x)*sq(y), 0)[0]
    assert rho**2 < signed < Q(33, 40)**2
    assert witness(Q(17, 5))[1] == S
    print(f"N={4*m} k={m} possible={count} inferred D_max={D} "
          f"tight cosine={rho} caps alone={Q(419, 733)}")
    print(f"At z={z} direct signed squared cosine={signed}, "
          "disjoint below 33/40, tie restores S")

    base = [Q(-4, 5)]*m + [Q(-1, 4)]*m + [0]*(2*m)
    _, F, keys = score(base)
    assert F == S
    decisions = lambda ks: {i for i, (x, _) in enumerate(ks) if x > cutoff2}
    assert decisions(keys) == S
    order = [Q(289, 396), Q(121, 161), Q(49, 64), Q(841, 1064), Q(289, 360)]
    assert all(x < y for x, y in zip(order, order[1:]))
    assert [keys[i][0]*81*sq(query) for i in (m, 0)] == [order[1], order[3]]
    for i in range(2*m):
        alt = base.copy()
        alt[i] = -1 if i in S else 0
        _, other, changed = score(alt)
        assert other != S and i in other ^ S
        assert decisions(changed) ^ S == {i}
        assert changed[i][0]*81*sq(query) == order[0 if i in S else 4]
        assert all(keys[j] == changed[j] for j in panel.ids if j != i)
    print(f"Verified {2*m} single changes, exact cutoff needs {2*m} reads, "
          f"skips {2*m}, direction test needs 0")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This replay requires assertions")
    angle_checks()
    panel_checks()
    family(1)
    family(16)
