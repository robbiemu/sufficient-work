"""Exact fixtures for positive-vectors.md. Python 3.11, standard library."""

from fractions import Fraction as F
from itertools import permutations, product
from math import factorial


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def scale(s, v):
    return (s * v[0], s * v[1])


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def sq(v):
    return dot(v, v)


def distance2(u, v):
    return sq(add(u, scale(-1, v)))


def cols(u, v):
    return ((u[0], v[0]), (u[1], v[1]))


def det(m):
    (a, b), (c, d) = m
    return a * d - b * c


def inv(m):
    (a, b), (c, d) = m
    return tuple(scale(F(1, det(m)), row) for row in ((d, -b), (-c, a)))


def mv(m, v):
    return tuple(dot(row, v) for row in m)


def mm(m, n):
    return tuple(mv(cols(*n), row) for row in m)


g, z, e, f = (1, 1), (1, 2), (1, 0), (0, 1)
c = (F(-1, 2), F(1, 2))
E = ((1, F(1, 20)), (F(1, 20), 1))


class Family:
    def __init__(self, p, h, q):
        self.p, self.h, self.q = p, h, q
        L = 10 * h * h
        self.a = [1 + F(j, L) for j in range(h - 1)] + [F(2)]
        self.b = [(1 + x) / 2 for x in self.a[:-1]] + [F(3)]
        self.s = dot(self.a, self.b) / sq(self.a)
        self.r = [y - self.s * x for x, y in zip(self.a, self.b)]
        self.L = [1 + F(k, q - 1) for k in range(1, q)]
        shifts = [F(0)] + [(1 + F(i, 100 * p * L)) / (100000 * L**3)
                           for i in range(2, p)]
        self.S = [cols(g, z)] + [cols(add(g, scale(t, e)), scale(3, z)) for t in shifts]
        ratios = {x / y for x in self.a for y in self.a if x != y}
        assert len(ratios) == h * (h - 1)
        tilted = {t * x / y for t in shifts[1:] for x, y in zip(self.a, self.b)}
        assert len(tilted) == (p - 2) * h
        self.V = list(zip(self.a, self.b))
        self.first, self.events = [], []
        for i, mat in enumerate(self.S):
            X = mm(mat, inv(E))
            assert det(X) >= 1
            for j, v in enumerate(self.V):
                u = v if i else scale(self.a[j], e)
                Y = mv(E, u)
                target = mv(mat, u)
                assert mv(X, Y) == target
                self.first.append(target)
                for l in ([1] if i else self.L):
                    Z = mv(E, scale(l, f))
                    other = scale(3 if i else l, z)
                    assert mv(X, Z) == other
                    assert det(cols(target, other)) >= 1
                    assert det(cols(Y, Z)) >= F(399, 400)
                    assert all(F(1, 20) <= x <= 7 for v0 in (*X, Y, Z) for x in v0)
                    assert all(1 <= x <= 20 for x in (*target, *other))
                    self.events.append((i * h + j, l, other))
        raw = [mv(inv(cols(g, z)), v) for v in self.first[h:]]
        assert len(set(self.first)) == p * h
        assert len({v[1] for v in raw}) == len(raw)
        assert len({v[1] / v[0] for v in raw}) == len(raw)
        assert all(min(v) > 0 for v in raw)
        self.N = len(self.events)
        assert self.N == h * (p + q - 2)
        assert F(1, 2) < self.s <= F(3, 2)
        assert 0 < sq(self.r) <= F(401, 400)

    def budget(self, theta):
        return F(self.h, 2 * self.N) * sum(max(0, l - theta)**2 for l in self.L)

    def coefficient(self, theta):
        return F(9 * (self.q - 1), 2 * self.N) * theta**2 * sq(self.r)

    def check_decoder(self, D, low, private, extra, loss, budget, cap=None, positive=False):
        U = [mm(m, D) for m in [low] + self.S[1:]]
        V = [mv(inv(D), v) for v in self.V + extra]
        W = {l: mv(inv(D), w) for l, w in private.items()}
        assert len(set(V)) == self.h + len(extra)
        assert len(set(W.values())) == self.q
        for vec in [row for m in U for row in m] + V + list(W.values()):
            if cap is not None:
                assert max(map(abs, vec)) <= cap
            if positive:
                assert min(vec) > 0
        if positive:
            assert all(det(m) > 0 for m in U)
        d1, d2 = F(0), F(0)
        for label, l, other in self.events:
            i, j = divmod(label, self.h)
            k = self.h + j - 1 if extra and not i and j else j
            first, second = mv(U[i], V[k]), mv(U[i], W[l])
            d1 += distance2(first, self.first[label])
            d2 += distance2(second, other)
            if positive:
                assert det(cols(first, second)) > 0
        assert (d1 / self.N, d2 / self.N) == (loss, budget)

    def sharp(self, A, theta):
        lam = F(3 * theta, (A - 4)**2)
        D = ((1, -1), (F(A - 4, 6), F(A - 4, 6)))
        low = cols(add(g, scale(-lam * self.s, c)), scale(lam, c))
        private = {1: f}
        for l in self.L:
            t = 3 * l / 2
            private[l] = (t, self.s * t + (min(l, theta) / lam if lam else 0))
        loss = self.coefficient(theta) / (A - 4)**4
        self.check_decoder(D, low, private, [], loss, self.budget(theta), cap=A)
        return loss

    def strictly_positive(self, A):
        eps = F(12, A**2)
        D = (scale(F(A, 6), (1, -eps / 2)), scale(F(A, 6), f))
        low = cols(g, scale(eps, z))
        private = {1: f, **{l: scale(l / eps, f) for l in self.L}}
        loss = F(self.q - 1, self.N) * eps**2 * sq(z) * sq(self.b)
        self.check_decoder(D, low, private, [], loss, 0, cap=A, positive=True)
        return loss

    def enlarged(self):
        private = {1: f, **{l: scale(l, f) for l in self.L}}
        low = cols(add(g, scale(-1, z)), z)
        extra = [scale(x, (1, 1)) for x in self.a[1:]]
        self.check_decoder((e, f), low, private, extra, 0, 0)


def exact_second(case, rows):
    """Factor the first predictions or reject. Minimize the second by least squares."""
    h = case.h
    matrices = [[case.first[j] for j in row] for row in rows]
    k = next(j for j in range(1, h) if det(cols(matrices[0][0], matrices[0][j])))
    U = [cols(row[0], row[k]) for row in matrices]
    V = [mv(inv(U[0]), v) for v in matrices[0]]
    if any(mv(U[i], V[j]) != row[j] for i, row in enumerate(matrices)
           for j in range(h)):
        return None
    assert all(det(m) for m in U)
    lookup = {label: U[i] for i, row in enumerate(rows) for label in row}
    terms = [(lookup[label], target) for label, _, target in case.events]
    grams = [(mm(cols(*m), m), mv(cols(*m), t)) for m, t in terms]
    best = None
    for ids in product(range(case.q), repeat=case.N):
        words = {}
        for index in set(ids):
            items = [pair for pair, key in zip(grams, ids) if key == index]
            matrix = tuple(tuple(sum(G[i][j] for G, _ in items)
                                 for j in range(2)) for i in range(2))
            rhs = tuple(sum(v[i] for _, v in items) for i in range(2))
            words[index] = mv(inv(matrix), rhs)
        loss = sum(distance2(mv(m, words[j]), t)
                   for (m, t), j in zip(terms, ids)) / case.N
        if best is None or loss < best[0]:
            best = (loss, ids, words)
            ties = 1
        elif loss == best[0]:
            ties += 1
    return best + (ties,)


def joint(case, show=False):
    p, h, q = case.p, case.h, case.q
    count = pure = rejected = fits = 0
    best = None
    for a in permutations(range(p * h)):
        # Put label zero at top left, then sort the first row and first column.
        if a[0] or tuple(sorted(a[:h])) != a[:h] or tuple(sorted(a[::h])) != a[::h]:
            continue
        count += 1
        if a[h - 1] < h:
            pure += 1
            continue
        rows = tuple(a[i:i+h] for i in range(0, len(a), h))
        result = exact_second(case, rows)
        if result is None:
            rejected += 1
            continue
        fits += q**case.N
        assert result[0] > 0
        if show:
            print(f"  mixed rows {rows}  best second loss {result[0]}")
        if best is None or result[0] < best[0]:
            best = result + (rows,)
    assert count == factorial(p*h) // (factorial(p) * factorial(h))
    mix = best[0] if best else "infinity"
    print(f"  {(p,h,q)}  tables {count}  pure {pure}  rank rejects {rejected}"
          f"  second assignments {fits}  mixed cutoff {mix}")
    return best


def projection(case):
    p, h = case.p, case.h
    values = [v[1] for v in case.first[h:2*h]]
    tables = set(permutations(values * (p - 1)))
    def residual(x):
        return sq(x) - dot(x, case.a)**2 / sq(case.a)
    minimum = min(max(residual(perm[i:i+h]) for i in range(0, len(perm), h))
                  for perm in tables)
    assert minimum == 36 * sq(case.r)
    return len(tables)


def crossing(case, cut, ids, words, rows):
    # Gradients of the second loss with respect to each first slot at the optimum.
    U = [cols(*(case.first[label] for label in row)) for row in rows]
    events = [(0 if label in rows[0] else 1, words[ids[label]], target)
              for label, _, target in case.events]
    gradients = []
    for i, m in enumerate(U):
        for j in range(2):
            g_ij = (0, 0)
            for k, w, target in events:
                if k == i:
                    err = add(mv(m, w), scale(-1, target))
                    g_ij = add(g_ij, scale(w[j] / 2, err))
            gradients.append(g_ij)
    H2 = 4 * sum(sq(v) for v in gradients)
    assert H2 == F(4455805000, 5959274797)
    for A, tau in product((64, 256), (F(1, 4), F(1))):
        step = 4 * (tau + F(1, A)) / (H2 * A**2)
        changed = [add(v, scale(-step, grad)) for v, grad in
                   zip([case.first[k] for row in rows for k in row], gradients)]
        P = [cols(*changed[:2]), cols(*changed[2:])]
        assert max(abs(x) for pair in [*changed, *words.values()] for x in pair) <= A
        d1 = sum(distance2(a, b) for m, n in zip(P, U) for a, b in zip(m, n)) / 4
        d2 = sum(distance2(mv(P[k], w), target) for k, w, target in events) / 4
        assert d1 == (tau + F(1, A))**2 / (H2 * A**4)
        assert d2 <= cut - tau / A**2
    print(f"One-bit cutoff perturbation  H^2={H2}  A=64,256  tau=1/4,1")


def main():
    laws = states = 0
    for p, h, q in product(range(2, 6), range(2, 7), range(2, 6)):
        case = Family(p, h, q)
        laws += 1
        states += case.N
        for A in (16, 64):
            case.strictly_positive(A)
            for theta in (0, 1, F(3, 2), 2):
                case.sharp(A, theta)
        case.enlarged()
    print(f"Source and decoder fixtures  {laws} laws  {states} states")
    print("  p=2..5  h=2..6  q=2..5  A=16,64  theta=0,1,3/2,2")
    print("  checked strict positivity, sharp losses and 2h-1 first words")
    cases = [(2, h) for h in range(2, 6)] + [(3, h) for h in range(2, 5)]
    total = sum(projection(Family(p, h, 2)) for p, h in cases)
    print(f"Projection bound  {total} arrays over {len(cases)} sizes  equality at minimum")
    print("Exact joint first face up to row and first-slot permutations")
    one = Family(2, 2, 2)
    cut, ids, words, ties, rows = joint(one, show=True)
    assert ties == 2
    assert (cut, ids, rows) == (F(1565, 7252), (0, 1, 0, 1), ((0, 3), (2, 1)))
    assert words == {0: (F(1410, 1813), F(270, 1813)),
                     1: (F(2510, 5439), F(1445, 5439))}
    for args in ((2, 2, 3), (3, 2, 2)):
        joint(Family(*args))
    for args in ((2, 3, 2), (3, 3, 2)):
        assert joint(Family(*args)) is None
    crossing(one, cut, ids, words, rows)
    assert one.budget(0) == 1 and one.coefficient(2) == F(9, 10)
    print("One-bit losses at A=16")
    for theta in (2, F(3, 2)):
        print(f"  B={one.budget(theta)}  coefficient {one.coefficient(theta)}"
              f"  first loss {one.sharp(16, theta)}")
    print(f"  B=0  strictly positive books  first loss {one.strictly_positive(16)}")


if __name__ == "__main__":
    main()
