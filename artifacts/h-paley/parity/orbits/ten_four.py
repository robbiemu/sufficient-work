"""Exclude four pentagons with intersection multiplicities 2,2,1.

All divisions in the integer test are exact, by nonvanishing polynomials
or powers of two. Remaining characteristics get separate finite replays.
Use Python 3.11 or later with no dependencies.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import gcd


class Poly(dict):
    """A polynomial in x,y represented by exponent pairs."""

    def __init__(self, f):
        if isinstance(f, int):
            f = {(0, 0): f}
        super().__init__({k: c for k, c in f.items() if c})

    def __add__(self, other):
        h = dict(self)
        for k, c in Poly(other).items():
            h[k] = h.get(k, 0) + c
        return Poly(h)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -c for k, c in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        h = {}
        for (i, j), c in self.items():
            for (a, b), d in Poly(other).items():
                h[i+a, j+b] = h.get((i+a, j+b), 0) + c*d
        return Poly(h)

    __rmul__ = __mul__

    def lead(self):
        return max(self, key=lambda k: (sum(k), k))

    def lc(self):
        return self[self.lead()]

    def quotient(self, g):
        a, b = g.lead()
        r, q = self, Poly(0)
        while r:
            i, j = r.lead()
            if i < a or j < b or r.lc() % g.lc():
                return None
            m = Poly({(i-a, j-b): r.lc() // g.lc()})
            r, q = r - m*g, q + m
        if q*g != self:
            raise ArithmeticError("inexact division")
        return q

    def strip(self, factors):
        if not self:
            return self
        r = self
        for g in factors:
            while (q := r.quotient(g)) is not None:
                r = q
        return r if r.lc() > 0 else -r


class Ratio:
    def __init__(self, n, d=1):
        self.n, self.d = Poly(n), Poly(d)

    def __mul__(self, v):
        return Ratio(self.n*v.n, self.d*v.d)

    def __truediv__(self, v):
        return Ratio(self.n*v.d, self.d*v.n)

    def __sub__(self, v):
        return Ratio(self.n*v.d - self.d*v.n, self.d*v.d)

    def __rsub__(self, c):
        return Ratio(c*self.d - self.n, self.d)


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})
x, y = Ratio(X), Ratio(Y)
u = 1 - x*y
A = [u, x, (1-x)/u, (1-y)/u, y]


def adjacent(i, j):
    return (i-j) % 5 in (1, 4)


def neighbor(i, j):
    """Use the opposite adjacency in the neighbor. Return its three free positions."""
    a, b = A[i], A[j]
    if adjacent(i, j):
        h = 1 - a*b
        return [a, h, b, (1-b)/h, (1-a)/h], (1, 3, 4)
    h = (a - (1-b)) / (a*b)
    return [a, b, (1-b)/a, h, (1-a)/b], (2, 3, 4)


def systems():
    matchings = [((1, 2), (3, 4)), ((1, 3), (2, 4)), ((1, 4), (2, 3))]
    for t, (pair, other) in enumerate(matchings):
        B, ib = neighbor(*pair)
        C, ic = neighbor(*other)
        values = A + [B[i] for i in ib] + [C[i] for i in ic]
        basic = [v.d for v in values] + [v.n for v in values] + [(1-v).n for v in values]
        for i, j in product(ib, ic):
            # B[i] and C[j] are the same letter. All ten letters are distinct.
            letters = A + [B[k] for k in ib] + [C[k] for k in ic if k != j]
            required = basic + [(a-b).n for a, b in combinations(letters, 2)]
            factors = [1+X, 1+Y, X-Y, X+Y]
            if t == 2:
                # x+y-xy = B[3] x y + u is a sum of nonzero squares.
                factors.append(X+Y-X*Y)
            for f in sorted(required, key=lambda g: sum(g.lead())):
                r = f.strip(factors)
                if r.lead() != (0, 0):
                    factors.append(r)
            joint = (B[i] - C[j]).n.strip(factors)
            a, b = [k for k in ib if k != i]
            c, d = [k for k in ic if k != j]
            last = [u, B[a], B[b], C[c], C[d]]
            for w in permutations(range(1, 5)):
                if w[0] > w[-1]:
                    continue
                if adjacent(w.index(1), w.index(2)) == adjacent(a, b):
                    continue
                if adjacent(w.index(3), w.index(4)) == adjacent(c, d):
                    continue
                D = [last[k] for k in (0,)+w]
                eqs = [((1-v) - D[k-1]*D[(k+1) % 5]).n.strip(factors)
                       for k, v in enumerate(D)]
                yield t, [joint] + eqs, factors


def eliminate(equations, factors, p=0):
    def normalize(g):
        if p:
            g = Poly({k: c % p for k, c in g.items()})
        if not g:
            return g
        if p:
            unit = pow(g.lc(), -1, p)
            return Poly({k: (c*unit + p//2) % p - p//2 for k, c in g.items()})
        d = gcd(*g.values())
        d = (d & -d) * (1 if g.lc() > 0 else -1)
        return Poly({k: c//d for k, c in g.items()})

    rows, expanded = {}, set()
    for step in range(8):
        todo = [normalize(g) for g in equations]
        for g in sorted(filter(bool, todo), key=lambda f: (sum(f.lead()), f.lc(), len(f))):
            while g:
                k = g.lead()
                if k == (0, 0) and g.lc() == 1:
                    return 1
                if k not in rows:
                    rows[k] = g
                    break
                f = rows[k]
                if g.lc() < f.lc():
                    rows[k], f, g = g, g, f
                m = (g.lc()+f.lc()//2) // f.lc()
                g = normalize(g - f*m)
                if g and g.lead() != k:
                    g = normalize(g.strip(factors))
        if (0, 0) in rows:
            return rows[0, 0].lc()
        equations = []
        bound = min(map(sum, rows)) + step + 2
        for k, g in rows.items():
            code = frozenset(g.items())
            if sum(k) < bound and code not in expanded:
                equations.extend([g*X, g*Y])
                expanded.add(code)
    # Known nonzero tests. In odd extensions of F_7, -2 remains nonsquare.
    tests = [(X-Y)*(X-Y)] + ([(Y-1)*(Y+2)] if p == 7 else [])
    for f in tests:
        g = normalize(f)
        while g and g.lead() in rows and rows[g.lead()].lc() == 1:
            g = normalize(g - rows[g.lead()])
        if not g:
            return 1
    raise ArithmeticError("unresolved system")


if __name__ == "__main__":
    counts = Counter()
    for t, eqs, factors in systems():
        result = eliminate(eqs, factors)
        if result not in (1, 3, 5, 7):
            raise ValueError("unexpected integer consequence")
        if result in (3, 7) and eliminate(eqs, factors, result) != 1:
            raise ValueError("surviving characteristic")
        counts[t, result] += 1
    print(sorted(counts.items()), "total", sum(counts.values()))
