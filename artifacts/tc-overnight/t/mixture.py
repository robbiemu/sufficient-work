"""Exact decisions about a continuum and equally spaced finite mixture candidates.

The Gram order is validation, first endpoint and second endpoint. Inputs can
be rational numbers or finite Python floats, interpreted as exact dyadics.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import combinations


def sgn(x):
    return int(x > 0) - int(x < 0)


@dataclass(frozen=True)
class Score:
    a: F
    b: F
    c: F
    d: F
    e: F

    @classmethod
    def from_gram(cls, rows):
        (v, a, z), (r, c, f), (s, g, w) = tuple(tuple(map(F, row)) for row in rows)
        b, d, e = z-a, f-c, w+c-2*f
        det = c*e-d*d
        if a != r or z != s or f != g or c <= 0 or det <= 0 or v <= 0:
            raise ValueError("asymmetric, zero query or dependent endpoints")
        if v*det < e*a*a - 2*d*a*b + c*b*b:
            raise ValueError("indefinite Gram")
        return cls(a, b, c, d, e)

    def signature(self):
        a, b, c, d, e = self.a, self.b, self.c, self.d, self.e
        lo, slope = b*c-a*d, b*d-a*e
        hi = lo+slope
        if not (lo or hi):
            return ("constant",)
        if lo >= 0 and hi >= 0:
            return ("increasing",)
        if lo <= 0 and hi <= 0:
            return ("decreasing",)
        r = -lo/slope
        eta = (d+e*r)/(c+2*d*r+e*r*r)
        return "peak" if lo > 0 else "valley", r, eta

    def compare(self, t, u):
        """Sign of score(t) - score(u), including true score ties."""
        t, u = F(t), F(u)
        p, q = self.a+self.b*t, self.a+self.b*u
        if sgn(p) != sgn(q):
            return sgn(p-q)
        left = self.c+2*self.d*t+self.e*t*t
        right = self.c+2*self.d*u+self.e*u*u
        return sgn(p)*sgn(p*p*right-q*q*left)

    def order(self, n):
        # Python's stable sort puts the smaller initial index first on ties.
        grid = [F(i, n-1) for i in range(n)]
        return sorted(range(n), key=cmp_to_key(lambda i, j: self.compare(grid[j], grid[i])))

    def side(self, n, k):
        """Sign of selected mean minus the population mean, before ranking."""
        if not 0 < k < n:
            raise ValueError("need a proper nonempty selection")
        shape = self.signature()[0]
        if shape == "constant" or shape == "decreasing":
            return -1
        if shape == "increasing":
            return 1
        valley = shape == "valley"
        m = n-k if valley else k
        # A valley uses the complement, minimizing and discarding larger IDs first.
        def moves_right(i):
            better = self.compare(F(i+m, n-1), F(i, n-1))
            return better <= 0 if valley else better > 0
        p, odd = divmod(n-m, 2)
        if moves_right(p):
            side = 1
        elif odd or not moves_right(p-1):
            side = -1
        else:
            side = 0
        return -side if valley else side


def actual_side(order, k):
    return sgn(2*sum(order[:k]) - (len(order)-1)*k)


def precheck(head, full, n=65, k=16):
    h, f = head.signature(), full.signature()
    a, b = head.side(n, k), full.side(n, k)
    return dict(signature=[[str(y) for y in x] for x in (h, f)],
                certify_order=h == f, sides=[a, b], certify_direction=a*b > 0)


def outcomes(head, full, gate, n=65, k=16):
    h, f = head.order(n), full.order(n)
    rank = {x:i for i, x in enumerate(f)}
    inv = sum(rank[i] > rank[j] for i, j in combinations(h, 2))
    hit = len(set(h[:k]) & set(f[:k]))
    a, b = (actual_side(seq, k) for seq in (h, f))
    assert [a, b] == gate["sides"] and ((a*b > 0) == gate["certify_direction"])
    assert not gate["certify_order"] or h == f
    return dict(head=h, full=f, inversions=inv, exact_order=h == f, tau=1-4*inv/(n*(n-1)),
                overlap=hit, recall=hit/k, centered=(a*b or None), offsets=[
                    str(F(sum(seq[:k]), (n-1)*k)-F(1,2)) for seq in (h, f)])
