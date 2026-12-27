"""Strict rational certificates for a fixed pair with k=16, n=64 and rho=.8.

Floats suggest scalar trials only. Every resulting assertion below is checked
in fractions. Roots bound residual lengths, not final margins.
"""
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"span"))
from diagnostic import dot, matvec, psd_solver, root_bound, quadratic


RHO = Q(4, 5)
K = 1 - RHO**2
A, B = Q(3, 4), Q(1, 4)
ZERO = (Q(),)*3
ROUND = 1 << 36


def linear(x, y, z):
    return tuple(a+y*b for a, b in zip(x, z, strict=True))


def combine(c, rows):
    return tuple(dot(c, x) for x in zip(*rows, strict=True))


def weights(first, second):
    ix, iy = set(first), set(second)
    assert len(ix) == len(iy) == 16 and min(ix | iy) >= 0 and max(ix | iy) < 64
    return tuple(tuple(A if i in ids else -B for i in range(64)) for ids in (ix, iy))


def suggest(x, y, z, u, v, w):
    """Take L=0 and opposite switching sums. Advisory, no decisions made."""
    x, y, z, u, v, w = map(float, (x, y, z, u, v, w))
    lo, hi = 1e-6, 1e6
    for _ in range(85):
        t = (lo+hi)/2
        a, b = 1-.8*t, 1-.8/t
        r = (.75*a-.25*b)*v - (.75*b-.25*a)*w
        if a+b > 0:
            h = max(-u, min(u, -r/(a+b)))
        else:
            h = -u if r >= 0 else u
        x2, y2 = x+(h+.75*v+.25*w)**2, y+(h-.25*v-.75*w)**2
        if x2*t*t < y2:
            lo = t
        else:
            hi = t
    return Q(round(t*ROUND), ROUND), Q(round(h*ROUND), ROUND)


def exact_pair(x, y, z, lo, hi, c, d):
    """Classify by either a lower bound or a feasible adverse angle.

    All sums here are k times the centered means, so a=3/4 and b=1/4.
    """
    if x <= 0 or y <= 0:
        return dict(answer="unknown", reason="zero projection"), Q(1)
    v = [i for i in range(64) if c[i] > d[i]]
    w = [i for i in range(64) if c[i] < d[i]]
    common = [i for i in range(64) if c[i] == d[i]]

    def ends(length):
        return (sum(abs(c[i])*length[i] for i in common),
                sum((length[i] for i in v), Q()), sum((length[i] for i in w), Q()))

    l, vl, wl = ends(lo)
    u, vu, wu = ends(hi)
    # Any |h| in [lower,l] can be supplied by the common rows.
    lower = max(Q(), max((abs(c[i])*(hi[i]+lo[i])-l for i in common), default=Q()))
    t, suggested = suggest(x, y, z, u, vu, wu)
    assert t > 0
    a, b = 1-RHO*t, 1-RHO/t
    r = (A*a-B*b)*vu - (A*b-B*a)*wu
    if a+b > 0:
        h = max(-u, min(u, -r/(a+b)))
    else:
        h = -u if r >= 0 else u
    # This enlarges ALL THREE intervals to balls of outward radii.
    i, j = h+A*vu+B*wu, h-B*vu-A*wu
    bound = 2*(z+i*j)-RHO*(t*(x+i*i)+(y+j*j)/t)
    rec = dict(scalar=str(t), L_zero=not lower, margin_lb=float(bound))
    if bound >= 0:
        return dict(answer="guaranteed", **rec), t
    if lower <= l:
        h = max(lower, min(l, abs(suggested)))*(-1 if suggested < 0 else 1)

        def sqmin(i, j):
            return min(i*i, j*j) if i*j > 0 else Q()

        # Align positive v and negative w. Supply the common sum h on that line.
        ia, ib = h+A*vl+B*wl, h+A*vu+B*wu
        ja, jb = h-B*vu-A*wu, h-B*vl-A*wl
        xmin, ymin = x+sqmin(ia, ib), y+sqmin(ja, jb)
        zmax = z+max(r*s for r in (ia, ib) for s in (ja, jb))
        if zmax < 0 or zmax*zmax < RHO**2*xmin*ymin:
            return dict(answer="adverse", common=str(h), **rec), t
    return dict(answer="unknown", **rec), t


def ceil(x):
    return -((-x.numerator)//x.denominator)


def grid(x):
    return Q(round(x*ROUND), ROUND)


class Gram:
    def __init__(self, dots, norms, gram, tolerance=Q(0)):
        self.n = tuple(map(Q, norms))
        self.d = tuple(tuple(map(Q, row)) for row in dots)
        self.g = tuple(tuple(map(Q, row)) for row in gram)
        assert len(self.n) == len(self.d) == 64 and len(self.g) == 4
        assert all(len(r) == 4 for r in self.d+self.g)
        assert self.g == tuple(zip(*self.g)) and tolerance >= 0
        self.e = Q(tolerance)
        self.solver = psd_solver(self.g)
        self.ok = False
        if not self.solver:
            return
        self.fits = [self.solver(r) for r in self.d]
        if any(matvec(self.g, w) != d for w, d in zip(self.fits, self.d)):
            return
        r2 = [n-dot(d, w) for n, d, w in zip(self.n, self.d, self.fits)]
        if min(r2) < 0:
            return
        self.lo = [root_bound(t, upper=False) for t in r2]
        self.hi = [root_bound(t, upper=True) for t in r2]
        self.ok = True
        self.w = [tuple(map(grid, w)) for w in self.fits]
        if self.e:
            diag = [self.g[i][i] for i in range(4)]
            self.errors = [[self.e*root_bound(a*b, upper=True) for b in diag]
                           for a in list(self.n)+diag]

    def exact(self, c, d, visible=ZERO):
        if not self.ok:
            return dict(answer="unknown", reason="moments"), Q(1)
        px, py = combine(c, self.fits), combine(d, self.fits)
        sx, sy = combine(c, self.d), combine(d, self.d)
        x, y, z = dot(sx, px)+visible[0], dot(sy, py)+visible[1], dot(sx, py)+visible[2]
        return exact_pair(x, y, z, self.lo, self.hi, c, d)

    def support(self, c, d, lam, visible=ZERO):
        """One affine lower support, priced jointly against the input boxes."""
        assert self.ok and self.e > 0 and Q(1, 2) < lam < 2
        a, b = 1-RHO*lam, 1-RHO/lam
        coeff = [a*x+b*y for x, y in zip(c, d)]
        flip = [x-y for x, y in zip(c, d)]
        rows = [i for i in range(64) if flip[i]]
        u, t = combine(coeff, self.w), combine(flip, self.w)
        lengths = {i: max(self.hi[i], Q(1, ROUND)) for i in rows}
        total = sum(lengths.values())
        mu = {i: Q(ceil(ROUND*total/lengths[i]), ROUND) for i in rows}
        assert all(mu[i]*lengths[i] >= total > 0 for i in rows)
        # Reverse square support in the sum, weighted Cauchy in the difference.
        out = ((a*a-K)*visible[0]+(b*b-K)*visible[1]+2*(a*b+K)*visible[2])
        out -= K*sum(mu[i]*(1+self.e)*self.n[i] for i in rows)
        for i, s in enumerate(coeff):
            for j in range(4):
                v = s*u[j]
                if i in mu:
                    v += K*(mu[i]*self.w[i][j]-flip[i]*t[j])
                out += 2*(v*self.d[i][j]-abs(v)*self.errors[i][j])
        for j in range(4):
            for k in range(4):
                v = -u[j]*u[k]+K*(t[j]*t[k]-sum(
                    mu[i]*self.w[i][j]*self.w[i][k] for i in rows))
                out += v*self.g[j][k]-abs(v)*self.errors[64+j][k]
        return out

    def decide(self, first, second, visible=ZERO):
        c, d = weights(first, second)
        z, lam = self.exact(c, d, visible)
        if not self.ok or not self.e:
            return z
        for t in dict.fromkeys([max(Q(501, 1000), min(Q(1999, 1000), lam)), Q(1)]):
            margin = self.support(c, d, t, visible)
            if margin > 0:
                assert z["answer"] != "adverse"
                return dict(exact=z, box="guaranteed", trial=str(t), bound=float(margin))
        return dict(exact=z, box="adverse" if z["answer"] == "adverse" else "unknown")
