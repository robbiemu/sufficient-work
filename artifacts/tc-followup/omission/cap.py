"""Certify the sign of the worst centered cosine when one row moves.

All input dots are integers in units 2^-192. A floating search only proposes
a multiplier. The sign check uses integer intervals. Stop on a tie or a
degeneracy of the linear support problem, without granting an approval.
"""
from math import isqrt, sqrt
from typing import NamedTuple


class I:
    H = 1 << 144
    __slots__ = ("l", "h")

    def __init__(self, low, high=None):
        self.l, self.h = low, low if high is None else high
        assert type(low) is int and type(self.h) is int and low <= self.h

    @classmethod
    def ratio(cls, a, b):
        assert b > 0
        return cls(a*cls.H//b, -(-a*cls.H//b))

    def __float__(self):
        return (self.l+self.h)/(2*self.H)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        return I(self.l+other.l, self.h+other.h)

    def __sub__(self, other):
        return I(self.l-other.h, self.h-other.l)

    def __rsub__(self, other):
        assert type(other) is int
        return I(other*self.H-self.h, other*self.H-self.l)

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.l*other, self.h*other
            return I(min(a, b), max(a, b))
        p = (self.l*other.l, self.h*other.l, self.l*other.h, self.h*other.h)
        return I(min(p)//self.H, -(-max(p)//self.H))

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert other.l > 0
        lo = self.l*self.H//(other.h if self.l >= 0 else other.l)
        hi = -((-self.h*self.H)//(other.l if self.h >= 0 else other.h))
        return I(lo, hi)

    def root(self):
        assert self.l >= 0
        return I(isqrt(self.l*self.H), isqrt(self.h*self.H)+1)

    def sign(self):
        assert self.l > 0 or self.h < 0, "undecided interval"
        return 1 if self.l > 0 else -1


def exact(z):
    return I.ratio(z, 1 << 192)


class Data(NamedTuple):
    xx: int
    yy: int
    xy: int        # constant full dots with the missing hidden entry zero
    aa: int
    bb: int
    ab: int        # analogous hidden dots
    va: int
    vb: int        # signed hidden query against constant hidden sums
    vv: int
    rr: int
    cut: int       # signed full query numerator on the limiting other row
    den: int       # full squared norm there
    num: int       # signed visible query numerator on this row
    norm: int      # full squared norm on this row after replacement


def vector(d):
    xx, yy, xy, aa, bb, ab, va, vb, vv, rr, cut, den, num, norm = map(exact, d)
    assert (xx-aa).l > 0 and (yy-bb).l > 0 and vv.l > 0 and rr.l > 0
    t = cut*(norm/den).root()-num
    return xx, yy, xy, aa, bb, ab, va, vb, vv, rr, t


def moments(z, c, d, ra, rb):
    x, y, w = z[:3]
    rr = z[9]
    return (x + c*c*rr + 2*c*ra,
            y + d*d*rr + 2*d*rb,
            w + c*d*rr + d*ra + c*rb)


def good(x, y, w):
    assert x.l > 0 and y.l > 0
    if w.sign() < 0:
        return False
    return (25*w*w-16*x*y).sign() > 0


def axial(z, c, d, side):
    """Test u = side*r*v/||v|| with v already signed toward this branch."""
    va, vb, vv, rr, t = z[6:]
    h = side*(rr*vv).root()
    if (h-t).sign() < 0:
        return None
    return good(*moments(z, c, d, va*h/vv, vb*h/vv))


def support(z, c, d, s, inv, root, sign):
    """Minimize 10Z - 4(s X+Y/s) over a nonempty spherical cap."""
    aa, bb, ab, va, vb, vv, rr, t = z[3:]
    l, m = 5*d-4*c*s, 5*c-4*d*inv
    ll = l*l*aa+2*l*m*ab+m*m*bb
    la, lb, lv = l*aa+m*ab, l*ab+m*bb, l*va+m*vb
    scale = root(rr/ll)
    if sign(-lv*scale-t) > 0:
        ra, rb = -la*scale, -lb*scale
    else:
        h = t/vv
        perp = root((rr-t*h)/(ll-lv*lv/vv))
        ra, rb = h*va-perp*(la-va*lv/vv), h*vb-perp*(lb-vb*lv/vv)
    return moments(z, c, d, ra, rb)


def trial(z, c, d):
    f = tuple(map(float, z))
    a, b = 2.**-32, 2.**32
    for _ in range(64):
        t = sqrt(a*b)
        x, y, _ = support(f, c, d, t, 1/t, sqrt, lambda v: v)
        if y > t*t*x:
            a = t
        else:
            b = t
    return t.as_integer_ratio()


def certify(z, c, d):
    """Use a strict feasible failure or a positive lower bound. No ties here."""
    vv, rr, t = z[8:]
    if ((rr*vv).root()-t).sign() < 0:
        return "empty"
    a, b = trial(z, c, d)
    s, inv = I.ratio(a, b), I.ratio(b, a)
    x, y, w = support(z, c, d, s, inv, I.root, I.sign)
    assert x.l > 0 and y.l > 0
    if (10*w-4*(s*x+inv*y)).l > 0:
        return "safe"
    assert not good(x, y, w), "inconclusive multiplier"
    return "failure"
