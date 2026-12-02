#!/usr/bin/env python3
"""Certify the 2x2 free-rotation charts and rotation-policy transitions."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, lcm

from exact_tc_c4_coupled import (
    determinant as det,
    inverse as inv,
    make_alphabet,
    multiply as mm,
    rounded as quant,
    transpose,
)


def sign(x):
    return (x > 0) - (x < 0)


def sqrt2_sign(a, b):
    sa, sb = sign(a), sign(b)
    if sa * sb >= 0:
        return sa or sb
    return sa * sign(a*a - 2*b*b)


@dataclass(frozen=True)
class K:
    """a+b√2+c√5+d√10, with rational coefficients."""

    a: F = 0
    b: F = 0
    c: F = 0
    d: F = 0

    def parts(self):
        return self.a, self.b, self.c, self.d

    def __add__(self, other):
        if not isinstance(other, K):
            return K(self.a + other, self.b, self.c, self.d)
        return K(*(x+y for x, y in zip(self.parts(), other.parts())))

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        a, b, c, d = self.parts()
        if not isinstance(other, K):
            return K(a*other, b*other, c*other, d*other)
        e, f, g, h = other.parts()
        return K(a*e + 2*b*f + 5*c*g + 10*d*h,
                 a*f + b*e + 5*(c*h + d*g),
                 a*g + c*e + 2*(b*h + d*f),
                 a*h + d*e + b*g + c*f)

    __rmul__ = __mul__

    def sign(self):
        a, b, c, d = self.parts()
        su, sv = sqrt2_sign(a, b), sqrt2_sign(c, d)
        if su*sv >= 0:
            return su or sv
        norm = sqrt2_sign(a*a + 2*b*b - 5*(c*c + 2*d*d), 2*a*b - 10*c*d)
        return su*norm


ONE, R2, R5, R10 = K(1), K(0, 1), K(0, 0, 1), K(0, 0, 0, 1)


def radical(n):
    for v, r in ((1, ONE), (2, R2), (5, R5), (10, R10)):
        factor = isqrt(n//v)
        if factor*factor*v == n:
            return factor*r
    raise ValueError(n)


def profile(z):
    return sum(k*k for k in z), abs(det(z))


def spectrum(nd):
    n, d = nd
    plus, minus = radical(n+2*d), radical(n-2*d)
    return (plus+minus)*F(1, 2), (plus-minus)*F(1, 2)


I, J, U, H = (1, 0, 0, 1), (1, 1, 1, 1), (1, 1, 1, 0), (1, 1, 1, -1)
CHARTS = (
    ((0, 0, 0, 0), (2, 0, 0, 2)),
    ((1, 0, 0, 0), (F(3, 4), 0, 0, F(3, 2))),
    ((1, 1, 0, 0), I),
    (I, (F(3, 4), 0, 0, F(3, 4))),
    (U, I),
    (J, I),
    (H, I),
    ((2, 0, 1, 0), (1, 1, 0, 1)),
    ((2, 1, 1, 0), U),
    (mm(H, U), H),
    (mm(U, U), (1, F(4, 3), F(4, 3), F(-1, 3))),
    ((2, 2, 0, 0), (1, 1, F(1, 3), F(-1, 3))),
    ((2, 0, 0, 2), H),
    ((2, 2, 1, 1), (F(2, 3), F(2, 3), F(4, 3), F(-1, 3))),
)


def aligned_parts(z):
    """K_Z(s,t)=sP+tQ, P,Q orthogonal unit singular outer products."""
    n, d = profile(z)
    if n == 2*d:
        rotation = tuple(ONE*k for k in I) if n == 0 else tuple(
            k*radical(n//2)*F(2, n) for k in z)
        p = mm(rotation, (1, 0, 0, 0))
        q = mm(rotation, (0, 0, 0, 1))
    else:
        a, b, c, e = z
        cofactor = e, -c, -b, a
        orientation = 1 if det(z) >= 0 else -1
        plus = [(x + orientation*y)*radical(n+2*d)*F(1, n+2*d) for x,y in zip(z, cofactor)]
        minus = [(x - orientation*y)*radical(n-2*d)*F(1, n-2*d) for x,y in zip(z, cofactor)]
        p = tuple((x+y)*F(1, 2) for x,y in zip(plus, minus))
        q = tuple((x-y)*F(1, 2) for x,y in zip(plus, minus))
    a, b = spectrum((n, d))
    assert tuple(a*x+b*y for x,y in zip(p,q)) == tuple(ONE*k for k in z)
    assert sum(x*x for x in p) == sum(x*x for x in q) == ONE
    assert det(p) == det(q) == K()
    assert all(v == K() for v in mm((p[0], p[2], p[1], p[3]),q))
    assert all(v == K() for v in mm(p,(q[0], q[2], q[1], q[3])))
    return p, q


def plane(a, b, c):
    """Positive rescaling to integral coefficients for exact sign computation."""
    values = [v if isinstance(v, K) else K(v) for v in (a, b, c)]
    common = lcm(*(x.denominator for v in values for x in v.parts()))
    return tuple(K(*(int(x*common) for x in v.parts())) for v in values)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def inner(x, y):
    return sum(a*b for a,b in zip(x,y))


def generators(geometry, nd):
    """Extreme rays of the homogenized closed Voronoi region, w=0 included."""
    a, b = geometry[nd]
    planes = [plane(1, -1, 0), plane(0, 1, 0), plane(0, 0, 1)]
    planes += [plane(2*(a-c), 2*(b-e), nk[0]-nd[0])
               for nk,(c,e) in geometry.items() if nk != nd]
    rays = {}
    for h, k in combinations(planes, 2):
        r = cross(h, k)
        if all(v == K() for v in r):
            continue
        signs = tuple(inner(g, r).sign() for g in planes)
        if min(signs) < 0:
            if max(signs) > 0:
                continue
            r = tuple(-v for v in r)
        # Full-dimensional pointed cones: active sets identify extreme rays.
        rays[tuple(i for i,s in enumerate(signs) if s == 0)] = r
    assert rays
    return list(rays.values())


def verify_charts(profiles):
    geometry = {profile(z): spectrum(profile(z)) for z, x in CHARTS}
    assert len(geometry) == len(CHARTS) == 14
    assert set(geometry) | {(16, 0)} == profiles
    finite = unbounded = 0
    margin = F(1, 10)
    for z, x in CHARTS:
        nd = profile(z)
        p, q = aligned_parts(z)
        y_code = quant(mm(inv(x), z))
        assert all(abs(abs(value) - F(1, 2)) >= margin for value in x)
        assert mm(quant(x), y_code) == z
        yp, yq = mm(inv(x), p), mm(inv(x), q)
        tests = []
        for code, v, w in zip(y_code, yp, yq):
            if code:
                tests.append(plane(code*v, code*w, -F(1, 2) - margin))
            else:
                tests.append(plane(v, w, F(1, 2) - margin))
                tests.append(plane(-v, -w, F(1, 2) - margin))
        rays = generators(geometry, nd)
        for r in rays:
            assert all(inner(h, r).sign() >= 0 for h in tests), (nd, r)
        f = sum(r[2].sign() > 0 for r in rays)
        u = len(rays) - f
        finite += f
        unbounded += u
        print(f'{str(nd):>8}   {f} finite vertices, {u} recession rays; Y rounds to {y_code}')
    assert (finite, unbounded) == (65, 4)
    print(f'{len(geometry)} charts, {finite} finite vertex incidences, '
          f'{unbounded} recession ray incidences, coefficient margins ≥{margin}.')


@dataclass(frozen=True)
class Bounds:
    """Rational enclosures for the square roots used in the two ray checks."""

    lo: F
    hi: F

    @classmethod
    def exact(cls, value):
        return cls(F(value), F(value))

    @classmethod
    def sqrt(cls, value):
        scale = 2**48
        lower = isqrt(value * scale**2)
        upper = lower + (lower**2 != value * scale**2)
        return cls(F(lower, scale), F(upper, scale))

    def __add__(self, other):
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bounds(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Bounds(min(products), max(products))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * Bounds(1 / other.hi, 1 / other.lo)


def verify_envelope(lines, winners, start, end):
    """For lines a - 2*x*b, check all proposed crossings and exterior endpoints."""
    two = Bounds.exact(2)
    edges = [start]
    for before, after in zip(winners, winners[1:]):
        a, b = lines[before]
        c, d = lines[after]
        edges.append((c - a) / (two * (d - b)))
    if end is not None:
        edges.append(end)
    assert all(left.hi < right.lo for left, right in zip(edges, edges[1:]))
    for i, edge in enumerate(edges):
        tied = set(winners[max(i - 1, 0):i + 1])
        a, b = lines[winners[min(i, len(winners) - 1)]]
        for key, (c, d) in lines.items():
            if key not in tied:
                assert (c - a - two * edge * (d - b)).lo > 0, (i, key)
    if end is None:
        last_slope = lines[winners[-1]][1]
        assert all((last_slope - b).lo > 0
                   for key, (_, b) in lines.items() if key != winners[-1])
    return edges


def verify_factor_chart(x, target_numerators, square, z):
    """Check affine targets divided by sqrt(square) at chart endpoints."""
    root = Bounds.sqrt(square)
    code_y = None
    for numerator in target_numerators:
        values = [Bounds.exact(v) / root for v in mm(inv(x), numerator)]
        assert all(value.hi < F(-1, 2) or value.lo > F(1, 2)
                   or F(-1, 2) < value.lo <= value.hi < F(1, 2) for value in values)
        rounded_y = quant(tuple(value.lo for value in values))
        if code_y is None:
            code_y = rounded_y
        assert code_y == rounded_y and mm(quant(x), rounded_y) == z


def verify_rays(outputs, profiles):
    scalar, sqrt = Bounds.exact, Bounds.sqrt
    plus = {(n, d): sqrt(n + 2*d) for n, d in profiles}
    minus = {(n, d): sqrt(n - 2*d) for n, d in profiles}
    free = {key: (scalar(key[0]), scalar(3)*plus[key] + scalar(2)*minus[key])
            for key in profiles}
    left_radicands = dict.fromkeys(profiles, 0)
    for z in outputs:
        n, d = profile(z)
        column_dot = z[0]*z[1] + z[2]*z[3]
        key = (n, d)
        left_radicands[key] = max(left_radicands[key], 13*n + 24*column_dot + 10*d)
    left = {key: (scalar(key[0]), sqrt(square)) for key, square in left_radicands.items()}
    verify_envelope(free, [(6, 1), (7, 1), (10, 0)], scalar(F(1, 2)), scalar(F(2, 3)))
    left_edges = verify_envelope(left, [(7, 1), (8, 0), (10, 0)],
                                 scalar(F(1, 2)), scalar(F(2, 3)))
    for i, (x, rotation, square, z) in enumerate((
        (U, (13, 2, -2, 13), 173, (2, 1, 1, 1)),
        ((F(3, 4), F(3, 4), F(1, 3), F(-1, 3)), (1, 1, -1, 1), 2, (2, 2, 0, 0)),
        ((1, 1, F(10, 9), 0), (3, 1, -1, 3), 10, (2, 2, 1, 1)),
    )):
        assert mm(rotation, transpose(rotation)) == (square, 0, 0, square)
        template = mm(rotation, (3, 2, 2, 3))
        dot = inner(template, z)
        assert dot > 0 and dot**2 == square * left_radicands[profile(z)]
        endpoints = (left_edges[i].lo, left_edges[i + 1].hi)
        verify_factor_chart(x, [tuple(c*v for v in template) for c in endpoints], square, z)
    verify_factor_chart((1, 1, F(7, 6), 0), [(F(13, 20)*v for v in (11, 9, 3, 7))],
                        10, (2, 2, 1, 1))
    saturated = {key: (scalar(key[0]) - scalar(4)*minus[key], plus[key])
                 for key in profiles if key != (16, 0)}
    edges = verify_envelope(saturated, [(10, 0), (8, 4)], scalar(F(17, 4)), None)
    assert edges[1].hi < 7
    verify_factor_chart((1, 1, 2, F(-1, 4)),
                        [mm((3, 1, -1, 3), (m, 2, 2, m)) for m in (F(17, 4), 7)],
                        10, (2, 2, 1, 1))
    print('Both rotation envelopes on the in-range ray and the saturated ray verified.')


def main():
    outputs = make_alphabet()
    profiles = {profile(z) for z in outputs}
    assert len(outputs) == 313 and sum(map(len, outputs.values())) == 6561
    verify_charts(profiles)
    verify_rays(outputs, profiles)


if __name__ == '__main__':
    main()
