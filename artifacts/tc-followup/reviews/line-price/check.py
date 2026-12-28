"""Independent exact checks in Q(sqrt(2)). Run with python3.11 -B."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import total_ordering
from itertools import product


@total_ordering
@dataclass(frozen=True, eq=False)
class Quad:
    a: F = F(0)
    b: F = F(0)

    def __add__(self, y):
        y = quad(y)
        return Quad(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = quad(y)
        return Quad(self.a*y.a + 2*self.b*y.b, self.a*y.b + self.b*y.a)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = quad(y)
        z = self * Quad(y.a, -y.b)
        norm = y.a*y.a - 2*y.b*y.b
        return Quad(F(z.a, norm), F(z.b, norm))

    def __rtruediv__(self, y):
        return quad(y) / self

    def __eq__(self, y):
        y = quad(y)
        return (self.a, self.b) == (y.a, y.b)

    def __lt__(self, y):
        z = self - y
        if z.b < 0:
            return z.a < 0 or z.a*z.a < 2*z.b*z.b
        return z.a < 0 and z.a*z.a > 2*z.b*z.b

    def __abs__(self):
        return -self if self < 0 else self

    def __str__(self):
        return f"{self.a} + ({self.b}) sqrt(2)" if self.b else str(self.a)


def quad(x):
    return x if isinstance(x, Quad) else Quad(F(x))


root = Quad(F(0), F(1))
h = root / 2
c, sn = F(24, 25), F(7, 25)
e = h * (c + sn)
P, Q = h*(c-sn), sn
assert c*c + sn*sn == 1 and P*c + Q*e == h


def grams():
    # Accumulate every integer Gram for two four-vectors in [-2,2].
    rows = [(a*a, b*b, a*b) for a, b in product(range(-2, 3), repeat=2)]
    states = {(0, 0, 0)}
    for _ in range(4):
        states = {(i+a, j+b, k+d) for i, j, k in states for a, b, d in rows}
    return states


def support(states, s, t, p=P, q=Q, H=None):
    # Maximize over every common orthogonal placement by nuclear norm.
    # Bound its square by rhs^2, moving the Gram radical to the right.
    assert 0 <= p <= (1+root)*s and 0 <= q <= (1+root)*t
    if H is None:
        H = h-s-t
    cross = 2*h*p*q
    ties = []
    for a, b, d in states:
        det = a*b-d*d
        rhs = H+s*a+t*b
        margin = rhs*rhs - p*p*a - q*q*b - cross*d
        assert det >= 0 and rhs >= 0 and margin >= 0
        gap = margin*margin - cross*cross*det
        assert gap >= 0
        if gap == 0:
            ties.append((a, b, d))
    print("Tight integer Grams", sorted(ties))
    return H


def transpose(a):
    return [list(row) for row in zip(*a, strict=True)]


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(r, col, strict=True)) for col in cols] for r in a]


def eye(m, n):
    return [[int(i == j) for j in range(n)] for i in range(m)]


def check_gauge(l, x, y, b):
    # A has rank 3 in ambient dimension 4. Start with the three forced rows.
    g = mul(transpose(l), x)[:3]
    u, v = b[0]
    w = b[1][1]
    left = mul([[F(1)/u, -v/(u*w)], [0, F(1)/w]], g[:2])
    assert mul(left, y) == eye(2, 2)
    # The last six rows reduce to coordinate rows by subtracting combinations
    # of the first two. The unused pivots 0, 4 and 8 certify invertibility.
    for j, target in zip((1, 2, 3, 5, 6, 7), b[3:], strict=True):
        extra = mul([[a-bj for a, bj in zip(target, y[j], strict=True)]], left)[0]
        g.append([a + int(i == j) for i, a in enumerate(extra)])
    a = eye(3, 9) + [[0]*9]
    assert mul(mul(l, a), g) == x and mul(g, y) == b
    assert [[row[j] for j in (0, 4, 8)] for row in x[:3]] == [
        [F(1, 2), 0, 0], [0, F(1, 2), 0], [0, 0, 1]]


def lift(l, z, b, target):
    assert mul(l, transpose(l)) == eye(4, 4)
    t = mul(l, target)
    cuts = [0, 1]
    for i, j in product(range(2), repeat=2):
        a, n = abs(t[i][j]), z[i][j]
        assert a <= 1 and n*t[i][j] >= 0
        cuts.append(abs(2*a-1) if n else a)
    cuts.sort()
    law = []
    for lo, hi in zip(cuts, cuts[1:]):
        if lo == hi:
            continue
        for bit in (0, 1):
            # One bit for all four pairs and one shared threshold interval.
            u = [[0]*9 for _ in range(4)]
            u[2][8] = 1
            v = [[0, 0] for _ in range(9)]
            for i, j in product(range(2), repeat=2):
                start = 4*i
                u[i][start+bit] = u[i][start+2+bit] = 1
                a, n = t[i][j], z[i][j]
                if n:
                    v[start+bit][j] = n
                    v[start+1-bit][j] = n * int(lo < 2*abs(a)-1)
                    v[start+3-bit][j] = -n * int(lo < 1-2*abs(a))
                elif lo < abs(a):
                    v[start+1-bit][j] = v[start+3-bit][j] = 1 if a > 0 else -1
            assert mul(u, v) == z
            law.append((quad(hi-lo)/2, u, v))
    assert sum(p for p, _, _ in law) == 1

    def means(which, m, n):
        center = [[sum(atom[0]*atom[which][i][j] for atom in law)
                   for j in range(n)] for i in range(m)]
        for atom in law:
            for i, j in product(range(m), range(n)):
                a, value = center[i][j], atom[which][i][j]
                assert abs(a) <= 1 and value in (-1, 0, 1) and abs(value-a) < 1
        return center

    x, y = means(1, 4, 9), means(2, 9, 2)
    assert mul(x, y) == t
    check_gauge(l, x, y, b)
    return mul(transpose(l), z)


def replay(d1, d2, single1=0, single2=0, arc=0, long1=0, long2=0, zero=0):
    target = [[d1, d2*h], [0, d2*h], [0, 0], [0, 0]]
    b = target[:3] + [[i, 7-i] for i in range(1, 7)]
    modes = [
        (single1, 1, 0, [[1, 0], [0, 0]]),
        (single2, h, h, [[0, 1], [0, 0]]),
        (long1, h, h, [[1, 1], [-1, 0]]),
        (long2, 1, 0, [[1, 1], [0, 1]]),
        (arc*F(1, 2), c, sn, [[1, 1], [0, 0]]),
        (arc*F(1, 2), c, -sn, [[1, 0], [0, 1]]),
        (zero, 1, 0, [[0, 0], [0, 0]])]
    law = []
    for p, co, si, rows in modes:
        assert p >= 0
        if p == 0:
            continue
        l = [[co, si, 0, 0], [-si, co, 0, 0]] + eye(4, 4)[2:]
        law.append((p, lift(l, rows + [[0, 0], [0, 0]], b, target)))
    assert sum(p for p, _ in law) == 1 and len(law) <= 7
    for i, j in product(range(4), range(2)):
        assert sum(p*w[i][j] for p, w in law) == target[i][j]
    loss = [sum(p*(w[i][j]-target[i][j])*(w[i][j]-target[i][j])
                for p, w in law for i in range(4)) for j in range(2)]
    print(f"Lengths {d1}, {d2} with {len(law)} modes give {loss[0]} and {loss[1]}")
    return loss


def run():
    states = grams()
    print(f"{5**8} integer pairs yield {len(states)} distinct Grams")
    for other in (0, 1, 1+root):
        print(f"First multiplier capped, second {other}")
        support(states, 1, 1, 1+root, other, root+max(0, other-1))
    print("Scalar checks use m=4, rank=3, width=9 and 108 scalar bits")
    for d in (F(1, 3), F(2, 3), F(1)):
        N = d-d*d
        p = 2*d-1
        if p < 0:
            assert replay(d, d, d, d, zero=-p) == [N, N]
            continue
        assert replay(d, d, 1-d, d-p/root, long1=p/root) == [N+(root-1)*p, N]
        if d == 1:
            assert root*p > d
            s, t = c-h, e-h
            L = 1+root-c-e
            a, b = (1-c)/L, (1-e)/L
            z = (root-1)/L
            loss = replay(d, d, arc=z, long1=a, long2=b)
            assert loss == [a, b]
            assert L < c+e-1 and 1/(c+e-1) > 1
        else:
            assert root*p <= d
            s, t = h-Q, h-P
            z = p/(c+e-1)
            loss = replay(d, d, d-z*c, d-z*e, arc=z)
            assert loss == [N+z*(1-c), N+z*(1-e)]
        H = support(states, s, t)
        assert s*(loss[0]+d*d) + t*(loss[1]+d*d) == P*d+Q*d-H
    # One long pair, one single and the split arc. Try both task orders.
    d = F(1, 2)
    for first in (True, False):
        u, v = (c, e) if first else (e, c)
        z = d*(root-1)/(1-u+v*(root-1))
        long = d-z*v
        single = 1-z-long
        if first:
            d1, d2, s, t = 1, d, c-h, h-P
            loss = replay(d1, d2, single1=single, arc=z, long1=long)
            assert loss == [long, d-d*d+(1-e)*z]
        else:
            d1, d2, s, t = d, 1, h-Q, e-h
            loss = replay(d1, d2, single2=single, arc=z, long2=long)
            assert loss == [d-d*d+(1-c)*z, long]
        H = support(states, s, t)
        assert s*(loss[0]+d1*d1) + t*(loss[1]+d2*d2) == P*d1+Q*d2-H
    print("All exact comparisons passed.")


if __name__ == "__main__":
    run()
