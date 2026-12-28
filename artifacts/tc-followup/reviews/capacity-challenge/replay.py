"""Exact scalar laws, inverse gauges and loss checks. Run with Python 3.10+."""

from fractions import Fraction as Q
from functools import total_ordering
from itertools import pairwise, permutations, product


@total_ordering
class Quad:
    """a + b sqrt(D) for a fixed nonsquare D during each example."""

    def __init__(self, a, b=0):
        self.a, self.b = a, b

    def __add__(self, x):
        if isinstance(x, Quad):
            return Quad(self.a + x.a, self.b + x.b)
        return Quad(self.a + x, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if isinstance(x, Quad):
            return Quad(self.a*x.a + self.D*self.b*x.b, self.a*x.b + self.b*x.a)
        return Quad(self.a*x, self.b*x)

    __rmul__ = __mul__

    def __eq__(self, x):
        d = self - x
        return d.a == 0 and d.b == 0

    def __lt__(self, x):
        d = self - x
        if d.b >= 0:
            return d.a < 0 and d.a*d.a > d.D*d.b*d.b
        return d.a <= 0 or d.a*d.a < d.D*d.b*d.b

    def __abs__(self):
        return -self if self < 0 else self


half = Q(1, 2)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def tr(a):
    return tuple(zip(*a, strict=True))


def mm(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c, strict=True)) for c in tr(b)) for r in a)


def block(centers, law):
    """A slot lists its two weights then all private fields, including zeros."""
    assert sum(p for p, _ in law) == 1 and all(p >= 0 for p, _ in law)
    outputs = set()
    for p, draw in law:
        if p > 0:
            assert len(draw) == len(centers)
            outputs.add(mm(tr([s[:2] for s in draw]), [s[2:] for s in draw]))
    assert len(outputs) == 1
    for i, row in enumerate(centers):
        for j, c in enumerate(row):
            masses = tuple(sum(p for p, draw in law if draw[i][j] == v) for v in (-1, 0, 1))
            assert abs(c) <= 1 and masses == (max(-c, 0), 1-abs(c), max(c, 0))
    return centers, outputs.pop()


def quiet(row):
    """Opposite ends of one uniform draw carry weight and input fields."""
    assert all(abs(x) <= half for x in row)
    cuts = sorted([0, 1] + [abs(x) for x in row[:2]] + [1-abs(x) for x in row[2:]])
    law = []
    for a, b in pairwise(cuts):
        if a < b:
            draw = tuple(((x > 0) - (x < 0)) * (b <= abs(x) if j < 2 else a >= 1-abs(x))
                         for j, x in enumerate(row))
            law.append((b-a, (draw,)))
    return block((row,), law)


def pair(row, fixed, alternatives):
    law = [(q*half, order) for q, y in alternatives for order in ((fixed, y), (y, fixed))]
    return block((row, row), law)


def ordinary(t, c, g, p, active):
    if not active:
        yield pair((half, 0, 1, 0, t*c), (1, 0, 1, 0, 0),
                   [(2*t*c, (0, 0, 1, 0, 1)), (1-2*t*c, (0, 0, 1, 0, 0))])
        for _ in range(2):
            yield quiet((0, t, 0, half, half*t))
        return

    u, v = g
    d, delta = u+v, t*t*(1-t)
    q = (p*d-1)*Q(1, p-1)
    law = []
    for j in range(p):
        for b, r in ((0, 1-q), (1, q)):
            draw = tuple((int(i == j), 0, 1, 1, int(i == j or b)) for i in range(p))
            law.append((r*Q(1, p), draw))
    yield block(((Q(1, p), 0, 1, 1, d),)*p, law)
    yield pair((-half-v-delta, half, 0, half, half*v), (-1, 1, 0, 1, 0),
               [(2*(v+delta), (-1, 0, 0, 0, 0)), (v, (0, 0, 0, 0, 1)),
                (1-3*v-2*delta, (0,)*5)])
    for sign in (-1, 1):
        yield quiet((-half+(1-sign)*delta, u-sign*v-half, sign*half, half, (sign*u+v)*half))


def boundary(u, v):
    """Separate sharpness check for t=1/2."""
    assert u == Q(5, 8) and v*v == Q(3, 64)
    q = 2*u+v-1
    yield pair((half, 0, 1, half, u+v*half), (1, 0, 1, 1, 1),
               [(q, (0, 0, 1, 0, 1)), (1-q, (0, 0, 1, 0, 0))])
    yield pair((-half-v, u, 0, half, half*v), (-1, 1, 0, 1, 0),
               [(2*u-1, (-1, 1, 0, 0, 0)), (2*v-2*u+1, (-1, 0, 0, 0, 0)),
                (v, (0, 0, 0, 0, 1)), (1-3*v, (0,)*5)])
    yield quiet((-Q(1, 4), -2*v, half, 0, half*u))


def projected_unit(normal, i, j):
    """Use the normalized projection in W4, including its off-axis entries."""
    length2 = sum(x*x for x in normal)
    y = tuple((length2*d-normal[j]*x)/(length2-normal[j]**2)
              for x, d in zip(normal, eye(4)[j]))
    assert y[j] == 1 and sum(x*x for x in y) <= 4
    w = eye(2)[i]
    centers = tuple(tuple(half*x for x in w) + tuple(s*half*x for x in y)
                    for s in (1, 1, -1, -1))
    cuts = sorted([0, 1] + [half*abs(x) for x in y])
    law = []
    for a, b in pairwise(cuts):
        if a == b:
            continue
        other = tuple(((x > 0) - (x < 0)) * (b <= half*abs(x)) for x in y)
        for h in (0, 1):
            slots = []
            for s, pos in product((1, -1), (0, 1)):
                r = list(other)
                r[j] = int(pos == (h if s == 1 else 1-h))
                slots.append((w if pos == h else (0, 0)) + tuple(s*x for x in r))
            law.append(((b-a)*half, slots))
    return block(centers, law)


def extended(target, g, active):
    for i in range(2):
        for _ in range(4):
            yield quiet(tuple(half*x for x in eye(2)[i] + target[i]))
    row = (0, 0, 0, 0, 1, 1)
    yield block((row,), [(1, (row,))])
    normal = (-g[0], -g[1], -1, 1)
    for i, j in ([(0, 0), (1, 1), (0, 3)] if active else [(0, 0)]):
        yield projected_unit(normal, i, j)


def inverse_gauge(x, y, left, private, rotated, t):
    """Construct H=G^{-1} columnwise. Non-pivot coordinates certify independence."""
    k, n = len(y), len(private)
    scale = (1, 1/t, 1)
    first = [tuple(scale[i]*a for a in col)
             for i, col in enumerate(tr(mm([r[:-1] for r in y], private)))]

    def det(i, j):
        return x[0][i]*x[1][j] - x[1][i]*x[0][j]

    r, s = next((r, s) for r, s in permutations(range(k), 2) if det(r, s) != 0)
    free = [j for j in range(k) if j not in (r, s)]
    if n == 3:
        free.remove(next(j for j in free if first[2][j] != 0))
    for j in free:
        col = [0]*k
        col[j], col[r], col[s] = det(r, s), -det(j, s), -det(r, j)
        first.append(tuple(col))
    h = tr(first)
    assert len(first) == k and mm(h, rotated) == y
    assert mm(x, h) == tuple(row + (0,)*(k-2) for row in left)


def verify(t, c, extra=False, small=False):
    assert t*t+c*c == 1 and 0 < t <= half and c > 0
    u, v = t*(c*c+t), t*c*(1-t)
    d = u+v
    p = next(k for k in range(2, 64) if k*d >= 1)
    lower = next(k for k in range(p, p+5)
                 if (k*d-1)*max(d, half*(1+u-v)) >= v*(1+v))
    k = 21 if extra else p+4-int(small)
    n = 3 if extra else 2
    b = ((1, 0) + (0,)*extra + (t*c,), (0, t) + (0,)*extra + (t*t,))
    b += ((0, 0, 1, 1),)*extra + ((0,)*(n+1),)*(k-n)
    means, losses = [[0]*(n+1) for _ in range(2)], [0, 0]
    for active, prob in ((False, 1-t), (True, t)):
        l = ((c, t), (-t, c)) if active else eye(2)
        private = tuple(r + (0,)*extra for r in l) + ((0, 0, 1),)*extra
        right = tuple(r + (0,) for r in private) + (eye(n+1)[-1],)
        assert mm(l, tr(l)) == eye(2) and mm(right, tr(right)) == eye(n+1)
        rotated = mm(b, tr(right))
        target = mm(l, rotated[:2])
        g = (u, v) if active else (t*c, t)
        if extra:
            blocks = list(extended(target, g, active))
        elif small and active:
            blocks = list(boundary(u, v))
        else:
            blocks = list(ordinary(t, c, g, p, active))
        rows = tuple(r for centers, _ in blocks for r in centers)
        assert len(rows) <= k
        rows += ((0,)*(n+3),)*(k-len(rows))
        x, y = tr([r[:2] for r in rows]), tuple(r[2:] for r in rows)
        assert mm(x, y) == target
        inverse_gauge(x, y, l, private, rotated, t)
        z = tuple(tuple(sum(o[i][j] for _, o in blocks) for j in range(n+1)) for i in range(2))
        w = mm(mm(tr(l), z), right)
        for i, j in product(range(2), range(n+1)):
            means[i][j] += prob*w[i][j]
            diff = w[i][j]-b[i][j]
            losses[int(j == n)] += prob*diff*diff
    assert tuple(map(tuple, means)) == b[:2] and losses == [t*(1-t)]*2
    if extra:
        h2 = (t*c)**2 + t*t
        assert h2 < 1 and (1+h2)/(2+h2) > half
        assert 2*k*t == Q(7056, 7057) < 1 and lower == 23
        print(f"t={t}  eta=0 excluded below {lower}  eta=1 attained at {k}")
    elif small:
        print(f"Separate boundary example  t={t}  attained={k}")
    else:
        print(f"t={t}  p={p}  lower={lower}  attained={k}")
    print(f"  Both modes passed all scalar laws and inverse gauges. Both losses equal {t*(1-t)}.")


def signed(n):
    for pi in permutations(range(n)):
        for signs in product((-1, 1), repeat=n):
            yield tuple(tuple(signs[i]*x for x in eye(n)[pi[i]]) for i in range(n))


def active_orbits(t, c):
    canonical = ((c, t), (-t, c))
    for n in (2, 3):
        first = eye(n)[:2]
        ext = tuple(r+(0,)*(n-2) for r in canonical) + eye(n)[2:]
        h = ((t*c,), (t,)) + ((0,),)*(n-2)
        count = 0
        for s, d in product(signed(2), signed(n)):
            l, r = mm(s, canonical), mm(d, ext)
            z = mm(mm(l, first), tr(r))
            assert mm(mm(tr(s), z), d) == first
            assert sum(abs(a) for a, in mm(r, h)) == t*(c*c+t)+t*c*(1-t)
            for r2 in (-1, 1):
                z2 = mm(l, ((r2*c,), (r2*t,)))
                assert mm(tr(s), z2) == ((r2,), (0,))
                count += 1
        print(f"First input width {n}  active signed orientations checked {count}")


for den in (2, 16):
    Quad.D = den*den-1
    verify(Q(1, den), Quad(0, Q(1, den)))
    if den == 2:
        verify(half, Quad(0, half), small=True)
verify(Q(168, 7057), Q(7055, 7057))
verify(Q(168, 7057), Q(7055, 7057), extra=True)
active_orbits(Q(168, 7057), Q(7055, 7057))
