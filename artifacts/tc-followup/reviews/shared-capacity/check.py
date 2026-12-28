"""Rational checks of the signed slot and both two-mode constructions."""

from fractions import Fraction as F
from itertools import product
from math import ceil, prod


def tr(matrix):
    return tuple(zip(*matrix, strict=True))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def mul(x, y):
    return tuple(tuple(dot(row, column) for column in tr(y)) for row in x)


def scaled(c, x):
    return tuple(c * a for a in x)


def axis(n, j):
    return tuple(int(i == j) for i in range(n))


def kernel(matrix):
    """Compute a basis of the right kernel over the rationals."""
    rows = [tuple(map(F, row)) for row in matrix]
    pivots = []
    n = len(rows[0])
    for j in range(n):
        i = len(pivots)
        h = next((h for h in range(i, len(rows)) if rows[h][j]), None)
        if h is None:
            continue
        rows[i], rows[h] = rows[h], rows[i]
        rows[i] = scaled(1 / rows[i][j], rows[i])
        for h in range(len(rows)):
            if h != i:
                rows[h] = tuple(x - rows[h][j] * y for x, y in zip(rows[h], rows[i]))
        pivots.append(j)
    for j in range(n):
        if j not in pivots:
            vector = list(axis(n, j))
            for i, pivot in enumerate(pivots):
                vector[pivot] = -rows[i][j]
            yield tuple(vector)


def adjacent(centers):
    choices = [((1 - abs(c), 0), (abs(c), 1 if c > 0 else -1)) for c in centers]
    for event in product(*choices):
        p = prod(a for a, _ in event)
        if p:
            yield p, tuple(v for _, v in event)


def checked(x, y, events):
    """Store slot columns of X and rows of Y. Check all draws in the block."""
    centers = tuple(v for slot in x + y for v in slot)
    assert all(abs(v) <= 1 for v in centers)
    means = [0] * len(centers)
    outputs = set()
    mass = 0
    for probability, u, v in events:
        assert probability >= 0
        if not probability:
            continue
        mass += probability
        values = tuple(value for slot in u + v for value in slot)
        for i, (c, value) in enumerate(zip(centers, values, strict=True)):
            assert value in (-1, 0, 1) and (not value or value * c > 0)
            means[i] += probability * value
        outputs.add(mul(tr(u), v))
    assert mass == 1 and tuple(means) == centers and len(outputs) == 1
    return x, y, outputs.pop()


def zero_block(x, y):
    events = [(F(p, 2), (u,), ((0,) * len(y),)) for p, u in adjacent(scaled(2, x))]
    events += [(F(p, 2), ((0,) * len(x),), (v,)) for p, v in adjacent(scaled(2, y))]
    return checked((x,), (y,), events)


def unit(x, y, i, j, s, sign):
    """The two-group deterministic unit of the reviewed argument."""
    assert x[i] == y[j] == 1 and s >= 2
    xc = scaled(F(1, s), x)
    yc = scaled(F(sign, s), y)
    events = []
    for h in range(s):
        for pu, u in adjacent(xc[:i] + (0,) + xc[i+1:]):
            for pv, v in adjacent(yc[:j] + (0,) + yc[j+1:]):
                columns = tuple(u[:i] + (int(l == h),) + u[i+1:] for l in range(s))
                rows = tuple(v[:j] + (sign * int(l == h),) + v[j+1:] for l in range(s))
                second = tuple(scaled(-1, row) for row in rows[-1:] + rows[:-1])
                events.append((F(pu * pv, s), columns * 2, rows + second))
    block = checked((xc,) * (2*s), (yc,) * s + (scaled(-1, yc),) * s, events)
    assert block[2] == tuple(scaled(sign * a, axis(len(y), j)) for a in axis(len(x), i))
    assert not any(any(row) for row in mul(tr(block[0]), block[1]))
    return block


def active(t, c, p):
    g1, g2 = t * (c*c + t), t*c * (1 - t)
    d, delta = g1 + g2, t*t * (1 - t)
    events = []
    q = (p*d - 1) / (p - 1)
    for j in range(p):
        for prob, extra in ((1-q, 0), (q, 1)):
            u = tuple((int(l == j), 0) for l in range(p))
            v = tuple((1, 1, 1 if l == j else extra) for l in range(p))
            events.append((prob / p, u, v))
    yield checked(((F(1, p), 0),) * p, ((1, 1, d),) * p, events)

    extra = 2 * (g2 + delta)
    events = []
    for order in (1, -1):
        for prob, weight, bit in ((extra, -1, 0), (g2, 0, 1), (1-extra-g2, 0, 0)):
            u = ((-1, 1), (weight, 0))
            v = ((0, 1, 0), (0, 0, bit))
            events.append((prob / 2, u[::order], v[::order]))
    yield checked((((-1-extra)/2, F(1, 2)),) * 2, ((0, F(1, 2), g2/2),) * 2, events)
    for sigma in (-1, 1):
        x = (F(-1, 2) + (1-sigma)*delta, g1-F(1, 2)-sigma*g2)
        yield zero_block(x, scaled(F(1, 2), (sigma, 1, sigma*g1 + g2)))


def inactive(t, c):
    events = []
    for order in (1, -1):
        for prob, bit in ((1 - 2*t*c, 0), (2*t*c, 1)):
            u = ((1, 0), (0, 0))
            v = ((1, 0, 0), (1, 0, bit))
            events.append((prob / 2, u[::order], v[::order]))
    yield checked(((F(1, 2), 0),) * 2, ((1, 0, t*c),) * 2, events)
    for _ in range(2):
        yield zero_block((0, t), (0, F(1, 2), t/2))


def padded(t, c, on, target):
    """The 21-slot case with an extra direction in the kernel of A."""
    for i in range(2):
        for _ in range(4):
            yield zero_block(scaled(F(1, 2), axis(2, i)), scaled(F(1, 2), target[i]))
    x, y = ((0, 0),), ((0, 0, 1, 1),)
    yield checked(x, y, [(1, x, y)])
    graph = (t*(c*c + t), t*c*(1-t)) if on else (t*c, t)
    yield unit((1, 0), (1, 0, 0, graph[0]), 0, 0, 2, 1)
    if on:
        yield unit((0, 1), (0, 1, 0, graph[1]), 1, 1, 2, 1)
        yield unit((1, 0), (0, 0, 1, 1), 0, 3, 2, 1)


def verify(t, c, extra=False):
    assert t*t + c*c == 1 and 0 < t <= F(1, 2)
    g1, g2 = t*(c*c + t), t*c*(1-t)
    d = g1 + g2
    p = ceil(1/d)
    k = 21 if extra else p+4
    n = 4 if extra else 3
    b = ((1, 0) + (0,)*extra + (t*c,), (0, t) + (0,)*extra + (t*t,))
    b += ((0, 0, 1, 1),)*extra + ((0,)*n,)*(k-2-extra)
    means = [[0]*n for _ in range(2)]
    losses = [0, 0]
    for on, probability in ((True, t), (False, 1-t)):
        left = ((c, t), (-t, c)) if on else ((1, 0), (0, 1))
        right = tuple(row + (0,)*(n-2) for row in left) + tuple(axis(n, j) for j in range(2, n))
        rotated = mul(b, tr(right))
        target = mul(left, rotated[:2])
        if extra:
            blocks = list(padded(t, c, on, target))
        else:
            blocks = list(active(t, c, p) if on else inactive(t, c))
        columns = sum((x for x, _, _ in blocks), ())
        rows = sum((y for _, y, _ in blocks), ())
        assert len(columns) == len(rows) <= k
        x = tr(columns + ((0, 0),)*(k-len(columns)))
        y = rows + ((0,)*n,)*(k-len(rows))
        assert mul(x, y) == target
        # Construct an actual invertible gauge with X=LAG and GY=B R^T.
        gauge = mul(tr(left), x) + (axis(k, 8),)*extra + tuple(kernel(tr(y)))
        assert len(gauge) == k and not list(kernel(gauge))
        assert mul(gauge, y) == rotated and mul(left, gauge[:2]) == x
        z = tuple(tuple(sum(o[i][j] for _, _, o in blocks) for j in range(n)) for i in range(2))
        restored = mul(mul(tr(left), z), right)
        for i, j in product(range(2), range(n)):
            means[i][j] += probability * restored[i][j]
            losses[int(j == n-1)] += probability * (restored[i][j] - b[i][j])**2
    assert tuple(map(tuple, means)) == b[:2] and losses == [t-t*t]*2
    if extra:
        assert 2*k*t == F(7056, 7057) < 1
        print(f"same products at k={k}, eta=0 obstruction {2*k*t}, eta=1 both losses {losses[0]}")
    else:
        factor = max(d, (1+g1-g2)/2)/g2
        lower = ceil((1+(1+g2)/factor)/d)
        assert p <= lower <= k
        print(f"t={t}, width bounds [{lower},{k}], both losses {losses[0]}")


for sign in (1, -1):
    unit((1, F(-3, 2)), (F(-7, 3), 1, F(2, 3)), 0, 1, 3, sign)
print("s=3, mixed signs, both deterministic units and all scalar laws passed")
for t, c in ((F(5, 13), F(12, 13)), (F(20, 101), F(99, 101)), (F(32, 257), F(255, 257))):
    verify(t, c)
verify(F(168, 7057), F(7055, 7057), extra=True)

t = F(1, 16)
lo, hi = F(998, 1000), F(999, 1000)
assert lo**2 < 1-t*t < hi**2
g1 = t*(1-t*t+t)
l, u = t*lo*(1-t), t*hi*(1-t)
assert g1+u < (1+g1-u)/2
lower = (1+2*l*(1+l)/(1+g1-l))/(g1+u)
assert lower == F(1694914784, 188227829) > 9
assert ceil(1/(g1+l)) == ceil(1/(g1+u)) == 9
print(f"t={t}, width bounds [10,13], lower before ceiling at least {lower}")
