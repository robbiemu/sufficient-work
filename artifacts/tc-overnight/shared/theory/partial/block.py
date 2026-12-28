"""Exact rational matrix fixtures for block.md. Run next to check.py."""
from fractions import Fraction as F
from check import STATES


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return [list(v) for v in zip(*a, strict=True)]


def join(a, b):
    return [u + v for u, v in zip(a, b, strict=True)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def sub(a, b):
    return [[x-y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]


def mul(a, b):
    assert len(a[0]) == len(b)
    cols = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def product(a, b):
    return mul(a, tr(b))


def sq(a):
    return sum(x*x for row in a for x in row)


def inverse(a):
    n = len(a)
    assert all(len(v) == n for v in a)
    aug = join(a, eye(n))
    for i in range(n):
        j = next(j for j in range(i, n) if aug[j][i])
        aug[j], aug[i] = aug[i], aug[j]
        aug[i] = [x/aug[i][i] for x in aug[i]]
        for j in range(n):
            if j != i:
                aug[j] = [x-aug[j][i]*y for x, y in zip(aug[j], aug[i])]
    out = [row[n:] for row in aug]
    assert mul(a, out) == eye(n)
    return out


def middle(a, b, left, right):
    x = tr(mul(inverse(a+b), left+right))
    assert product(a, x) == left and product(b, x) == right
    return x


def projection(a):
    return mul(tr(a), mul(inverse(product(a, a)), a))


def chains(d):
    i = eye(d)
    o = scale(0, i)
    l, r = scale(0, i), scale(0, i)
    l[0][1], r[1][0] = F(1), F(-2)
    a, b, c = join(i, o), join(o, i), join(i, i)
    # Deficient d-by-d labels. A two-edge solution is allowed to lose rank.
    x = middle(a, b, o, l)
    assert product(x, x) == product(tr(l), tr(l))
    # Three edges A-X-Y-C. X_0 fails to stack invertibly, X_0+W works.
    x = join(tr(l), i)
    assert product(a, x) == l
    middle(x, c, o, r)
    # Four edges with both ends fixed at the same frame.
    middle(a, b, o, r)
    middle(b, a, l, o)
    # Two trees with the same internal label, in generic relative position.
    t = join(i, scale(2, i)) + join(scale(3, i), scale(4, i))
    ap, xp = mul(a, t), mul(x, tr(inverse(t)))
    assert product(ap, xp) == l
    for stack in (a+ap, x+xp, product(a, xp), product(ap, x)):
        inverse(stack)
    # Exact trace identities for independently oriented frames.
    unit = eye(2*d)
    p, q = projection(x), projection(ap)
    assert p == mul(p, p) == tr(p) and q == mul(q, q) == tr(q)
    assert sq(sub(p, sub(unit, q))) == 2*sq(mul(p, q))
    assert sq(sub(p, q)) == 2*sq(mul(sub(unit, p), q))
    print(f'd={d}: singular labels, inverse stacks, tree changes and projections pass')


def corners(d):
    # k=2d-1. Both d-rank active frames fit, their row spaces cannot be disjoint.
    i = eye(d)
    active = join(i, [[F(0)]*(d-1) for _ in range(d)])
    assert len(active[0]) == 2*d-1
    for n in (2, 7, 19):
        u, v = scale(F(1, n), active), scale(n, active)
        assert product(u, active) == scale(F(1, n), i)
        assert product(u, v) == product(active, active) == i
        assert product(active, v) == scale(n, i)
    print(f'd={d}: three-corner approximations at k={2*d-1} pass')


def seven_draws(d, t=10):
    # phi=2 atan(1/t). Store row frames times A and column frames divided by A
    # so all entries are rational. This cancels on products. Check original caps.
    i = eye(d)
    o = scale(0, i)
    c, s = F(t*t-1, t*t+1), F(2*t, t*t+1)
    a2 = 1 / (3*s-4*s**3)
    assert a2 >= 1
    turn = join(scale(s, i), scale(c, i)) + join(scale(-c, i), scale(s, i))
    right = join(o, i) + join(scale(-1, i), o)
    z = {0: join(i, o)}
    for v in range(1, 6):
        z[v] = mul(z[v-1], turn if 2 <= v <= 4 else right)
    z.update(dict(zip('sgtf', [z[v] for v in range(1, 5)])))
    z['h'] = z['j'] = join(o, o)
    rows = {w[1] for w in STATES}
    for x, frame in z.items():
        if x in ('h', 'j'):
            continue
        sign = 1 if x in rows else -1
        power = -1 if x in (1, 2, 3, 4) else 1
        z[x] = scale(a2**((power+sign)//2), frame)
        gram = scale(a2**(-sign), product(z[x], z[x]))
        assert gram == scale(a2**power, i)
    l1 = sum(F(w,10)*sq(sub(product(z[x], z[y]), scale(u, i)))
             for w, x, y, _, u, _ in STATES)
    l2 = sum(F(w,10)*sq(sub(product(z[x], z[y]), scale(u, i)))
             for w, x, _, y, _, u in STATES)
    assert l2 == 0 and l1 == F(3*d, 10)*(s/a2)**2
    print(f'd={d}: exact L2=0, constructed A^8 L1={float(a2**4 * l1):.12f}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for d in (2, 3):
        chains(d)
        corners(d)
        seven_draws(d)
