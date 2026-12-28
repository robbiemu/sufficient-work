"""Exact checks of square completion, radial clipping and the perturbed pair."""

from fractions import Fraction as Q
from math import isqrt


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def mix(a, x, b, y):
    return tuple(a * i + b * j for i, j in zip(x, y, strict=True))


def gram(rows):
    return tuple(tuple(dot(x, y) for y in rows) for x in rows)


def identity(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


unit = Q(1, 10**12)


def lower(x):
    y = isqrt(x // unit**2) * unit
    assert y**2 <= x < (y + unit)**2
    return y


def completion():
    c, s = Q(4, 5), Q(3, 5)
    i, j, k, l, g = identity(5)
    v, w = mix(c, i, s, k), mix(c, j, s, l)
    h, t = mix(-s, i, c, k), mix(-s, j, c, l)
    assert gram((v, w, h, t, g)) == identity(5)
    u = mix(Q(12, 13), v, Q(5, 13), g)
    z = mix(Q(20, 29), w, Q(21, 29), h)
    assert gram((u, z)) == identity(2)
    # Padded M transpose in the graph frame, then its full complement.
    cols = [(dot(u, x) / 2, dot(z, x), 0) for x in (v, w, h, t, g)]
    a, b, e = identity(3)
    dual = [a, b, b, e, a]
    scales = [Q(6, 13), Q(20, 29), Q(21, 29), 0, Q(5, 26)]
    assert cols == [tuple(r * x for x in y) for r, y in zip(scales, dual)]
    C = [mix(c, x, -s, y) for x, y in zip((a, b, e), (b, e, a))]
    D = [mix(s, x, c, y) for x, y in zip((a, b, e), (b, e, a))]
    assert gram(C[:2]) == ((1, -c*s), (-c*s, 1))
    assert gram(D[:2]) == ((1, c*s), (c*s, 1))
    x, y = mix(5, C[0], -5, C[1]), mix(5, D[0], 5, D[1])
    assert dot(x, y) == -25
    assert gram(tuple(zip(*(C + D)))) == tuple(mix(2, r, 0, r) for r in (a, b, e))
    gain = (Q(12, 29) - (c + s - 1)) / 2
    assert gain == Q(1, 145)
    print(f"Before completion the left dot product is {dot(x, y)}. Price slack {gain}.")


def radial():
    # U = [p,q] makes the radial residual positive diagonal in this basis.
    z = lower(3)
    length = lower(1 + z / 4)
    assert (3 + z) / 2 * (1 - 1 / length) > Q(389, 1000)
    assert (z + unit - 1) / 2 < (lower(14) - 3) / 2
    assert (lower(14) + unit - 3) / 2 < Q(371, 1000)
    print("Radial trace cost > 389/1000. Singular cost < D(T) < 371/1000.")


def directional():
    # Active coordinates e1, e3, f2, f3. Recover the graph projector over Q.
    x, y, r, t = Q(21, 221), Q(220, 221), Q(7, 25), Q(24, 25)
    u, z = (t*y, r*y, t*x, r*x), (0, x, 0, -y)
    v, w = mix(Q(12, 13), u, Q(5, 13), z), mix(-Q(5, 13), u, Q(12, 13), z)
    assert gram((u, z)) == gram((v, w)) == identity(2)
    b = dot(v[2:], v[2:])
    a = 1 - b
    det = v[0]*w[1] - v[1]*w[0]
    # Lower left block sends v_H to a v_L and w_H to -b w_L.
    (p, q), (h, k) = [((a*v[i]*w[1] + b*w[i]*v[1]) / det,
                       (-a*v[i]*w[0] - b*w[i]*v[0]) / det) for i in (2, 3)]
    P = ((a, 0, p, h), (0, a, q, k), (p, q, b, 0), (h, k, 0, b))
    assert gram(P) == P and b == Q(1118272, 8254129)
    assert tuple(dot(row, v) for row in P) == v
    assert all(dot(row, w) == 0 for row in P)
    # These are the two remaining principal lines on the four active axes.
    common = [P[i][i] - v[i]**2 for i in range(4)]
    normal = [1 - P[i][i] - w[i]**2 for i in range(4)]
    assert sum(common) == sum(normal) == 1
    for cosine in (Q(1), Q(999, 1000)):
        mass = [x**2 + cosine**2 * (j + k) for x, j, k in zip(u, common, normal)]
        cost = sum(x**2 / lower(y) for x, y in zip(u, mass)) - 1
        cost += lower(a) + lower(b) + 2 * unit - 1
        assert cost + Q(1, 400) < Q(4, 13)
        print(f"At cos(epsilon) = {cosine} the directional shortfall exceeds 1/400.")


if __name__ == "__main__":
    completion()
    radial()
    directional()
