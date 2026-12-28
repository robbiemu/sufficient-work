"""Exact polygon integration for the two specified planar decoders."""

from fractions import Fraction as F
from itertools import product


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def clip(poly, normal, offset):
    """Intersect a convex polygon with one closed half-plane."""
    result = []
    for start, end in zip(poly, poly[1:] + poly[:1]):
        a = offset - dot(start, normal)
        b = offset - dot(end, normal)
        if (a < 0) != (b < 0):
            t = a / (a - b)
            result.append(tuple(x + t * (y - x) for x, y in zip(start, end)))
        if b >= 0:
            result.append(end)
    return result


def moments(poly, direction):
    """Integrals of one, both coordinates and the squared projection."""
    area = mx = my = square = F(0)
    for i in range(1, len(poly) - 1):
        a, b, c = tri = poly[0], poly[i], poly[i + 1]
        ab = (b[0] - a[0], b[1] - a[1])
        ac = (c[0] - a[0], c[1] - a[1])
        mass = abs(det(ab, ac)) / 2
        t, u, v = [dot(point, direction) for point in tri]
        area += mass
        mx += mass * sum(point[0] for point in tri) / 3
        my += mass * sum(point[1] for point in tri) / 3
        square += mass * (t*t + u*u + v*v + t*u + u*v + v*t) / 6
    return area, mx, my, square


def rectangle(half, center):
    return [(center[0] + s * half[0], center[1] + t * half[1])
            for s, t in ((-1, -1), (1, -1), (1, 1), (-1, 1))]


def decoder(basis, half, center, direction):
    # Each listed nonzero shift contributes a valid coarse bisector.
    u, v = basis
    shifts = [(F(i*u[0] + j*v[0]), F(i*u[1] + j*v[1]))
              for i, j in product((-1, 0, 1), repeat=2)]
    normals = [s for s in shifts if s != (0, 0)]

    def part(poly, shift):
        for n in normals:
            poly = clip(poly, n, dot(n, n) / 2 + dot(n, shift))
        return poly

    cell = part(rectangle((F(10), F(10)), (0, 0)), (0, 0))
    assert all(abs(t) < 10 for vertex in cell for t in vertex)
    assert moments(cell, direction)[0] == abs(det(u, v))
    support = rectangle(half, center)
    total_area = 4 * half[0] * half[1]
    mx = my = second = F(0)
    masses = {}
    for shift in shifts:
        poly = part(support, shift)
        decoded = [(x - shift[0], y - shift[1]) for x, y in poly]
        area, x_int, y_int, square = moments(decoded, direction)
        if area:
            masses[shift] = area / total_area
            mx += x_int / total_area
            my += y_int / total_area
            second += square / total_area
    assert sum(masses.values()) == 1
    mean = (mx, my)
    assert any(dot(n, mean) + sum(abs(t)*w for t, w in zip(n, half)) > dot(n, n)/2
               for n in normals)
    fine = sum((t*w)**2 for t, w in zip(direction, half)) / 3
    return masses, mean, second - dot(mean, direction)**2 - fine


def check():
    first = decoder(((1, 2), (1, -2)), (F(1, 2), F(1)), (F(1, 4), F(1, 8)), (-1, 1))
    assert first == ({(0, 0): F(31, 32), (1, 2): F(1, 32)},
                     (F(7, 32), F(1, 16)), -F(19, 3072))
    second = decoder(((2, 1), (-1, 2)), (F(1, 2), F(1, 2)),
                     (F(3, 5), F(3, 10)), (-1, 3))
    assert second == ({(0, 0): F(15, 16), (2, 1): F(1, 16)},
                      (F(19, 40), F(19, 80)), -F(11, 768))
    print("Planar integration gives changes of -19/3072 and -11/768 in directional variance.")


def check_products():
    half, center = (F(1, 2), F(1)), (F(1, 4), F(1, 8))
    h, g = (-2, 5), (5, 2)
    second = {}
    fine = {}
    for direction in (h, g, (1, 0)):
        _, mean, variance_change = decoder(((1, 2), (1, -2)), half, center, direction)
        fine[direction] = sum((t*w)**2 for t, w in zip(direction, half)) / 3
        second[direction] = fine[direction] + variance_change + dot(mean, direction)**2
    assert second[h] - fine[h] == -F(1, 192)
    assert second[g] - fine[g] == F(63, 32)
    floor = (fine[h] + fine[g]/1024)/12
    noise = (second[h] + second[g]/1024)/12
    about_raw = second[1, 0] - 2*center[0]*mean[0] + center[0]**2
    assert floor == F(106537, 147456) and floor-noise == F(323, 1179648)
    assert about_raw == F(3, 32)
    losses = []
    for t in (F(1, 64), F(1, 32)):
        a, b = -2*t/29, 160*t/29
        assert (a*h[0] + b*g[0]/32, a*h[1] + b*g[1]/32) == (t, 0)
        assert max(abs(a), abs(b)) <= F(1, 2)
        losses.append(noise + t*t*about_raw)
    assert losses == [F(8875, 12288), F(284027, 393216)] and max(losses) < floor
    print("Both five-bit product losses lie below the no-wrap constant 106537/147456.")
