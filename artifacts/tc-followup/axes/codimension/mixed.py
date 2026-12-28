"""Coefficient certificate for the two signs in README.md. Python 3.11."""
from itertools import product


class Poly(dict):
    """Polynomials in x,y,z. Each coefficient (u,v) stands for u+v*sqrt(2)."""
    def __add__(self, other):
        if isinstance(other, int):
            other = scalar(other)
        out = Poly(self)
        for key, (a, b) in other.items():
            c, d = out.get(key, (0, 0))
            if (a + c, b + d) == (0, 0):
                out.pop(key, None)
            else:
                out[key] = a + c, b + d
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: (-a, -b) for k, (a, b) in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            other = scalar(other)
        out = Poly()
        for (i, j, k), (a, b) in self.items():
            for (l, m, n), (c, d) in other.items():
                key = i + l, j + m, k + n
                u, v = out.get(key, (0, 0))
                out[key] = u + a * c + 2 * b * d, v + a * d + b * c
        return Poly({k: uv for k, uv in out.items() if uv != (0, 0)})

    __rmul__ = __mul__


def scalar(u, v=0):
    return Poly({(0, 0, 0): (u, v)}) if u or v else Poly()


def nonnegative(uv):
    u, v = uv
    if u < 0:
        return v > 0 and u * u <= 2 * v * v
    return v >= 0 or u * u >= 2 * v * v


def angle(p, q):
    """Numerators of sin, cos and their denominator for tan(angle/2)=p/q."""
    return 2 * p * q, q * q - p * p, q * q + p * p


def gap_table(C, S, T, D, E, m, z):
    # C is the total, S,T are the sine/cosine of a, D,E those of b.
    # All quantities use a common multiplier C.
    j = 3 * C - S - T - D - E - m - z
    return ((j, C - S - j - m, m),
            (C - D - j, 0 * C, C - E - m - z),
            (0 * C, C - T - z, z))


def ordered_table(C, S, T, D, E, h):
    # S,T are the sine/cosine of B, D,E those of theta, h=sin(theta-B).
    F = 0 * C
    return ((C - D, h - T + E, D - S - h + T - E),
            (F, D + T - C - h, h - D + S),
            (F, F, C - T))


def transpose(table):
    return tuple(zip(*table))


def constraints(total, first, second, mismatch):
    """First has rows W, columns Z. Second has rows Z, columns V."""
    rows = transpose(first)
    assert sum(map(sum, rows)) == total == sum(map(sum, second))
    for table in (rows, second):
        yield from (entry for row in table for entry in row)
    for p, q in zip(rows, second):
        assert sum(p) == sum(q)
        yield sum(p) - p[1] - q[1]
    for opposite in (True, False):
        bound = mismatch if opposite else total - mismatch - sum(
            p[1] + q[1] for p, q in zip(rows, second))
        costs = []
        for p, q in zip(rows, second):
            costs.append((0, p[0] + q[2 if opposite else 0] - sum(p),
                          p[2] + q[0 if opposite else 2] - sum(p)))
        for choice in product(*costs):
            yield bound - sum(choice)


def polynomials(swap, reflect):
    x, y, z = (Poly({key: (1, 0)}) for key in
               ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    p, q = x, 1 + scalar(1, 1) * x
    r, t = p * (q + p) + y * q * (q - p), q * (q + p) * (1 + y)
    sa, ca, da = angle(p, q)
    sb, cb, db = angle(r, t)
    D = 4 * da * da * db
    H = (da - ca) * (4 * da * db - 3 * cb * da - sa * db)
    m = 4 * da * (da * db - ca * cb - sa * sb)
    first = gap_table(D, 4 * da * db * sa, 4 * da * db * ca,
                      4 * da * da * sb, 4 * da * da * cb, m, H)
    A, B = (sa, ca, da), (sb, cb, db)
    A_mul, B_mul = 4 * da * db, 4 * da * da
    if swap:
        first = transpose(first)
        A, B = B, A
        A_mul, B_mul = B_mul, A_mul
        r, t = p, q
    if reflect:
        first = tuple(row[::-1] for row in first[::-1])
        A, B = (A[1], A[0], A[2]), (B[1], B[0], B[2])
        r, t = t - r, t + r
    st, ct, dt = angle(r + z, t + z)
    total = D * dt
    first = tuple(tuple(v * dt for v in row) for row in first)
    second = ordered_table(total, B[0] * B_mul * dt, B[1] * B_mul * dt,
                           st * D, ct * D, (st * B[1] - ct * B[0]) * B_mul)
    mismatch = total - (ct * A[1] + st * A[0]) * A_mul
    yield from constraints(total, first, second, mismatch)


def prove(f):
    """Drop positive terms of the middle coefficient before the square test."""
    assert all(k <= 2 for i, j, k in f)
    if all(map(nonnegative, f.values())):
        return 0
    a, b, c = [Poly({(i, j, 0): uv for (i, j, k), uv in f.items() if k == power})
               for power in range(3)]
    b = Poly({key: uv for key, uv in b.items() if not nonnegative(uv)})
    for g in (a, c, 4 * a * c - b * b):
        assert all(map(nonnegative, g.values()))
    return 1


def certificate():
    for swap, reflect in product((False, True), repeat=2):
        checks = list(polynomials(swap, reflect))
        assert len(checks) == 75
        print("swap", int(swap), "reflect", int(reflect),
              "inequalities", len(checks), "square tests", sum(map(prove, checks)))


if __name__ == '__main__':
    certificate()
