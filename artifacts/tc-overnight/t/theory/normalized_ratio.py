"""Exact rational sign tests for the ratio criterion in normalized-query.md."""

from fractions import Fraction as F


# Ascending coefficients with the empty tuple for zero.
def poly(*xs):
    items = list(map(F, xs))
    while items and items[-1] == 0:
        items.pop()
    return tuple(items)


def plus(a, b):
    return poly(*((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                  for i in range(max(len(a), len(b)))))


def times(a, b):
    cs = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            cs[i + j] += x * y
    return poly(*cs)


def scale(a, k):
    return poly(*(k * c for c in a))


def minus(a, b):
    return plus(a, scale(b, -1))


def square(a):
    return times(a, a)


def value(a, x):
    out = F(0)
    for coeff in reversed(a):
        out = out * x + coeff
    return out


def derivative(a):
    return poly(*(k * x for k, x in enumerate(a) if k))


def euclid(a, b):
    assert b
    q = [F(0)] * (len(a) - len(b) + 1)
    r = list(a)
    while len(r) >= len(b):
        k = len(r) - len(b)
        q[k] = r[-1] / b[-1]
        for i, x in enumerate(b):
            r[k + i] -= x * q[k]
        while r and not r[-1]:
            r.pop()
    return poly(*q), tuple(r)


def squarefree(a):
    if not a:
        return a
    u, v = a, derivative(a)
    while v:
        u, v = v, euclid(u, v)[1]
    q, r = euclid(a, u)
    assert not r
    return scale(q, 1 / q[-1])


def sturm(a):
    seq = [a, derivative(a)]
    while seq[-1]:
        r = euclid(seq[-2], seq[-1])[1]
        seq.append(scale(r, -1 / abs(r[-1])) if r else ())
    return seq[:-1]


def sign(x):
    return (x > 0) - (x < 0)


def variations(seq, x):
    signs = [sign(value(a, x)) for a in seq]
    nonzero = [s for s in signs if s]
    return sum(a != b for a, b in zip(nonzero, nonzero[1:]))


def positive_signs(polys):
    """Every simultaneous sign vector at positive real arguments."""
    parts = [squarefree(a) for a in polys]
    all_roots = poly(1)
    for a in parts:
        if a:
            all_roots = times(all_roots, a)
    h = squarefree(all_roots)
    if not h[0]:
        h = h[1:]
    if len(h) == 1:
        yield tuple(sign(value(a, F(1))) for a in polys)
        return
    # Cauchy bounds for h and its reversal put all positive roots strictly inside.
    lo = 1 / (2 + max(abs(c / h[0]) for c in h))
    hi = 2 + max(abs(c / h[-1]) for c in h)
    seq = sturm(h)
    stack = [(lo, hi, variations(seq, lo), variations(seq, hi))]
    while stack:
        a, b, va, vb = stack.pop()
        if va - vb > 1:
            mid = (a + b) / 2
            while not value(h, mid):
                mid = (a + mid) / 2
            vm = variations(seq, mid)
            stack.extend([(a, mid, va, vm), (mid, b, vm, vb)])
            continue
        left = tuple(sign(value(f, a)) for f in polys)
        yield left
        if va - vb == 1:
            # A squarefree part changes sign iff it has this interval's sole root.
            yield tuple(0 if value(g, a) * value(g, b) < 0 else s
                        for g, s in zip(parts, left))
            yield tuple(sign(value(f, b)) for f in polys)


def universal_pair(n_i, n_j, a_i, a_j, ti2, tj2, tij, E2, *, strict=True):
    """Compare rows i and j on one prompt. All eight inputs must be rational."""
    n_i, n_j, a_i, a_j, ti2, tj2, tij, E2 = map(
        F, (n_i, n_j, a_i, a_j, ti2, tj2, tij, E2))
    if n_i <= 0 or n_j <= 0 or min(ti2, tj2, E2) < 0 or tij**2 > ti2 * tj2:
        raise ValueError("Require positive head norms and valid squared norms and Gram")
    U = poly(ti2, -2 * tij, tj2)
    V = poly(ti2, 2 * tij, tj2)
    L = poly(ti2, 0, -tj2)
    B = minus(poly(-2 * n_i, 0, 2 * n_j), L)
    Z = poly(a_i, -a_j)
    UV = times(U, V)
    possible = minus(UV, square(B))
    P = minus(scale(times(V, square(Z)), 2), scale(plus(UV, times(L, B)), E2))
    R = minus(square(P), scale(times(minus(UV, square(L)), possible), E2**2))
    at_zero_v = minus(square(Z), scale(U, E2))
    minimum = 1 if strict else 0
    for feasible, v, z, p, r, alt in positive_signs((possible, V, Z, P, R, at_zero_v)):
        if feasible >= 0 and min((z, p, r) if v else (z, alt)) < minimum:
            return False
    return True
