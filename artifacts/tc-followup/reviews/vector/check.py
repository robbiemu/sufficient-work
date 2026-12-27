"""Exact independent witnesses and closed-cell certificates for PR #22, extension A."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(t, a):
    return tuple(t * x for x in a)


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))


def minimizers(items, cost):
    vals = [(cost(w), w) for w in items]
    low = min(d for d, _ in vals)
    return tuple(w for d, w in vals if d == low)


def nearest(book, x):
    return minimizers(book, lambda w: dist(w, x))


def trans(M):
    return tuple(zip(*M, strict=True))


def mv(M, x):
    return tuple(dot(row, x) for row in M)


def mm(A, B):
    return tuple(mv(trans(B), row) for row in A)


def frob(A, B):
    return sum(dist(a, b) for a, b in zip(A, B, strict=True))


def winners(book, X):
    return minimizers(book, lambda W: frob(W, X))


def diag(x, y):
    return ((x, 0), (0, y))


def det(M):
    (a, b), (c, d) = M
    return a * d - b * c


def inv(M):
    (a, b), (c, d) = M
    t = F(1, det(M))
    return ((t * d, -t * b), (-t * c, t * a))


O, P, Q = (0, 0), (1, 0), (0, 1)
I = (P, Q)


def perp(v):
    return (-v[1], v[0])


def near_origin(book, direction):
    # Exclude every word of larger norm using the exact affine comparisons.
    r = min(book, key=lambda w: dot(w, w))
    t = F(1)
    for w in book:
        gap = dot(w, w) - dot(r, r)
        slope = abs(dot(direction, w) - dot(direction, r))
        if gap and slope:
            t = min(t, F(gap, 4 * slope))
    p = scale(t, direction)
    assert p != O and all(dot(w, w) == dot(r, r) for w in nearest(book, p))
    return p


def gauge(a, b, x, y):
    def frame(row, col):
        if row == O:
            return trans((col, perp(col))) if col != O else I
        if dot(row, col):
            return trans((col, perp(row)))
        return trans((col if col != O else perp(row), scale(F(1, dot(row, row)), row)))

    G = mm(frame(a, b), inv(frame(x, y)))
    H = inv(G)
    assert mm(G, H) == mm(H, G) == I
    assert mv(trans(G), a) == x and mv(H, b) == y and dot(x, y) == dot(a, b)
    return G


def repair(a, b, U, V, u, v, counts):
    if a == b == O:
        counts["two zero inputs"] += 1
        return O, O
    if a == O or b == O:
        counts["one zero input"] += 1
        x = O if a == O else (u if u != O else near_origin(U, P))
        y = O if b == O else (v if v != O else near_origin(V, P))
        return x, y
    if U == (O,) or V == (O,):
        counts["zero singleton"] += 1
        return a, b
    if u == v == O:
        counts["zero pair replaced"] += 1
        v = next(w for w in V if w != O)
    if v == O:
        counts["swapped"] += 1
        y, x = repair(b, a, V, U, v, u, counts)
        return x, y
    x = add(u, scale(F(dot(a, b) - dot(u, v), dot(v, v)), v))
    if x == O:
        counts["perpendicular"] += 1
        x = near_origin(U, perp(v))
    assert u in nearest(U, x)
    return x, v


def vector_cases():
    points = (O, P, (-1, 0), Q, (1, 1))
    books = [B for n in (1, 2) for B in combinations(points, n)]
    inputs = [(O, O), (O, P), (Q, O), (P, Q), (P, (F(1, 2), 1)),
              ((1, 2), (3, -1)), ((1, -2), (-2, 1))]
    counts = Counter()
    for U, V, (a, b) in product(books, books, inputs):
        def menus(book, z):
            return [(w,) for w in nearest(book, O)] if z == O else [book]

        def loss(pair):
            return (dot(*pair) - dot(a, b)) ** 2

        for left, right in product(menus(U, a), menus(V, b)):
            for u, v in minimizers(product(left, right), loss):
                x, y = repair(a, b, U, V, u, v, counts)
                G = gauge(a, b, x, y)
                us = nearest(U, mv(trans(G), a)) if a != O else left
                vs = nearest(V, mv(inv(G), b)) if b != O else right
                assert {loss(z) for z in product(us, vs)} == {loss((u, v))}
                counts["gauges"] += 1
                counts["ties on free inputs"] += len(us) * len(vs) > 1
    assert {dot(u, P) ** 2 for u in nearest((P, Q), O)} == {0, 1}
    assert F(1, 4) < F(1, 3) < F(1, 2)  # Ternary zero-pair obstruction.
    print(f"vectors: {len(books)} books per side, {len(inputs)} input pairs")
    for key in sorted(counts):
        print(f"  {key}: {counts[key]}")


def private_books(V, dirs, eps):
    """Both the center plus single-column moves and the full Cartesian book."""
    moves = [scale(s * eps, d) for d in dirs for s in (-1, 1)]
    cols = trans(V)
    menus = [[c] + [add(c, d) for d in moves] for c in cols]
    full = [trans(v) for v in product(*menus)]
    single = [W for W in full if sum(a != b for a, b in zip(trans(W), cols)) <= 1]
    return single, full


def sharp(k, h, R_eps):
    eps = (1 - h * h) / 16
    R = R_eps / eps
    B, V, U0, U1 = diag(1, R * k), diag(1, k), diag(0, R), ((1, h), (0, R))
    weights = (U0, U1)
    # Use the exact inverse comparison on every vertex of the closed private cell.
    displacements = [(s * eps - t * eps / 2, t * eps / 2)
                     for s, t in product((-1, 1), repeat=2)]
    margins = []
    for a, b in product(displacements, repeat=2):
        Y = trans((add(P, a), add((0, k), b)))
        assert det(Y) > 0
        margins.append(2 * (Y[1][1] - h * Y[0][1]) - (1 + h * h) * det(Y))
        assert winners(weights, mm(B, inv(Y))) == (U1,)
    assert len(margins) == 16 and min(margins) > 0
    D = h * h * k * k
    for private in private_books(V, (Q, (1, 1)), eps):
        losses = {(U, W): tuple(dist(c, d) for c, d in zip(trans(B), trans(mm(U, W))))
                  for U, W in product(weights, private)}
        assert min(sum(d) for d in losses.values()) == min(1, D)
        assert min(sum(d) for (U, W), d in losses.items() if W != V) >= R_eps ** 2 > k * k
        assert losses[U1, V] == (0, D) and losses[U0, V] == (1, 0)
        G = diag(1, R)
        assert winners(weights, G) == (U1,) and winners(private, mm(inv(G), B)) == (V,)
        if k == 1:
            eligible = {p: d[0] for p, d in losses.items() if d[1] == 0}
            assert eligible.pop((U0, V)) == 1
            assert set(eligible.values()) == {1 + R_eps ** 2}
            G = diag(F(1, 2), R)
            W, = winners(private, mm(inv(G), B))
            assert winners(weights, G) == (U0,) and (U0, W) in eligible
    print(f"kappa={k}, h={h}: L={min(1, D)}, D*={D}, min vertex margin={min(margins)}"
          + (f", zero second-loss cap: 1 vs {1 + R_eps ** 2}" if k == 1 else ""))


def rank_repair():
    R, eps = 64, F(1, 16)
    A = ((R, 0, 0), (0, 0, 1))
    V = ((1, 0), (0, 2), (0, 0))
    M = mm(A, V)
    X = (A[0], (0, 0, 0))
    weights = [(A[0], (1, 0, 0))]
    weights += [(A[0], (0, F(4, 5), F(s, 5))) for s in (3, -3)]
    assert winners(weights, X) == tuple(weights)
    assert [(frob(U, X), frob(M, mm(U, V))) for U in weights] == [
        (1, 1), (1, F(64, 25)), (1, F(64, 25))]
    # The second row of AG is proportional to the cross product of Y's columns.
    displacements = [(s * eps / 2, (u - F(s, 2)) * eps, (v - F(s, 2)) * eps)
                     for s, u, v in product((-1, 1), repeat=3)]
    gaps = []
    for a, b in product(displacements, repeat=2):
        x, y, z = add(trans(V)[0], a)
        p, q, r = add(trans(V)[1], b)
        i, j, l = y * r - z * q, z * p - x * r, x * q - y * p
        assert l > 0
        gaps.extend(3 * l + s * (4 * j - 5 * i) for s in (-1, 1))
    assert len(gaps) == 128 and min(gaps) > 0
    for private in private_books(V, ((1, 0, 0), (1, 1, 0), (1, 0, 1)), eps):
        assert min(frob(M, mm(U, W)) for U, W in product(weights, private) if W != V) >= 16
        for t in (1, F(1, 16), F(1, 4096)):
            G = ((1, 0, 0), (0, 1, 0), (0, 0, t))
            assert mm(G, V) == V and winners(private, V) == (V,)
            assert winners(weights, mm(A, G)) == (weights[1],)
    print(f"rank repair: L=1, D*=64/25, C=4, min signed vertex gap={min(gaps)}")


def boundaries():
    # A=0 locks the row, or B=0 locks the column in the transposed case.
    book = (P, (0, 2))
    assert nearest(book, O) == (P,)
    assert min(dot(w, P) ** 2 for w in book) == 0 < dot(P, P) ** 2
    # With A=B=I and singleton books, a rank-deficient V loses a residual column.
    V = diag(1, 0)
    E = diag(0, 1)
    assert frob(I, mm(I, V)) == 1 and mm(E, V) == diag(0, 0)
    # W wins the priority tie at the repair and incurs C. Move toward U.
    X, V = diag(1, F(1, 2)), diag(1, 2)
    U, W = diag(0, F(1, 2)), ((1, 1), (0, F(1, 2)))
    private = (V, diag(2, 2))
    assert mm(X, V) == I and winners((W, U), X) == (W, U)
    assert frob(I, mm(W, V)) == 4 and frob(I, mm(U, V)) == 1
    assert min(frob(I, mm(T, Z)) for T, Z in product((W, U), private)) == 1
    G = diag(F(3, 4), F(1, 2))
    assert winners((W, U), G) == (U,) and winners(private, inv(G)) == (V,)
    print("rank omissions: A, B and V each fail. Tie at C=4, strict witness at L=1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization so that all checks execute")
    vector_cases()
    boundaries()
    rank_repair()
    for k, h in [(2, F(3, 4)), (2, F(1023, 1024)), (F(4, 3), F(7, 8))]:
        sharp(k, h, k + 1)
    for cost in (2, 10):
        sharp(1, F(3, 4), cost)
    print("PASS")
