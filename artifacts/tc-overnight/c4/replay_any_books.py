"""Independent rational fixtures for C4-any-finite-books.md. Run with python3 -B."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("These checks require Python assertions.")


def nearest(book, x, direction):
    # Prefer the smaller code at ties for +1, the larger code for -1.
    return min(book, key=lambda v: (abs(x - v), direction * v))


def gl_loss(A, B, a, b, G, tie_a, tie_b):
    """Compare a supplied invertible 2x2 witness to an exhaustive effective alphabet."""
    s, t, u, v = map(F, G)
    det = s*v - t*u
    assert det
    x = (a[0]*s + a[1]*u, a[0]*t + a[1]*v)
    y = ((v*b[0] - t*b[1])/det, (s*b[1] - u*b[0])/det)
    c = a[0]*b[0] + a[1]*b[1]
    assert x[0]*y[0] + x[1]*y[1] == c
    out = sum(nearest(A, i, tie_a)*nearest(B, j, tie_b) for i, j in zip(x, y))
    U = A if any(a) else (nearest(A, 0, tie_a),)
    V = B if any(b) else (nearest(B, 0, tie_b),)
    lower = min((r*w + p*q - c)**2 for r, w, p, q in product(U, V, U, V))
    assert (out - c)**2 == lower, (A, B, a, b, G, lower, out)
    return lower


def check_gl():
    I, zero = (1, 0, 0, 1), (0, 0)
    A, B = (-2, 1), (F(-3, 2), 1, 2)
    u, v = (-2, 1), (1, 2)
    fixtures = (
        (A, B, zero, zero, I, 4),
        (A, B, zero, v, (1, 0, 0, F(-4, 3)), F(1, 4)),
        (A, B, u, zero, I, 1),
        (A, B, u, v, I, 0),
        (A, A, zero, zero, I, 4),
        (A, A, (1, 0), (0, 1), (1, -1, 0, 1), 1),
        ((-3, 1), (1,), (1, 0), (0, 1), (1, -1, 0, 1), 4),
        ((-1, 1), (-1, 1), zero, zero, I, 4),
        (A, (0, 2), zero, (1, 0), (2, 0, 0, 1), 0),
        ((0, 2), A, (1, 0), zero, (F(1, 2), 0, 0, 1), 0),
        ((0,), A, (1, 0), (9, 1), I, 81),
        ((-7,), (0,), (1, 0), (9, 1), I, 81),
        ((2,), (-3,), (1, 0), (9, 1), I, 441),
        ((1, 3), (0, 3), (1, 1), (F(1, 4), 0), I, F(1, 16)),
        ((0, 3), (1, 3), (F(1, 4), 0), (1, 1), I, F(1, 16)),
        ((0, 1), (1, 5), (1, 1), (1, -1), (F(1, 4), 0, 0, F(1, 4)), 0),
        ((1, 5), (0, 1), (1, 1), (1, -1), (4, 0, 0, 4), 0),
    )
    for da, db in product((1, -1), repeat=2):
        for A, B, a, b, G, expected in fixtures:
            assert gl_loss(A, B, a, b, G, da, db) == expected
    print(f"GL(2) witnesses {4*len(fixtures)} passed. Four losses 4, 1/4, 1, 0.")


def cuts(book):
    return [(F(r) + q)/2 for r, q in zip(book, book[1:])]


def partition(A, B, a, b, da, db):
    """Positive scale samples from the proposed threshold partition."""
    T = {m/a for m in cuts(A) if a and m/a > 0}
    T |= {b/n for n in cuts(B) if n and b/n > 0}
    samples = T | set(cuts(sorted(T)))
    samples |= {min(T)/2, 2*max(T)} if T else {F(1)}
    return {(nearest(A, t*a, da), nearest(B, b/t, db)): t for t in samples}


def feasible(A, B, a, b, da, db):
    """Independent check by pairwise squared-distance inequalities, no midpoint scan."""
    pairs = set()
    for p, q in product(A, B):
        # Each row (l,r,strict) asks l*t <= r or l*t < r, including -t < 0.
        rows = [(-1, 0, True)]
        rows += [(2*(h-p)*a, h*h-p*p, da*p > da*h) for h in A if h != p]
        rows += [(q*q-h*h, 2*(q-h)*b, db*q > db*h) for h in B if h != q]
        lo = max(F(r)/l for l, r, _ in rows if l < 0)
        hi = min((F(r)/l for l, r, _ in rows if l > 0), default=lo+2)
        t = (lo+hi)/2
        if all(l*t < r or (not strict and l*t == r) for l, r, strict in rows):
            pairs.add((p, q))
    return pairs


def diagonal(A, B, a, b, da, db):
    choices = [partition(A, B, i, j, da, db) for i, j in zip(a, b)]
    c = sum(i*j for i, j in zip(a, b))
    loss, scales = min(((sum(p*q for p, q in pairs) - c)**2,
                         tuple(d[pair] for d, pair in zip(choices, pairs)))
                        for pairs in product(*choices))
    assert all(t > 0 for t in scales)
    x, y = [t*i for i, t in zip(a, scales)], [j/t for j, t in zip(b, scales)]
    assert sum(i*j for i, j in zip(x, y)) == c
    z = sum(nearest(A, i, da)*nearest(B, j, db) for i, j in zip(x, y))
    assert (z-c)**2 == loss
    return loss


def check_diagonal():
    books = ((0,), (-2,), (-2, 1), (-1, 1), (0, 1), (-1, 0, 1),
             (-3, F(-1, 4), 0, F(5, 2)))
    inputs, ties = (-1, 0, F(1, 4), 1), (1, -1)
    count = 0
    for args in product(books, books, inputs, inputs, ties, ties):
        assert partition(*args).keys() == feasible(*args), args
        count += 1
    print(f"Diagonal channel sets {count} passed against direct inequalities.")
    T, U = (-1, 0, 1), (0, 1)
    a, b = (1, 1, 1), (F(1, 4),)*3
    for da, db in product(ties, ties):
        # These inputs are nonnegative, so the smaller code agrees with ties to zero.
        assert diagonal(T, T, a, (F(3, 4), 0, 0), da, db) == F(1, 16)
        assert diagonal(T, T, a, b, da, db) == (F(1, 16) if da == db == -1 else F(9, 16))
        assert diagonal(U, U, (1,), (1,), da, db) == 0
        assert diagonal(U, U, (-1,), (-1,), da, db) == 1
    print("Diagonal witnesses 16 passed. Isolated tie changes loss 9/16 to 1/16.")


if __name__ == "__main__":
    check_gl()
    check_diagonal()
