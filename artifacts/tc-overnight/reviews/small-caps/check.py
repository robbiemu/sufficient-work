"""Independent fixed-point checks for positive-small-caps.md. Standard library."""
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import isqrt, lcm

LOW = ((1, 1), (2, 2))
HIGH = ((4, 7), (11, 20))
SECOND = ((2, 4), (3, 6))


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def mixed_tables():
    # Use the first-word basis in a mixed row. The two exact second words
    # would have to agree across rows as an unordered pair.
    def needed(p, q):
        return {(Fraction(det(v, q), det(p, q)), Fraction(det(p, v), det(p, q)))
                for v in SECOND}

    count = 0
    for first, last in permutations(HIGH):
        for p, q in permutations((LOW[1], last)):
            assert needed(LOW[0], first) != needed(p, q)
            count += 1
    print(f"Mixed tables excluded at the limit = {count}")


def check_book(T, M, H, x, z, w, v, cost):
    def residual(A, column, target):
        return tuple(i * column[0] + j * column[1] - T * k
                     for (i, j), k in zip(A, target))

    assert residual(M, w, SECOND[0]) == residual(H, v, SECOND[1]) == (0, 0)
    errors = tuple(r for A, goals in ((M, LOW), (H, HIGH))
                   for u, goal in zip((x, z), goals)
                   for r in residual(A, u, goal))
    assert sum(r * r for r in errors) == cost
    return tuple(i for row in M + H + (x, z, w, v) for i in row)


def constructions():
    for d in range(5, 41):
        T = 4**d
        # First hidden coordinate already flipped for the one-sided endpoint.
        assert T % 32 == (5 * T - 224) % 6 == 0
        k = T // 32
        M = ((-3*k, 3-5*k), (-3*k, -1-5*k))
        H = ((-15*k, 7*k), (-27*k, 19*k))
        book = check_book(T, M, H, (-9, -1), (-23, 1), ((5*T-224)//6, -T//2),
                          (-5, 3), 20)
        assert min(book) == -27*k and max(book) < 27*k
        # Coarse-grid alternative for mu > 1.
        M = ((T-4, 5-T), (T+4, -T-5))
        H = ((T, 0), (T, T))
        book = check_book(T, M, H, (4, 3), (11, 9), (15-T, 12-T), (3, 3), 4)
        assert max(map(abs, book)) == T + 5
        # Boundary at alpha = 1, even with both endpoints excluded.
        M = ((8*k-1, 2-8*k), (8*k+1, -8*k-2))
        H = ((14*k, 10*k), (20*k, 28*k))
        book = check_book(T, M, H, (7, 3), (18, 10), (24-T, 12-T), (4, 4), 10)
        assert max(map(abs, book)) < T
    assert max(20, 4 * Fraction(27, 16)**4) < 36
    print("d = 5..40 passed for E = 20 at the negative endpoint, "
          "E = 4 at T+5 and E = 10 strictly below T")


def ball(n, dimension):
    if not dimension:
        yield ()
        return
    for u in range(-isqrt(n), isqrt(n) + 1):
        for tail in ball(n - u*u, dimension - 1):
            yield (u,) + tail


def errors():
    large = low = 0
    fixed = []
    for a, A, f, F in ball(19, 4):
        left = 19 - a*a - A*A - f*f - F*F
        s, t = A - a, F - f - 2*(A - a)
        C = a*F - A*f
        assert abs(t) <= 13 and abs(s) <= 6
        if abs(t) == 13:
            # Test the minors of the ORIGINAL first columns at the rational
            # root of det(M) * Delta. This tests for simultaneous vanishing.
            root = Fraction(-C, t)
            for c, h, g, G in ball(left, 4):
                first = (4*root+c, 7*root+h)
                last = (11*root+g, 20*root+G)
                assert any(u*(F-f) != v*s for u, v in zip(first, last))
                large += 1
        if C or abs(t) < 9:
            continue
        assert abs(t) in (9, 10, 12)
        assert abs(t) != 12 or 2*(f-2*a) == -t
        low += 1
        for c, h in ball(left // 5, 2):
            fixed.append((s, t, a, A, f, F, c, h))
    assert (large, low, len(fixed)) == (76, 26, 66)
    print(f"Diverging determinant exclusions = {large}")
    print(f"Fixed determinant low tuples = {low}, full tuples = {len(fixed)}")
    return fixed


@cache
def residues(modulus):
    # Include the transient from d = 0.
    result = set()
    v = 1 % modulus
    while v not in result:
        result.add(v)
        v = 4*v % modulus
    return sorted(result)


@cache
def geometry(s, t):
    """Enumerate the row difference D first, using |D_i| <= 6 + 8*12/6."""
    out = []
    m = abs(t)
    radius = (m-1)//2
    for u, v in product(range(radius + 1), repeat=2):
        if u + v < 7:
            continue
        assert 1 <= u <= 5 and 1 <= v <= 5
        for p in range(-22, 23):
            q, rem = divmod(t-p*u, v)
            if rem or abs(q) > 22 or max(abs(p), abs(q)) < 2:
                continue
            if m == 12 and p % 2 == q % 2 == 0:
                assert max(abs(p), abs(q)) >= 4
            # Include even the odd-coordinate D cases at m = 12.
            for delta in range(max(u, v)+1, 566):
                x, r = divmod(delta*q+s*u, t)
                X, R = divmod(-delta*p+s*v, t)
                if r or R:
                    continue
                z, Z = 2*x+u, 2*X+v
                assert x*Z-X*z == delta and p*x+q*X == s
                # The adjugate of [x, 2x+y], using its two columns.
                adj = ((Z, -X), (-z, x))
                if any(abs(i*j+k*l) >= delta for j, l in adj
                       for i, k in ((1, 2), (4, 11), (7, 20))):
                    continue
                out.append((delta, adj))
    return out


def fixed_cases():
    count = 0
    misses = []
    for s, t, a, A, f, F, c, h in errors():
        for delta, adj in geometry(s, t):
            count += 1
            for T in residues(lcm(delta, abs(t))):
                pairs = ((T+a, 2*T+f), (T+A, 2*T+F),
                         (4*T+c, 11*T+2*c), (7*T+h, 20*T+2*h))
                nums = [i*j+k*l for i, k in pairs for j, l in adj]
                if any(n % delta for n in nums):
                    continue
                # Solve M w = (2T,4T) directly. Since det M = tT/delta,
                # w = (2/t) adj(delta M) (1,2). This needs T only modulo |t|.
                r, b, u, v = nums[:4]
                if 2*(v-2*b) % t == 0 and 2*(2*r-u) % t == 0:
                    raise AssertionError((s, t, a, A, f, F, c, h, delta, adj, T))
                assert delta == 32 and adj == ((1, 1), (-23, 9))
                assert T == 64 and lcm(delta, abs(t)) == 96
                assert a*a + A*A + f*f + F*F == 16 and c == h == 0
                misses.append((s, t, Fraction(2*(v-2*b), t)))
    assert count == 926
    assert sorted(misses) == [(-4, 12, Fraction(256, 3)), (4, -12, Fraction(-64, 3))]
    print(f"Tuples and geometries passing integer D and limiting caps = {count}")
    print(f"Residues giving integral matrices = {len(misses)}")
    for s, t, value in sorted(misses):
        print(f"E = 16, s = {s}, t = {t}, T = 64 mod 96, w1 at 64 = {value}")
    print("Residues also giving integral low second word = 0")


if __name__ == "__main__":
    mixed_tables()
    constructions()
    fixed_cases()
