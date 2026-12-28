"""Independent exact checks for the moment and decoder examples. Python 3.11."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache

E0, E1, E2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
G = (1, 1, 0)
LEGS = ((Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)), (Q(5, 13), Q(12, 13)))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def power(x):
    return 1 << (x - 1).bit_length()


def layout(s, t):
    n = 6*t + 4
    r = s + 1 + s % 2
    p, q = power(2*t + 1), power(n*r)
    k = r * (((q + r - 1) // r) | 1)
    assert s < r and k % 2 == 1 and k >= q >= n*r > p
    # Distances from a multiple of pi in units of pi/k. Use the chord
    # inequality for sin on [0,pi/2] and the 2-by-2 Frobenius norm squared.
    for j in range(1, k):
        gap = min((2*j) % k, (-2*j) % k)
        assert 1 <= gap <= k//2
        assert (16*k*k * 2*gap)**2 > 8*q*q * (2*k*k)
    assert 2*q*q + 2 < 4*q*q
    return n, r, p, q, k


def law(t, dims, mask):
    n, r, p, q, k = dims
    # Only the groups eligible for exchange are assigned full cosets.
    fixed = [tuple(range(a, k, k//r)) for a in range(2*t)]
    free = iter(sorted(set(range(k)).difference(*fixed)))
    rows, linked = [], []

    def put(f, at=None, link=False, copies=r):
        addresses = at if at is not None else [next(free) for _ in range(copies)]
        weights = [Q(1, 2*n*r)] * (r - 1) + [Q(1, 2*n*r*(copies-r+1))] * (copies-r+1)
        for j, mass in zip(addresses, weights, strict=True):
            rows.append((0, j, f, G, mass))
        if link:
            linked.append(addresses[0])

    for i, (c, b) in enumerate(LEGS[:t]):
        assert c*c + b*b == 1
        minus, other = (0, c, -b), (0, b, c)
        if ((mask >> i) & 1) == 0:
            minus, other = other, minus
        put(minus, fixed[2*i], True)
        put(other, fixed[2*i+1])
        put(E0)
        put((0, c, b), link=True)
        put((0, b, -c))
        put(E0)
    for f in [(1, -1, 0), E2, E2]:
        put(f)
    put(E0, copies=r + q - n*r)
    assert len(rows) == q and len({row[1] for row in rows}) == q
    for a in range(1, p):
        rows.append((a, linked[(a-1) % (2*t)], E0, E1, Q(1, 2*(p-1))))
    assert sum(m for *_, m in rows) == 1
    assert min(m for *_, m in rows) >= Q(1, 2*q*q)
    assert set(j for a, j, *_ in rows if a) == set(linked)
    return rows


def statistics(rows):
    x, y1, spectra = Counter(), Counter(), Counter()
    gram = Counter()
    for a, j, f, g, m in rows:
        x[a, f, g] += m
        y1[j] += m  # Y2 is constant.
        # E has orthonormal columns. The only varying singular values are
        # fixed by these three entries of the two-column signal Gram.
        spectra[dot(f, f), dot(f, g), dot(g, g)] += m
        if not a:
            for u in range(3):
                for v in range(3):
                    gram[u, v] += m*f[u]*f[v]
    return x, y1, spectra, gram


def divide(poly, divisor):
    """Monic polynomial division, coefficients in ascending order."""
    assert divisor[-1] == 1
    work = list(poly)
    out = [0] * (len(work) - len(divisor) + 1)
    while len(work) >= len(divisor):
        lead = work.pop()
        shift = len(work) + 1 - len(divisor)
        out[shift] = lead
        if lead:
            for i, a in enumerate(divisor[:-1]):
                if a:
                    work[shift+i] -= a*lead
    return tuple(out), tuple(work)


@cache
def cyclotomic(k):
    poly = (-1,) + (0,)*(k-1) + (1,)
    for d in range(1, k):
        if k % d == 0:
            poly, rem = divide(poly, cyclotomic(d))
            assert not any(rem)
    return poly


def compare(rows, control, s, k):
    """Weight all signed modes by each distinct signal event, then subtract."""
    by_signal = defaultdict(Counter)
    for physical, base in zip(rows, control, strict=True):
        a, j, f, g, m = physical
        assert (a, j, g, m) == (base[0], base[1], base[3], base[4])
        if f != base[2]:
            assert a == 0
            by_signal[f][j] += m
            by_signal[base[2]][j] -= m
    for weights in by_signal.values():
        for ell in range(-s, s+1):
            coeffs = [0]*k
            for j, m in weights.items():
                coeffs[(ell*j) % k] += m
            assert not any(divide(coeffs, cyclotomic(k))[1])
    return (2*s+1)*len(by_signal)


def degree_four(empty, full, k):
    # Twice the change of f[2] * Re(z^3) between these two sources.
    coeffs = [0]*k
    for u, v in zip(empty, full, strict=True):
        _, j, f, _, m = u
        for delta in (3, -3):
            coeffs[(delta*j) % k] += m*(f[2]-v[2][2])
    witness = [0]*k
    witness[0], witness[3], witness[-3] = Q(14, 100), -Q(7, 100), -Q(7, 100)
    rem = divide(coeffs, cyclotomic(k))[1]
    assert any(rem) and rem == divide(witness, cyclotomic(k))[1]


def products(rows, basis, digits=None, cap=None):
    """Use exact large blocks unless the separate rounding bound is needed."""
    def encode(values):
        if digits is None:
            return values
        assert all(abs(v) < cap for v in values)
        return tuple(Q(round(v*(1 << digits)), 1 << digits) for v in values)

    main = tuple(zip(*basis, strict=True))
    first = {j: tuple(dot(v, f) for v in basis) for a, j, f, _, _ in rows if not a}
    second = tuple(dot(v, G) for v in basis)
    zero = {j for a, j, *_ in rows if a and not any(first[j])}
    for j in zero:
        first[j] = (0, Q(1, 8))
    shared = {0: main}
    for a, j, *_ in rows:
        if a:
            x, y = first[j]
            u, v = second
            det = x*v - u*y
            assert det
            shared[a] = ((Q(v, det), Q(-u, det)), (Q(-y, det), Q(x, det)), (0, 0))
    shared = {a: tuple(map(encode, matrix)) for a, matrix in shared.items()}
    first = {j: encode(val) for j, val in first.items()}
    second = encode(second)
    loss = [Q(0), Q(0)]
    for a, j, f, g, m in rows:
        for h, (target, code) in enumerate(((f, first[j]), (g, second))):
            err = sum((dot(row, code)-b)**2 for row, b in zip(shared[a], target, strict=True))
            if a and digits is None:
                assert err == 0
            loss[h] += m*err
    return len(zero), loss[0], loss[1]


def all_masks(s, t):
    dims = layout(s, t)
    n, r, p, q, k = dims
    control = law(t, dims, 0)
    summary = statistics(control)
    gram = [[2*n*summary[-1][u, v] for v in range(3)] for u in range(3)]
    assert gram == [[2*t+2, -1, 0], [-1, 2*t+1, 0], [0, 0, 2*t+2]]
    comparisons = runs = 0
    patterns = set()
    for mask in range(1 << t):
        rows = law(t, dims, mask)
        assert statistics(rows) == summary
        comparisons += compare(rows, control, s, k)
        holes = 0
        for i, (c, b) in enumerate(LEGS[:t]):
            zeros = []
            for orient in (1, -1):
                z, first, second = products(rows, (E0, (0, b, orient*c)))
                assert second == c*c/2
                assert first == (2*t+2-c*c)/(2*n) + Q(z, 128*n*r)
                zeros.append(z)
                runs += 1
            assert zeros[0] == ((mask >> i) & 1) and zeros[1] >= 1
            if i == 0 and t >= 2 and mask == 1:
                assert zeros == [1, 2]
            if all(zeros):
                holes |= 1 << i
        assert holes == mask
        patterns.add(holes)
        for plane, budget, value in [
            ((E0, E1), 0, Q(2*t+2, 2*n)),
            ((E0, E2), Q(1, 2), Q(2*t+1, 2*n)),
            (((Q(12, 13), Q(-5, 13), 0), E2), Q(289, 338),
             Q(2*t+1-Q(95, 169), 2*n)),
        ]:
            assert products(rows, plane) == (0, value, budget)
            runs += 1
    assert len(patterns) == (1 << t)
    if (s, t) == (2, 1):
        degree_four(control, rows, k)
    print(f"s={s} t={t} R={r} K={k} atoms={p+q-1} masks={len(patterns)} "
          f"mode differences={comparisons} signal schedules={runs}")


def capped_example():
    dims = layout(2, 1)
    assert dims == (10, 3, 4, 32, 33)
    n, _, _, q, k = dims
    m, tau = 16*k*k, Q(1, 2**60)
    cap, eps = m+1, tau*tau
    h, value = Q(9, 50), Q(91, 500)
    assert value + h/n == Q(1, 5)
    empty, full = (law(1, dims, mask) for mask in (0, 1))
    # Scalar inequalities in the quantitative lower bound in review.md.
    assert min(a[-1] for a in full) == Q(1, 180)
    assert eps/(2*q*q-2) < Q(1, 360) and 360 < 20**2
    assert 20*eps < 4 and n*m*m-4 >= 1 and 2*(5+20) < 8**2
    assert 40*eps + 16*tau < 17*tau
    assert Q(17*5, 4) < 22 and Q(17*5, 3) < 29
    assert Q(3*22+4*29, 5) < 37 and Q(3, 5)-29*tau > Q(9, 16)
    assert (40+8*m)*tau < Q(1, 16) and 40 < 7**2 and 45 < 7**2
    assert 7*14*65*cap*cap*tau < Q(1, 2) < 1-20*tau
    # All books in both laws use one alphabet. Signal errors are exact. For
    # addresses bound the Frobenius error of a rounded rank-one product.
    digits = 160
    ratio = Q(1, 3) - Q(1, 2**130)
    x, y = (1-ratio**2)/(1+ratio**2), 2*ratio/(1+ratio**2)
    assert x*x+y*y == 1 and y*y/2 < h
    z, first, second = products(empty, (E0, (0, x, y)), digits, cap)
    delta = Q(1, 2**(digits+1))
    tags = 3*(2*(m+1)*delta + 2*delta*delta)**2
    assert z == 0 and second < h and first+tags < value + eps/2
    assert products(full, (E0, E1), digits, cap)[2] == 0
    print("t=1 degree-four difference nonzero, complementary t=2 zero counts 1 and 2")
    print(f"example box={cap} digits={digits} bits/entry={(2*cap*2**digits).bit_length()}")
    print("empty first < 91/500 + 2^-121, second < 9/50, full feasible with second zero")
    print("full first > 91/500 + 2^-120 uses the proof, checked its scalar margins")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for case in [(2, 1), (1, 2), (4, 2), (8, 3)]:
        all_masks(*case)
    capped_example()
