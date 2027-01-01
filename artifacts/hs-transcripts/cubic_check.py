"""Run python3 -B artifacts/hs-transcripts/cubic_check.py.

Exact q=8 fixture for cubic.md. Check local constraints, all signing
extrema and a sample circuit action without building the full table.
"""

from collections import Counter
from itertools import combinations, product


q = 8
F, K = range(q), range(q*q)


def mul(x, y):
    """F_8 in the polynomial basis modulo X^3 + X + 1."""
    z = 0
    while y:
        if y & 1:
            z ^= x
        x = (x << 1) ^ (0b1011 if x & 4 else 0)
        y >>= 1
    return z


def ext(b, c):
    """Pack x + t*y as x + 8*y, with t^2 = t + 1 over F_8."""
    x, y = b % q, b // q
    u, v = c % q, c // q
    return (mul(x, u) ^ mul(y, v)) + q*(mul(x, v) ^ mul(y, u) ^ mul(y, v))


def norm(b):
    power = 1
    for _ in range(q+1):
        power = ext(power, b)
    return power


def chi(x):
    return 1 - 2*(x & 1)


N = [norm(b) for b in K]
T = [ext(q, b) for b in K]
M = [[b ^ ext(a, T[b]) for b in K] for a in F]
dot = [[mul(x % q, y % q) ^ mul(x // q, y // q) for y in K] for x in K]
U = [[N[b] ^ dot[T[b]][v] for v in K] for b in K]


def supports():
    assert Counter(N) == {a: q+1 if a else 1 for a in F}
    assert all(sorted(row) == list(K) for row in M)
    assert all(sum(chi(mul(a, x)) for x in F) == 0 for a in F if a)
    # One slice r=0. Store each point's incident planes as a bit set.
    incidence = {(u, v): 0 for u, v in product(F, K)}
    zero = Counter()
    for b, v in product(K, repeat=2):
        incidence[U[b][v], v] |= 1 << b
        zero[dot[T[b]][v], v] += chi(dot[b][v])  # q times sum g, t_b=0
    counts = list(incidence.values())
    assert max(x.bit_count() for x in counts) == q+1
    assert max((x & y).bit_count() for x, y in combinations(counts, 2)) == 2
    assert all(zero[p] == q*q*(p == (0, 0)) for p in incidence)
    print("q=8 max incidence=9 pair=2 zero offsets give one column")


def phases():
    for b in K:
        # Demodulate the u-transform by the central plane's phase.
        # Check the signed permutation directly as a function of v.
        sign = [[chi(mul(a, N[b ^ w] ^ N[b])) for w in K] for a in F]
        for a, w in product(F, K):
            for v in K:
                lhs = dot[b ^ w][v] ^ mul(a, U[b ^ w][v] ^ U[b][v])
                assert chi(lhs) == sign[a][w] * chi(dot[b ^ M[a][w]][v])
        for w in K:
            conflict = False
            for a, c in product(F, repeat=2):
                assert M[c][M[a][w]] == M[a][M[c][w]]
                ac = sign[a][w] * sign[c][M[a][w]]
                ca = sign[c][w] * sign[a][M[c][w]]
                assert ac*ca == chi(mul(mul(a, c), mul(a ^ c, N[T[w]])))
                conflict |= ac != ca
            assert conflict == (w != 0)
    print("64 centers each exclude all 63 off-center coefficients")


def transform(x, axis):
    """Raw character transform along one coordinate of F x F x K."""
    domain = K if axis == 2 else F
    return {i: sum(chi(dot[i[axis]][j]) * x[i[:axis] + (j,) + i[axis+1:]]
                   for j in domain) for i in x}


def walsh(x):
    for axis in range(3):
        x = transform(x, axis)
    return x


def action():
    points = list(product(F, F, K))
    s = {(r, u, v): chi(mul(r, u) ^ mul(v % q, v // q)) for r, u, v in points}
    flat = walsh(s)
    assert set(map(abs, flat.values())) == {q*q}
    low, high = flat.copy(), flat.copy()

    # One integer input and one mixed flip pattern. Work in raw A units.
    x = {p: (i*i + 3*i) % 37 - 18 for i, p in enumerate(points)}
    raw = walsh(x)
    direct = raw.copy()
    flips = {(r, b): chi(dot[b][b ^ r] ^ r) for r, b in product(F, K)}
    probes, lines, gx = {}, {}, {}
    for (r, b), eps in flips.items():
        # z_r = (r,0). Store q*g and the line defining q*h.
        g = {(r, U[b][v], v): chi(dot[b ^ r][v]) for v in K}
        line = tuple(r ^ M[a][b] for a in F)
        lines[r, b] = line
        gx[r, b] = sum(t*x[j] for j, t in g.items())
        gs = sum(t*s[j] for j, t in g.items())
        assert abs(gs) == q
        for a, y in enumerate(line):
            for alpha in F:
                i = alpha, a, y
                h = chi(mul(alpha, r) ^ mul(a, N[b]))
                if r == a:
                    assert q*h*gs == flat[i]
                # Independent flips give exact per-output endpoints.
                low[i] += min(0, -2*h*gs)
                high[i] += max(0, -2*h*gs)
                for j, t in g.items():
                    _, u, v = j
                    entry = chi(mul(alpha, r) ^ mul(a, u) ^ dot[y][v])
                    assert entry == h*t
                    direct[i] += (eps-1)*entry*x[j]
                    if alpha == a == v == 0:
                        assert (i, j) not in probes
                        probes[i, j] = eps*entry

    assert len(set(lines.values())) == len(probes) == q**3
    recovered = {(r, b): probes[(0, 0, b ^ r), (r, N[b], 0)] for r, b in lines}
    assert recovered == flips
    # q Y^T A x, followed by the transposed line sums.
    first = transform(raw, 0)
    scatter = {}
    for (r, b), line in lines.items():
        coeff = sum(chi(mul(a, N[b]))*first[r, a, line[a]] for a in F)
        assert coeff == q*q*gx[r, b]
        for a, y in enumerate(line):
            assert (r, a, y) not in scatter
            scatter[r, a, y] = (recovered[r, b]-1)*chi(mul(a, N[b]))*coeff
    assert scatter.keys() == raw.keys()
    correction = transform(scatter, 0)
    assert all(q*q*(direct[i]-raw[i]) == correction[i] for i in points)
    peak = max(max(high.values()), -min(low.values()))
    assert peak == 160 <= 3*q*q - 2*q
    print(f"512 rectangles and pivots OK, sample action OK, raw peak={peak}")


if __name__ == "__main__":
    supports()
    phases()
    action()
