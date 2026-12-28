"""Independent rational controls for the three-query margin and fixed scores."""
from fractions import Fraction as F
from itertools import combinations, product

N, K, R, L, C = 64, 16, 63, 260, 4096
RHO, RAD = F(4, 5), F(1, 320)
GAMMA, EPS = F(1, 2**50), F(1, 2**54)


def margins():
    # Three rational unit vectors. The two low-linked vectors average to 3/5
    # times the first. The low threshold is negative at the optimum.
    points = [(5, 0), (3, 4), (3, -4)]
    high, low = F(3, 5), F(-7, 25)
    assert [F(a*c+b*d, 25) for (a, b), (c, d) in combinations(points, 2)] == [high, high, low]
    assert (1+low)/2 == high**2
    dets = [1+2*a*b*c-a*a-b*b-c*c for a, b, c in product((high, low), repeat=3)]
    assert min(dets) == 0 and dets.count(0) == 3
    print("r=3 threshold", (high+low)/2, "margin", (high-low)/2, "singular patterns", dets.count(0))

    def failed_splits(delta):
        d, h = RHO-delta, RHO+delta
        means = {m: (1+(m-1)*d)/m for m in range(1, R)}
        assert min(means.values()) > 0
        return [p for p in range(1, R//2+1) if means[p]*means[R-p] <= h*h]

    lo, hi = F(3226629203, 10**12), F(3226629204, 10**12)
    assert RAD < lo < hi and failed_splits(lo) == [] and failed_splits(hi) == [31]
    # Varying the diagonal can shrink the cosine gap.
    assert RHO < (RHO+RAD)/(1+RAD) == F(257, 321) < RHO+RAD
    exponents = [i+126*i*i for i in range(R)]
    assert len({x+y for x, y in combinations(exponents, 2)}) == 1953
    print("r=63 strict at", lo, "obstruction at", hi, "split 31+32, distinct exponent sums 1953")


def contrasts():
    # Intercept and slope times 64. Sum the affine tail in closed form.
    lines = [(0, 0)]
    for j in range(1, K):
        lines.extend(((128-256*j, 128), (128*j, -64)))
    lines.extend((-1984-64*s-s*(s+1), 64+2*s) for s in range(32))
    lines.append((-65536, 0))
    assert len(lines) == N
    visible = [(a, a+L*b, a) for a, b in lines]
    extra = [(0, -L*b, L*b) for _, b in lines]
    head = max(F(sum(x*x for x in row), (64*C)**2) for row in visible)
    full = 1+max(F(sum(x*x for x in row), (64*C)**2) for row in extra)
    assert head == F(3, 16) < 1 and full == F(135297, 131072) < 2
    print("max squared visible prefix", head, "prescribed factor", full)

    # Every winner beats every outsider at both ends of its interval.
    # Scores are affine, so no internal membership change is missed.
    cuts = [*range(32), *range(33, 64), L]
    samples, rows = [], []
    for left, right in zip(cuts, cuts[1:]):
        t = min(left+right, 128)  # twice a strict witness
        assert 2*left < t < 2*right
        samples.append(t)
        scores = [2*a+t*b for a, b in lines]
        order = sorted(range(N), key=scores.__getitem__, reverse=True)
        assert scores[order[K-1]] > scores[order[K]] and order[-1] == N-1
        rows.append([4*(i in order[:K])-1 for i in range(N)])
        for end in (left, right):
            z = [a+end*b for a, b in lines]
            low, high = min(z[i] for i in order[:K]), max(z[i] for i in order[K:])
            if end in (0, L):
                assert low > high
            else:
                assert low == high and z.count(low) == 2
    assert len(set(map(tuple, rows))) == len(samples) == R
    for u, v in product(samples, repeat=2):
        w = 2*L-u-v
        assert min(w, u, v) > 0
        for (a, b), (x, y, z), (e, f, g) in zip(lines, visible, extra, strict=True):
            dot = w*x+u*y+v*z
            assert dot == L*(2*a+u*b) and dot+w*e+u*f+v*g == L*(2*a+v*b)
    print("strict masks", len(rows), "interior ordered pairs", len(samples)**2)
    # x = (-16, 0, 1). Center, then remove the shared epsilon/C factor.
    dots = [F(sum(m*(L*b-15*a) for m, (a, b) in zip(row, lines)), 4*64) for row in rows]
    assert max(dots[:31]) == F(-2875, 8) and min(dots[31:]) == F(2925, 8)
    nu2 = (EPS*min(map(abs, dots))/(24*C))**2 / (2*(16**2+1))
    assert 0 < F(R, R-1)*nu2 < F(3226629203, 10**12)-RAD
    print("separator extremes", max(dots[:31]), min(dots[31:]), "nu squared", nu2)
    return rows


def multiply(left, right):
    cols = list(zip(*right, strict=True))
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in left]


def inverse(rows):
    # Solve [1^T, 4V^T] stacked vertically against [0, 64I] for 16A.
    basis = [[1]*N]+rows
    rhs = [[64*(i == j) for j in range(1, N)] for i in range(N)]
    aug = [list(map(F, x+y)) for x, y in zip(basis, rhs)]
    for j in range(N):
        i = next(i for i in range(j, N) if aug[i][j])
        aug[i], aug[j] = aug[j], aug[i]
        pivot = aug[j][j]
        aug[j] = [x/pivot for x in aug[j]]
        for i, row in enumerate(aug):
            if i != j and (c := row[j]):
                aug[i] = [x-c*y for x, y in zip(row, aug[j])]
    a = [[int(x) for x in row[N:]] for row in aug]
    assert multiply(basis, a) == rhs
    b = F(max(sum(map(abs, row)) for row in a), 16)
    ell = F(max(sum(map(abs, row)) for row in rows), 4)
    assert b == F(1923, 16) and ell == 24
    p = 2*EPS**2
    y = GAMMA*(1+RAD)*b**2
    floor = GAMMA*(1-RHO-R*RAD)-R*p*ell**2
    safety = (1-y-p)*floor / (R*ell**2*(y/2+p)**2)
    assert 1-y-p > 0 and F(18, 10) < safety < F(19, 10)
    print("inverse row bound", b, "contrast bound", ell, "Schur ratio in (1.8, 1.9)")
    return a


def positive(matrix):
    # Fraction-free elimination gives the leading minors as successive pivots.
    prev = 1
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        tail = []
        for row in matrix[1:]:
            quot = []
            for x, y in zip(row[1:], matrix[0][1:]):
                q, rem = divmod(pivot*x-row[0]*y, prev)
                assert rem == 0
                quot.append(q)
            tail.append(quot)
        prev, matrix = pivot, tail


def flip(rows, a):
    # Positive definiteness of G - n p I suffices for any prescribed block
    # whose row norms squared are bounded by p. No root approximations.
    p = 2*EPS**2
    den = 320*(N*p).denominator
    unit = den*GAMMA/320
    assert (unit/(2*16**2)).denominator == 1
    step = int(unit/(2*16**2))
    for edge in (255, 257):
        u = [[320 if i == j else 255 for j in range(R)] for i in range(R)]
        u[0][1] = u[1][0] = edge
        y = multiply(multiply(a, u), list(zip(*a)))
        g = [[den+step*(2*y[i][j]-y[i][i]-y[j][j]) for j in range(N)] for i in range(N)]
        assert all(g[i][i] == den for i in range(N))
        recovered = multiply(multiply(rows, g), list(zip(*rows)))
        assert recovered == [[16*unit*x for x in row] for row in u]
        for i in range(N):
            g[i][i] -= int(N*p*den)
        positive(g)
        print("first edge", F(edge, 320), "other edges 255/320, positive residual pivots", N)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    margins()
    w = contrasts()
    flip(w, inverse(w))
