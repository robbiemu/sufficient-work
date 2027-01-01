"""Run python3 -B artifacts/hs-flags/slices_check.py (Python 3.10+).

Exact finite checks for slices.md. Small lists, shifts, cutoffs and averaging
maps exercise the algebra only. No compiler, expander, asymptotic estimates
or general flag solver are tested. All examples are deterministic.
"""

from fractions import Fraction as F
from math import ceil, isqrt


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mv(A, v):
    return [dot(row, v) for row in A]


def peak(x):
    return max(map(abs, x))


def neg(x):
    return [-a for a in x]


def walsh(d):
    return [[(-1)**(i & j).bit_count() for j in range(d)] for i in range(d)]


def check_flat():
    A = walsh(4)
    A[-1] = neg(A[-1])
    w = [F(1, 2), F(1, 4), F(1, 4), 0]
    assert [i for i, a in enumerate(w) if a > (1+F(1, 5))/4] == [0]
    start = [-4, -2, 7, -1, -4, 3, -6, 5]
    end = [-5, 2, 6, -3, -5, 1, -3, 8]
    for point, center, score in [(start, [0]*8, F(-25, 256)), (end, start, F(-1, 4))]:
        y = [F(a, 8) for a in point]
        v = y[:4]
        Uv = [a/2 for a in mv(A, v)]
        assert Uv[0] == 0 and y[4:] == v[:1]+Uv[1:]
        assert peak(y) <= 1 and v[0]+v[2]-v[3] == F(1, 2)
        assert dot(w, [a*a for a in Uv])-dot(v, v)/4 == score
        # t=1/2, T=4. At the closest measurement we hit 2*tau exactly.
        assert min(abs(a/2-F(b, 16))/8 for a, b in zip(y, center)) == F(2, 256)


def check_units():
    # (5) with J = Walsh(2)/2, subtotal v[0]+v[1]=1/2 and b on the slice.
    def graph(v, g, f):
        jv = [a/2 for a in mv(walsh(2), v)]
        return v + [a+b for a, b in zip(g, jv)] + [a-b for a, b in zip(g, jv)] + f

    T, tau, r = 4, F(1, 2**18), 2**24
    gamma = 8*T*tau
    h, q, w = [2*gamma, -2*gamma], [2*gamma, 4*gamma], [2*gamma]*2
    b = graph([F(1, 4)]*2, [0]*2, [0]*2)
    u = graph(h, q, w)
    y = [a+r*c for a, c in zip(b, u)]
    assert sum(y[:2]) == F(1, 2) and peak(u) <= 2
    assert y == graph(y[:2], [r*a for a in q], [r*a for a in w])
    centers = graph(h, [0]*2, [0]*2)[2:6]  # +/- Jh
    assert all(abs(a) > gamma for a in u)
    assert all(abs(a-c)/(4*T) > 2*tau for a, c in zip(u[2:6], centers))
    # A logical shift of just q would leave every paired measurement clear,
    # as would any logical shift bounded by 4*a_*gamma for a_*=2.
    wrong = graph(y[:2], q, y[6:])
    assert 8*gamma/r/(4*T) <= tau
    assert all(abs((a-b0)/r-c)/(4*T) <= tau for a, b0, c in
               zip(wrong[2:6], b[2:6], centers))


def check_rectangles():
    # Enlarge eta to 1/2 so three distinct cutoffs occur at D=16.
    D, eta = 16, F(1, 2)
    A = walsh(D)
    U = [F(2+(j >= 9), 32) for j in range(D)]
    V = [F(1, 8)]*D
    b = [F(9-2*(p % 2), 128) for p in range(D)]
    u = [(-1)**(p+1)*3*a/4 for p, a in enumerate(b)]
    assert sum(b) == 1 and sum((a+c)**2 for a, c in zip(U, V)) <= 1
    rows = sorted(range(D), key=lambda p: -b[p])
    cols = sorted(range(D), key=lambda j: -abs(U[j]*V[j]))
    diag = [0]*D
    cuts = {0}
    for rank, j in enumerate(cols, 1):
        ell = 1 << (rank.bit_length()-1)
        t = min(D, 1 << (ceil(D/(ell*eta**2))-1).bit_length())
        cuts.add(t)
        diag[j] = U[j]**2+V[j]**2+2*U[j]*V[j]*sum(u[p]*A[p][j] for p in rows[:t])
    assert sorted(cuts) == [0, 4, 8, 16] and min(diag) >= 0 and sum(diag) <= 1

    def moments(group, j):
        data = [((b[p]+s*u[p])/2, U[j]+s*A[p][j]*V[j]) for p in group for s in (-1, 1)]
        mean = sum(w*a for w, a in data)/sum(w for w, _ in data)
        return sum(w*a*a for w, a in data), sum(w*(a-mean)**2 for w, a in data)

    blocks = [rows[l:r] for l, r in zip(sorted(cuts), sorted(cuts)[1:])]
    errors = []
    for j in cols:
        actual, pooled = moments(rows, j)
        errors.append(abs(actual-diag[j]))
        assert sum(moments(block, j)[1] for block in blocks) <= diag[j]
        if j == 0:
            assert pooled > diag[j]  # Centering across cutoffs breaks (7).
    assert sum(errors[:7]) == 0 < sum(errors[7:15]) <= 2*eta
    assert 0 < errors[-1] <= 2*eta and sum(errors) == F(111, 8192)
    print("diagonal L1 error, covariance blocks", sum(errors), len(blocks))


def check_filter():
    # Apply the proposed inverse to each unit residual and substitute in (8).
    for a in (3, 7):
        for x in map(F, [0, F(1, 2), 1, 2, 16]):
            for j in range(a+1):
                h = [(x**(i-j) if i >= j else -x**(a+i-j))/(1+x**a)
                     for i in range(a+1)]
                assert peak(h) <= 1
                residual = [h[0]+h[a]]+[h[i]-x*h[i-1] for i in range(1, a+1)]
                assert residual == [int(i == j) for i in range(a+1)]
                if (x, a, j) == (2, 3, 0):
                    assert h == [F(t, 9) for t in (1, 2, 4, 8)]
    # lambda=1/8. Even 65536 steps suffice on the low modes at D=16,64.
    assert 511**65536 * 64**16 < 512**65536


def first_clear(a, T, tau, t):
    # a=u/t, t>0. All gray bits set. Compute the first clear grid index
    # without materializing the grid, and check it and its predecessor.
    center = tau*ceil((a-2*T*tau/t)/tau)
    assert -T < center <= T
    assert abs(a-center)*t <= 2*T*tau < abs(a-center+tau)*t
    return center


def check_scored(A):
    # Build the weighted Gram matrix from the actual 4d sign rows. Scale
    # V by 2d and the weights by 2*b_sh*d^2. Opposite signs contribute equally.
    d = len(A)
    root, D, W = isqrt(d), 4*d, walsh(d)
    assert d in (4, 16)
    raw = [a+neg(a)+w+neg(w) for a, w in zip(A, W)]
    raw += [a+neg(a)+neg(w)+w for a, w in zip(A, W)]
    raw += [w*4 for w in W]+[w*2+neg(w)*2 for w in W]
    assert {abs(a) for row in raw for a in row} == {1}
    assert all(dot(r, s) == D*(i == j) for i, r in enumerate(raw) for j, s in enumerate(raw))
    shifts = [*range(1, d), 1]  # Small finite list, b_sh=d.
    mass = 2*len(shifts)*d*d
    bank = [([1]*(2*d)+[root]*(2*d), range(d), d*len(shifts))]
    for s in shifts:
        # On 2 or 4 bits, zero the pivot of s and pair two remaining bits.
        pivot = s & -s
        bits = [1 << k for k in range(d.bit_length()-1) if 1 << k != pivot]
        mask = sum(bits[:2]) if d == 16 else 0
        mod = [(-1)**(mask != 0 and ((i ^ (s if i & pivot else 0)) & mask) == mask)
               for i in range(d)]
        assert all(mod[i] == mod[i ^ s] for i in range(d))
        assert peak(mv(W, mod)) <= 2*root
        block = [root*a for a in mod]
        odd = [2*d+i for i in range(d) if W[i][s] == -1]
        bank.append((block+neg(block)+[0]*(2*d), odd, 2*(d-1)))
    bank.append(([0]*D, [0], d*len(shifts)))
    assert sum(len(rows)*w for _, rows, w in bank) == mass
    assert all(dot(v, v) <= (2*d)**2 for v, _, _ in bank)
    assert all(sum(v[j]**2 for v, _, _ in bank) <= len(bank)*d for j in range(D))
    terms = [(w, [a*b for a, b in zip(raw[i], v)]) for v, rows, w in bank for i in rows]
    scale = d*mass
    M = [[sum(w*r[i]*r[j] for w, r in terms) for j in range(D)] for i in range(D)]
    for i in range(D):
        assert M[i][i] == scale//2
        M[i][i] -= scale//2  # Now M = scale * M_1.

    # Check both mean spaces and every two-dimensional contrast block.
    for j in [*range(d), *range(2*d, 3*d)]:
        assert all(row[j]+row[j+d] == -(scale//2)*(i in (j, j+d)) for i, row in enumerate(M))
    zero_modes = 0
    for i, w in enumerate(W):
        p = F(sum(w[s] < 0 for s in shifts), len(shifts))
        upper = F(1, d)+2*(1-F(1, d))*p-F(1, 2)
        t = mv(W, mv(A, w))  # d H_W^T H_A w
        e = [d*a for a in w+neg(w)]+[0]*(2*d)
        f = [0]*(2*d)+t+neg(t)
        assert mv(M, e) == [scale*(upper*a+F(b, root)) for a, b in zip(e, f)]
        assert mv(M, f) == [scale*(F(a, root)+F(b, 2)) for a, b in zip(e, f)]
        if i:
            assert p >= F(2, 5)
            zero_modes += upper/2 == F(1, d)
            if d == 16:
                assert (upper-F(1, 8))*F(3, 8) > F(1, d)  # Both eigenvalues > 1/8.
    assert zero_modes == (d == 4)

    sums = list(map(sum, A))
    x = [F(1, 4)]*d
    y = [F(-a, 4*d*root) for a in mv(W, sums)]
    v = x+neg(x)+y+neg(y)
    assert peak(v) <= F(1, 4) and sum(v[:d])-sum(v[d:2*d]) == d//2
    assert mv(M, v) == [-a*scale/2 for a in v]
    for V, _, _ in bank:
        assert peak(mv(raw, [a*b for a, b in zip(v, V)])) <= d  # Even unweighted tests.
    if d == 4:
        assert y == [F(a, 8) for a in (-1, -1, -1, 1)]
    # One toy grid on the two readout blocks, with higher coefficients zero.
    # Choose opposite clear edges so the grid errors do not cancel.
    h = [F(a, 8) for a in W[1]]
    T, tau, t = 2, F(1, 8192), F(1, 2)
    third = [first_clear(a+b, T, tau, t) for a, b in zip(h, y)]
    fourth = [-first_clear(b-a, T, tau, t) for a, b in zip(h, y)]
    estimate = [-2*root*a for a in mv(W, [c-e for c, e in zip(third, fourth)])]
    assert 0 < peak(a-b for a, b in zip(estimate, sums)) < F(1, 2)
    assert list(map(round, estimate)) == sums
    print("scored order, extra zero modes, decoded sums", d, zero_modes, sums)
    return sums


def check_comparison():
    # d=16, q=8. B0 picks one of eight neighbors per row.
    d = 16
    left = [i % 8 for i in range(d)]
    right = [(2*i+1+2*(i//8)) % 8 for i in range(d)]
    total, signs = [0]*8, []
    for j, k in zip(left, right):
        s = 1 if total[j] <= total[k] else -1
        signs.append(s)
        total[j] += s
        total[k] -= s
    assert 0 < dot(total, total) <= 2*d and sum(map(abs, total)) <= d
    # Choose higher-level contribution B0*c aligned with this residual.
    c = [F(1 if a >= 0 else -1, 8) for a in total]
    T, tau = 2, F(1, 512)
    A = walsh(d)
    for other in ([A[0], A[2], A[1], *A[3:]], [[-a[0], *a[1:]] for a in A]):
        delta = sum(((sum(a)-sum(b))//2)**2 for a, b in zip(A, other))
        xi = F(1, 2*(1+d*delta))
        z = signs+neg(signs)
        coeff = [s*xi-c[j] for s, j in zip(z, left+right)]
        assert peak(coeff) <= 1
        # t=1, all gray bits set. Flip one forced set to clear at -T.
        grid = [first_clear(a, T, tau, 1) for a in coeff]
        assert abs(coeff[0]+T)/(2*T) >= 2*tau
        grid[0] = -T
        result = dot(z, grid)/d
        assert abs(result-2*xi) <= 8*T*T*tau+F(2*T, d)+peak(c)
        assert (result > F(1, 2)) == (delta == 0)
        print("comparison delta, decoded contrast", delta, result)


def check_reverse(A):
    # Moving call with d=4, p=1, L=2, G=3. B0 repeats each high coordinate
    # over one block. Plant a feasible solution with nonzero higher level.
    d, G, L, r = 4, 3, 2, F(1, 2)
    half = [F(1, 2)]*d
    tail = [F(sum(row), 2*d) for row in A]
    anchor = half+neg(half)+tail+neg(tail)
    v, u = [1, -1, 0, 1], [0, 1, -1, 1]
    z = [1, -1, 0, 0]+[-1, 1, -1, 1]*3
    b = [a+r*(v[i%d]-z[i]-L*u[i//d]) for i, a in enumerate(anchor)]
    g0 = [b[i]-anchor[i] for i in range(d)]
    offset = [(g0[i%d]+a-b[i])/r for i, a in enumerate(anchor)]
    assert peak(offset) == 4 and all(a.denominator == 1 for a in offset)
    assert [a+(r*F(v[i%d])-g0[i%d])/r-L*u[i//d] for i, a in enumerate(offset)] == z
    offset = [int(a) for a in offset]
    # Omit a common denominator at each update. ln(2n) < 4.
    steps, denom = 128*G*G*4, 64*G*G
    pos, minus, sums = [1]*16, [1]*16, [0]*16
    vs, us = [0]*d, [0]*4
    for _ in range(steps):
        diff = [a-b0 for a, b0 in zip(pos, minus)]
        v = [-G if sum(diff[j::d]) > 0 else G for j in range(d)]
        u = [1 if sum(diff[j:j+d]) > 0 else -1 for j in range(0, 16, d)]
        scores = [a+v[i%d]-L*u[i//d] for i, a in enumerate(offset)]
        assert peak(scores) <= 4*G and dot(diff, scores) <= sum(pos)+sum(minus)
        for i, a in enumerate(scores):
            pos[i] *= denom+a
            minus[i] *= denom-a
            sums[i] += a
        vs = [a+b0 for a, b0 in zip(vs, v)]
        us = [a+b0 for a, b0 in zip(us, u)]
    assert F(peak(sums), steps) <= F(7, 4)
    y = [(a+r*F(sums[i]+L*us[i//d], steps))/2 for i, a in enumerate(b)]
    assert y == [(a+g0[i%d]+r*F(vs[i%d], steps))/2 for i, a in enumerate(anchor)]
    assert sum(y[:d])-sum(y[d:2*d]) == d//2
    assert [2*d*(a-b0) for a, b0 in zip(y[2*d:3*d], y[3*d:])] == list(map(sum, A))
    print("reverse steps, averaged peak", steps, F(peak(sums), steps))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_flat()
    check_units()
    check_rectangles()
    check_filter()
    A4 = [[*row[:-1], -row[-1]] for row in walsh(4)]
    assert check_scored(A4) == [2, 2, 2, -2]
    A8 = [[a*(-1)**((j in (1, 2, 5)) ^ (i == 3)) for j, a in enumerate(row)]
          for i, row in enumerate(walsh(8))]
    doubled = [[a*s for a in row for s in pair] for row in A8 for pair in walsh(2)]
    recovered = check_scored(doubled)
    assert recovered[::2] == [2*sum(row) for row in A8] and not any(recovered[1::2])
    check_comparison()
    check_reverse(A4)
