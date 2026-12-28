"""Independent exact checks for the finite capped product examples. Run at the project root."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, lcm
from pathlib import Path


def table(m, n, entry):
    return tuple(tuple(entry(i, j) for j in range(n)) for i in range(m))


def trans(a):
    return tuple(zip(*a, strict=True))


def mul(a, b):
    cols = trans(b)
    assert len(a[0]) == len(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, c)) for c in cols) for row in a)


def scale(t, a):
    return tuple(tuple(t*x for x in row) for row in a)


def combine(a, b, t=1):
    assert (len(a), len(a[0])) == (len(b), len(b[0]))
    return table(len(a), len(a[0]), lambda i, j: a[i][j]+t*b[i][j])


def join(*blocks):
    return tuple(sum(parts, ()) for parts in zip(*blocks, strict=True))


def sq(a):
    return sum(x*x for row in a for x in row)


def gap(a, b):
    return sq(combine(a, b, -1))


def rank_bound(a, r):
    """Use Gram characteristic coefficients, independently of pivot selection."""
    d = lcm(*(x.denominator for row in a for x in row))
    z = tuple(tuple(x.numerator*(d//x.denominator) for x in row) for row in a)
    if len(z) > len(z[0]):
        z = trans(z)
    gram, size = mul(z, trans(z)), len(z)
    c = table(size, size, lambda i, j: int(i == j))
    e = [1]
    for j in range(1, r+2):
        tmp = mul(gram, c)
        coeff, rem = divmod(sum(tmp[i][i] for i in range(size)), j)
        assert rem == 0 and (coeff > 0 if j <= r else coeff == 0)
        e.append(coeff)
        c = table(size, size, lambda i, l: coeff*(i == l)-tmp[i][l])
    return Q(e[r], d*d*e[r-1])


def verify(m, k, n, b, delta=None):
    assert 2 <= k <= min(m, n) and b >= 3+(m == k)+(n == k)
    modes = [1] if n > k else [1, 3, 5]
    p = 2**b//(2*len(modes)+2)
    N = 2+2*len(modes)*(p-1)
    j0 = 1 if m == k else 2
    extra = range(j0+1, j0+k-1)
    g = ((1,),)*m
    c = tuple((int(i == j0)-int(i == 0),) for i in range(m))
    aug = table(m, k-2, lambda i, j: 1+int(i == extra[j]))
    t = ((4, 3)+(0,)*(k-2)+(1,)*(n-k),)
    w = ((Q(-3, 5), Q(4, 5))+(0,)*(n-2),)
    R = table(k, n, lambda i, j: int(i == (j if j < k else 0)))
    I = table(k, k, lambda i, j: int(i == j))
    unit = trans(I)
    f = [((a,), (s,))+((0,),)*(k-2) for a, s in [(1, 1), (2, 3)]]
    low = [g, scale(2, g)]
    base = join(g, combine(scale(2, g), c), aug)
    zero = ((0,)*n,)
    S = mul(base, t+zero+R[2:])
    high = []
    for i in range(1, p):
        x = table(m, 1, lambda a, _: 1+(a == j0)*(j0-1+Q(i, 4*p)))
        y = table(m, 1, lambda a, _: 1+(a == 1))
        high.append(join(x, y, table(m, k-2, lambda a, j: x[a][0]+(a == extra[j]))))
    highs = [(i, j, l, mul(h, f[j]), scale(l, mul(h, R)))
             for i, h in enumerate(high) for j, l in product(range(2), modes)]
    targets = [set(low+[row[3] for row in highs]), {S, *(row[4] for row in highs)}]
    assert [len(v) for v in targets] == [2*p, len(modes)*(p-1)+1]
    bounds = [Q(1)]+[gap(a, b0) for group in targets for a, b0 in combinations(group, 2)]
    pair0 = join(S, g)+join(S, low[1])
    bounds.extend([rank_bound(S, k-1), rank_bound(pair0, k)])
    bounds.extend(rank_bound(mul(h, join(*f)), 2) for h in high)
    bounds.extend(rank_bound(z, k) for z in targets[1] if z != S)
    stacks = set()
    for i, j, l, F, T in highs:
        for a in low:
            stacks.add(join(T, F)+join(S, a))
            if m > k:
                stacks.add(join(T, a))
        if n > k:
            stacks.add(T+S)
        for ii, jj, ll, FF, TT in highs:
            if (j, l) != (jj, ll):
                stacks.add(join(T, F)+join(TT, FF))
            stacks.update(join(T, a)+join(TT, FF) for a in low)
            if m > k and i != ii:
                stacks.add(join(T, TT))
    bounds.extend(rank_bound(mat, k+1) for mat in stacks)
    floor = min(bounds)
    mu = Q(isqrt(int(floor*10**80)), 10**40)
    if delta is None:
        delta = min(mu/10, Q(1, 100*k))*Q(99999, 100000)
    assert 0 < 10*delta < mu and mu**2 <= floor and 100*k*delta < 1
    assert sq(c) == 2 and sq(w) == 1
    assert sq(mul(trans(c), join(S, g))) == sq(mul(S, trans(w))) == 0
    D = combine(S, mul(c, w), delta)
    assert rank_bound(D, k) and rank_bound(join(D, g)+join(D, low[1]), k+1)

    # Verify positive local labels and the extra-bit code on every draw.
    E = table(k, k, lambda i, j: I[i][j]+Q(1, 10*k))
    Ei = table(k, k, lambda i, j: I[i][j]-Q(1, 11*k))
    P = join(*f, *(trans((e,)) for e in unit[2:]))
    Pi = ((3, -2)+(0,)*(k-2), (-1, 1)+(0,)*(k-2))+I[2:]
    assert mul(E, Ei) == mul(P, Pi) == I
    raw = combine(t, w, -2*delta)+scale(delta, w)+R[2:]
    labels = [set(), set(), set()]
    for i, j, l, F, T in highs+[(None, j, 0, low[j], D) for j in range(2)]:
        if i is None:
            B, v, W = base, scale(j+1, trans((unit[0],))), raw
            code = B, v, W
        else:
            B, v, W = high[i], f[j], scale(l, R)
            code = mul(B, P), trans((unit[j],)), mul(Pi, W)
        src = mul(B, Ei), mul(E, v), mul(E, W)
        for seen, word in zip(labels, src):
            seen.add(word)
            assert all(x > 0 for row in word for x in row)
        for U, v1, W1 in [code, src]:
            assert mul(U, v1) == F and mul(U, W1) == T
    assert [len(seen) for seen in labels] == [p, 4, len(modes)+1]
    if n == k:
        for j, ratio in enumerate([Q(25, 3), Q(25, 2)]):
            diag = [Q(25, 4), ratio]+[1]*(k-2)
            U = table(m, k, lambda i, a: D[i][a]/diag[a])
            W = table(k, k, lambda a, l: diag[a]*(a == l))
            assert mul(U, W) == D and mul(U, f[j]) == low[j]

    for eps in [Q(1, 7), delta/10**20]:
        U = join(g, scale(eps, c), aug)
        assert mul(U, t+scale(delta/eps, w)+R[2:]) == D
        assert sum(gap(mul(U, f[j]), low[j]) for j in range(2)) == 20*eps**2
    cut = 4*delta**2
    K2 = max(1, 2*m*n*k**2/(mu-2*delta)**2)

    def converse(L, err, A):
        # sqrt(err) + sqrt(K2*A^4*L) >= sqrt(cut), without square roots
        term = K2*A**4*L
        assert err+term >= cut or 4*err*term >= (cut-err-term)**2

    rot = ((Q(3, 5), Q(-4, 5))+(0,)*(k-2), (Q(4, 5), Q(3, 5))+(0,)*(k-2))+I[2:]
    assert mul(rot, trans(rot)) == I
    ncap = nmix = 0
    for A, frac in product([16, Q(47, 2), 2**19], [1, Q(1, 3), Q(1, 10**30), 0]):
        rho = frac*delta
        eta, sigma = 8*rho/A**2, Q(7, 5)
        lowU = join(combine(g, c, -sigma*eta), scale(eta, c), aug)
        lowW = t+(combine(scale(sigma, t), w, rho/eta) if rho else zero)+R[2:]
        A1, A2 = A*Q(1, 4), Q(4)/A
        shared = [scale(A1, U) for U in [lowU]+high]
        first = [scale(A2, v) for v in f]
        second = [scale(A2, W) for W in [lowW]+[scale(l, R) for l in modes]]
        # Test the words both before and after an orthogonal coordinate change.
        for G in [I, rot]:
            us = [mul(U, G) for U in shared]
            vs = [mul(trans(G), v) for v in first]
            ws = [mul(trans(G), W) for W in second]
            assert max(abs(x) for w0 in us+vs+ws for row in w0 for x in row) <= A
            for i, j, l, F, T in highs:
                assert mul(us[i+1], vs[j]) == F and mul(us[i+1], ws[1+modes.index(l)]) == T
            U, W = us[0], ws[0]
            L = sum(gap(mul(U, vs[j]), low[j]) for j in range(2))
            err = 2*gap(mul(U, W), D)
            assert L == Q(32, 5)*(2*rho)**2/A**4 and err == 4*(delta-rho)**2
            converse(L, err, A)
            ncap += 1
            if not rho:
                assert L == 0 and err == cut
                continue
            assert L+err < cut
            u = combine(vs[1], vs[0], -2)
            assert sq(u)*m*k*A**2 >= 5*(mu-2*delta)**2
            proj = combine(I, mul(u, trans(u)), -Q(1)/sq(u))
            V = mul(U, proj)
            assert sq(mul(V, u)) == 0 and gap(U, V)*(mu-2*delta)**2 <= m*k*A**2*L
            assert gap(D, mul(V, W)) >= 2*delta**2
            assert 2*gap(mul(U, W), mul(V, W)) <= K2*A**4*L
            # Same books. A second local rule switches both low labels and low W.
            badL = sum(gap(mul(U, vs[1-j]), low[j]) for j in range(2))
            badE = 2*gap(mul(U, ws[1]), D)
            assert badL+badE > cut
            converse(badL, badE, A)
            prob = (cut-err)/(2*(1+badL+badE))
            mixedE = (1-prob)*err+prob*badE
            assert 0 < prob < 1 and mixedE < cut
            converse((1-prob)*L+prob*badL, mixedE, A)
            nmix += 1
    print(f"m={m} k={k} n={n} b={b} N={N} rank-{k+1} stacks={len(stacks)} cap={ncap} mixtures={nmix}")
    return N, len(stacks)


if __name__ == "__main__":
    data = Path("artifacts/tc-overnight/shared/theory/check_shape_rate.txt")
    print("Author fixture dimensions and rational deltas")
    for line in data.read_text().splitlines():
        parts = line.split()
        sizes = verify(*map(int, parts[4:8]), Q(parts[11]))
        assert sizes == (int(parts[9]), int(parts[14]))
    print("Additional shapes at 99.999% of the independent strict bound")
    for shape in [(5, 5, 8, 4), (8, 5, 5, 4), (3, 2, 5, 4)]:
        verify(*shape)
