"""Exact finite fixtures for the dimension and rate theorem. No data or model."""
from fractions import Fraction as Q
from itertools import combinations, product
from check_rectangular_rate import (matrix, tr, mul, scale, diff, norm2, inv, values,
                                    check_row, change, col, peak)


def join(*args):
    assert len(set(map(len, args))) == 1
    return tuple(sum(rows, ()) for rows in zip(*args))


def basis(m, i):
    return tuple((Q(i == j),) for j in range(m))


def plus(x, y):
    return diff(x, scale(-1, y))


def singular(a, rank):
    """Rank, and rational lower bound via a pivot minor. No eigenvalue rounding."""
    z, r, minor = list(map(list, a)), 0, Q(1)
    for i in range(len(z[0])):
        j = next((j for j in range(r, len(z)) if z[j][i]), None)
        if j is None:
            continue
        z[r], z[j] = z[j], z[r]
        d = z[r][i]
        minor *= abs(d)
        for j in range(r+1, len(z)):
            if z[j][i]:
                f = z[j][i]/d
                z[j] = [x-f*v for x, v in zip(z[j], z[r])]
        r += 1
    assert rank == r, (rank, r, a)
    return minor / max(1, sum(map(abs, values(a))))**(rank-1)


def example(m, k, n, b):
    d = 1 if n > k else 3
    p = 2**b//(2*(1+d))
    assert b >= 3+(m == k)+(n == k)
    modes = (1,) if d == 1 else (1, 3, 5)
    g = matrix(*([(1,)]*m))
    c = diff(basis(m, 1+(m > k)), basis(m, 0))
    extras = range(2+(m > k), k+(m > k))
    z = tuple(plus(g, basis(m, j)) for j in extras)
    base = join(g, plus(scale(2, g), c), *z)
    unit = tuple(basis(k, i) for i in range(k))
    r = join(*unit, *([unit[0]]*(n-k)))
    t = matrix((4, 3)+(0,)*(k-2)+(1,)*(n-k))
    w = matrix((Q(-3, 5), Q(4, 5))+(0,)*(n-2))
    jmat = r[2:]
    zero = matrix([0]*n)
    low = mul(base, t+zero+jmat)
    a = matrix((1, 2))
    f = matrix((1, 2), (1, 3), *([(0, 0)]*(k-2)))
    P = join(f, *unit[2:])
    y = plus(g, basis(m, 1))
    h = []
    for i in range(1, p):
        x = plus(g, scale((m > k)+Q(i, 4*p), basis(m, 1+(m > k))))
        h.append(join(x, y, *(plus(x, basis(m, j)) for j in extras)))
    high = [(i, l, j, scale(l, mul(x, r)), mul(x, col(f, j)))
            for i, x in enumerate(h) for l in modes for j in range(2)]
    nf = [scale(i, g) for i in [1, 2]]
    fs = list(dict.fromkeys(nf+[z[-1] for z in high]))
    ss = list(dict.fromkeys([low]+[z[-2] for z in high]))
    assert (len(fs), len(ss)) == (2*p, d*(p-1)+1)
    bounds = [Q(1)]
    for pair in (fs, ss):
        for u, v in combinations(pair, 2):
            bounds.append(peak(diff(u, v)))
    bounds += [singular(low, k-1), singular(join(low, g)+join(low, scale(2, g)), k)]
    for x in h:
        bounds.append(singular(mul(x, f), 2))
    calls = 0
    seen = set()

    def test(mat):
        nonlocal calls
        if mat not in seen:
            bounds.append(singular(mat, k+1))
            calls += 1
            seen.add(mat)

    for i, l, j, s, v in high:
        bounds.append(singular(s, k))
        for u in nf:
            test(join(s, v)+join(low, u))
            if n > k:
                test(s+low)
            if m > k:
                test(join(s, u))
        for ii, ll, jj, ss1, vv in high:
            if (l, j) != (ll, jj):
                test(join(s, v)+join(ss1, vv))
            for u in nf:
                test(join(s, u)+join(ss1, vv))
            if m > k and i != ii:
                test(join(s, ss1))
    delta = min(Q(1, 200*k), min(bounds)/20)
    assert 0 < delta < Q(1, 100*k) and 10*delta < min(bounds)
    low_true = plus(low, scale(delta, mul(c, w)))
    assert singular(low_true, k) > 0
    assert singular(join(low_true, g)+join(low_true, scale(2, g)), k+1) > 0
    trans = matrix(*[[Q(i == j)+Q(1, 10*k) for j in range(k)] for i in range(k)])
    low_w = diff(t, scale(2*delta, w))+scale(delta, w)+jmat
    low_v = mul(unit[0], a)
    assert mul(base, low_w) == low_true
    N = 2+len(high)
    steps = 0
    for i, l, j, s, v in high+[(None, 0, j, low_true, u) for j, u in enumerate(nf)]:
        lo = i is None
        src = (base, col(low_v, j), low_w) if lo else (h[i], col(f, j), scale(l, r))
        assert check_row(change(*src, inv(trans)), v, s, positive=True) == (0, 0)
        upgrade = src if lo else (mul(h[i], P), unit[j], scale(l, mul(inv(P), r)))
        assert check_row(upgrade, v, s) == (0, 0)
        if lo and n == k:
            # W maps the coefficient low_w^{-1} low_v to f_j.
            newbase = join(col(f, j), *unit[1:])
            oldbase = join(col(low_v, j), *unit[1:])
            neww = mul(mul(newbase, inv(oldbase)), low_w)
            assert check_row((mul(s, inv(neww)), col(f, j), neww), v, s) == (0, 0)
        if lo:
            path = (join(g, scale(delta, c), *z), col(f, j), t+w+jmat)
            assert check_row(path, v, s) == (2*delta**2*(1, 3)[j]**2, 0)
            cut = (join(g, scale(0, c), *z), col(f, j), t+zero+jmat)
            assert check_row(cut, v, s) == (0, 2*delta**2)
        for A, rho in product((16, 1000), (delta, delta/10**5)):
            eta, sig = 8*rho/A**2, Q(7, 5)
            cols = (diff(g, scale(sig*eta, c)), scale(eta, c))
            first = join(*cols, *z) if lo else h[i]
            second = t+plus(scale(sig, t), scale(rho/eta, w))+jmat if lo else scale(l, r)
            triple = (scale(Q(A, 4), first), scale(Q(4, A), col(f, j)),
                      scale(Q(4, A), second))
            costs = check_row(triple, v, s, A)
            expected = (2*eta**2*((1, 3)[j]-sig*(1+j))**2, 2*(delta-rho)**2)
            assert costs == (expected if lo else (0, 0))
            steps += 1
    keep = [(x, y0, q) for x in range(1, p+1) for y0 in range(1, 2**b//x+1)
            for q in range(1, 2**b//(x*y0)+1)
            if x*y0 >= 2*p and y0*q >= 2*(d+1) and x*q >= d*(p-1)+1
            and (m == k or (x >= p and q >= d))
            and (n == k or (q >= 2 and x >= p-1))]
    assert keep == [(p, 2, 1+d)], keep
    print("m k n b", m, k, n, b, "N", N, "delta", delta, "stack tests", calls,
          "split", *keep[0], "cap", steps)


if __name__ == "__main__":
    for k, rows, cols in product((2, 3), (0, 1), (0, 1)):
        example(k+rows, k, k+cols, 5-rows-cols)
    example(6, 4, 7, 4)
    example(4, 3, 3, 6)
