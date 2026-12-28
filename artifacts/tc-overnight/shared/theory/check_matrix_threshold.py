"""Exact finite fixtures for matrix-threshold.md. Python standard library only."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product


def mat(rows):
    return tuple(tuple(map(Q, row)) for row in rows)


def fill(m, n, x=0):
    return ((Q(x),)*n,)*m


def ident(n):
    return mat([i == j for j in range(n)] for i in range(n))


def tr(a):
    return tuple(zip(*a))


def join(*blocks):
    assert len(set(map(len, blocks))) == 1
    return tuple(sum(rows, ()) for rows in zip(*blocks))


def mul(a, b):
    assert len(a[0]) == len(b)
    bt = tr(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in bt)
                 for row in a)


def scale(x, a):
    return tuple(tuple(x*y for y in row) for row in a)


def add(a, b):
    assert len(a) == len(b) and len(a[0]) == len(b[0])
    return tuple(tuple(x+y for x, y in zip(u, v)) for u, v in zip(a, b))


def sub(a, b):
    return add(a, scale(-1, b))


def entries(a):
    return [x for row in a for x in row]


def pos(a):
    return min(entries(a)) > 0


def norm2(a):
    return sum(x*x for x in entries(a))


def one(a):
    return sum(map(abs, entries(a)))


def echelon(a):
    t, i, piv, minor = list(map(list, a)), 0, [], Q(1)
    for j in range(len(a[0])):
        p = next((p for p in range(i, len(t)) if t[p][j]), None)
        if p is None:
            continue
        t[i], t[p] = t[p], t[i]
        v = t[i][j]
        minor *= abs(v)
        t[i] = [x/v for x in t[i]]
        for p, row in enumerate(t):
            if p != i and row[j]:
                t[p] = [x-row[j]*z for x, z in zip(row, t[i])]
        piv.append(j)
        i += 1
    return tuple(map(tuple, t)), piv, minor


def rank(a):
    return len(echelon(a)[1])


def bound(a, r=None):
    _, piv, minor = echelon(a)
    if r is not None:
        assert len(piv) == r, (r, len(piv))
    assert piv
    return minor/max(1, one(a))**(len(piv)-1)


def inv(a):
    n = len(a)
    z, piv, _ = echelon(join(a, ident(n)))
    assert piv == list(range(n))
    return tuple(row[n:] for row in z)


def right(a):
    return mul(tr(a), inv(mul(a, tr(a))))


def proj(a):
    """Project onto the rows of full-row-rank a."""
    return mul(right(a), a)


def orth(rows, fixed=()):
    out = ()
    for x in rows:
        a = fixed+out
        y = (x,) if not a else sub((x,), mul((x,), proj(a)))
        assert norm2(y) > 0
        out += y
    return out


def nullspace(a):
    z, piv, _ = echelon(a)
    n = len(a[0])
    rows = []
    for j in range(n):
        if j not in piv:
            x = list(ident(n)[j])
            for i, p in enumerate(piv):
                x[p] = -z[i][j]
            rows.append(tuple(x))
    return tuple(rows)


def overlap_test():
    """Linear exactness test including a 3-cycle invisible one label at a time."""
    def images(h, blocks):
        constraints = []
        for inds, rows in blocks:
            for x in nullspace(rows):
                v = [Q(0)]*h
                for j, y in zip(inds, x):
                    v[j] = y
                constraints.append(v)
        space = nullspace(constraints) if constraints else ident(h)
        return [rank(tuple(tuple(row[j] for j in inds) for row in space))
                if space else 0 for inds, _ in blocks]

    pair = ((0, 1), mat([(1, 2)]))
    assert images(2, [pair, pair]) == [1, 1]
    assert images(2, [pair, ((0, 1), ident(2))]) == [1, 1]
    cycle = [((i, i+1), mat([(1, 2)])) for i in range(2)]
    for t, want in [(4, 1), (3, 0)]:
        assert images(3, cycle+[((0, 2), mat([(1, t)]))]) == [want]*3
    print("overlap test  aligned and rank-drop blocks, consistent and inconsistent cycles")


def vand(n, count, offset=1):
    return mat([Q(t)**j for j in range(n)] for t in range(offset, offset+count))


def two_draws():
    v = vand(3, 3)
    first, second = [], []
    for i in (3, 4):
        x = tr(vand(4, 2)+vand(4, 1, i))
        def t(eps):
            if i == 3:
                return mat([(1, 0, 0), (0, 1, 0), (1, 1, eps)])
            return mat([(eps, 1, 1), (0, 1, 0), (0, 0, 1)])
        y = mul(t(0), v)
        f, s = mul(x, y), mul(x, tr(x))
        check_inputs(x, y, tr(x), f, s)
        assert rank(f) == 2 and rank(s) == 3
        first.append(f)
        second.append(s)
        for eps in [Q(1, 5), Q(1, 101)]:
            u = mul(x, t(eps))
            w = mul(inv(t(eps)), tr(x))
            assert mul(u, w) == s
            offset = mul(x, mul(sub(t(1), t(0)), v))
            assert sub(mul(u, v), f) == scale(eps, offset)
    assert rank(first[0]+first[1]) == 3
    assert rank(second[0]+second[1]) == rank(join(*second)) == 4
    print("two draws m k n r d 4 3 4 2 3  approach 4 cells  exact 8 cells")


def splits(cap):
    return {(a, h, q) for a in range(1, cap+1) for h in range(1, cap//a+1)
            for q in range(1, cap//(a*h)+1)}


def capacity_checks():
    for u, v in product(range(2), repeat=2):
        p, l = 2+u, 1+v
        for hmin in [1, 2]:
            cap = p*(l+1)*hmin
            assert all(a < p or q < l+1 or h < hmin for a, h, q in splits(cap-1))
            assert (cap-1).bit_length() == 2+u+v+(hmin == 2)
        keep = {(a, h, q) for a, h, q in splits(2*p*(l+1))
                if a*h >= 2*p and a*q >= l*(p-1)+1 and h*q >= 2*(l+1)
                and (u or (a >= p and q >= l)) and (v or (q >= 2 and a >= p-1))}
        expected = {(p, 2, 1+l)}
        if u:
            expected.add((2, 3, 2+v))
        if v:
            expected.add((p, 3, 2))
        assert keep == expected, (keep, expected)
        print("packed m=k n=k", u, v, "capacities", p*(l+1), 2*p*(l+1),
              "vector candidates", sorted(keep))
    for a, b in [(1, 2), (2, 1)]:
        rel = (6*a, -a, -25)
        for other in permutations((18*b, -3*b, -25)):
            assert rank(mat([rel, other])) == 2


def check_inputs(x, y, w, f, t):
    assert pos(x) and pos(y) and pos(w)
    assert mul(x, y) == f and mul(x, w) == t


def check_lift(m, k, n, r, d, p, l):
    """Lift and check the vector law at smaller packed and binary sizes."""
    n1 = d
    unit = tr(ident(k))
    g = fill(m, 1, 1)
    def e(j):
        return tr((ident(m)[j],))
    off = int(m > k)
    c = sub(e(1+off), e(0))
    z = tuple(add(g, e(j+off)) for j in range(2, k))
    low = join(g, add(scale(2, g), c), *z)
    R = join(ident(k), *([tr(unit[:1])]*(n-k)))
    t = mat([(4, 3)+(0,)*(k-2)+(1,)*(n-k)])
    w = mat([(Q(-3, 5), Q(4, 5))+(0,)*(n-2)])
    delta = Q(1, 300*k)
    low_w = sub(t, scale(2*delta, w))+scale(delta, w)+R[2:]
    sl = mul(low, low_w)
    assert rank(sl) == k
    H = []
    for i in range(1, p):
        x = add(g, scale(off+Q(i, 4*p), e(1+off)))
        H.append(join(x, add(g, e(1)), *(add(x, e(j+off)) for j in range(2, k))))
    E = add(ident(k), fill(k, k, Q(1, 10*k)))
    fp = mat([(1, 2), (1, 3)])+fill(k-2, 2)
    P = join(fp, *[tr((row,)) for row in unit[2:]])
    if n == k:
        x = mat([(Q(4, 25),), (Q(3, 25),)])+fill(k-2, 1)
        assert mul(sl, x) == g
        assert mul(fp, mat([(6,), (-1,)])) == scale(25, x)

    def lift(j, v):
        # A positive anchor row, with scaled independent rows vanishing on e1.
        ids = list(range(j*(d-r), j*(d-r)+r))
        rows = []
        for i in ids:
            v1 = add(fill(1, n1, 1), (ident(n1)[i],))
            rows.append(scale(1/v1[0][0], v1))
        alpha = rows[0]
        y = mul(v, alpha)
        for z1, row in enumerate(rows[1:], 2):
            beta = scale(Q(1, 100*k), sub(row, alpha))
            y = add(y, mul(tr((unit[z1],)), beta))
        assert tr(y)[0] == tr(v)[0] and rank(y) == r
        return y, alpha

    vs = [lift(j, tr((tr(fp)[j],)))[0] for j in range(2)]
    assert rank(vs[0]+vs[1]) == d
    targets, active, groups = [], [], []
    for j in range(2):
        v, alpha = lift(j, scale(1+j, tr(unit[:1])))
        f = mul(low, v)
        assert rank(f) == r
        check_inputs(mul(low, inv(E)), mul(E, v), mul(E, low_w), f, sl)
        active.append(v)
        for eps in [Q(1, 7), Q(1, 137)]:
            u0 = join(g, scale(eps, c), *z)
            w0 = t+scale(delta/eps, w)+R[2:]
            assert mul(u0, w0) == sl
            err = sub(mul(u0, vs[j]), f)
            assert err == scale(eps*(1, 3)[j], mul(c, alpha))
        u0 = join(g, scale(0, c), *z)
        w0 = t+fill(1, n)+R[2:]
        assert mul(u0, vs[j]) == f
        assert norm2(sub(mul(u0, w0), sl)) == 2*delta**2
        targets.append((sl, tr(tr(f)[:1]), ("L", j)))
    for i, hi in enumerate(H):
        for j, lam in product(range(2), (1, 3, 5)[:l]):
            f = mul(hi, vs[j])
            s0 = scale(lam, mul(hi, R))
            assert rank(f) == r and rank(s0) == k
            check_inputs(mul(hi, inv(E)), mul(E, vs[j]), mul(E, scale(lam, R)), f, s0)
            extra = lift(j, tr((unit[j],)))[0]
            assert mul(mul(hi, P), extra) == f
            assert mul(mul(hi, P), scale(lam, mul(inv(P), R))) == s0
            active.append(extra)
            targets.append((s0, tr(tr(f)[:1]), (lam, j)))
            groups.append((i, j, s0))
    assert len(set(active)) == 3
    assert len({x for _, x, _ in targets}) == 2*p
    assert len({s for s, _, _ in targets}) == 1+l*(p-1)
    for (s1, f1, t1), (s2, f2, t2) in combinations(targets, 2):
        if t1 != t2:
            assert rank(join(s1, f1)+join(s2, f2)) > k
    high = targets[2:]
    for s1, _, _ in high:
        if m > k:
            assert rank(join(s1, g)) > k
        if n > k:
            assert rank(s1+sl) > k
        for s2, f2, _ in high:
            for j in (1, 2):
                assert rank(join(s1, scale(j, g))+join(s2, f2)) > k
    if m > k:
        for (i, _, s1), (j, _, s2) in combinations(groups, 2):
            if i != j:
                assert rank(join(s1, s2)) > k
    print("lift m k n r d", m, k, n, r, d, "split", p, 2, l+1,
          "draws", len(targets), "exact first upgrade", len(set(active)))


def build_first(k, c, r, s):
    """Two explicit first spaces of an arbitrary allowed intersection."""
    d, t = r+s, r-s
    basis = vand(d, d)
    v = basis+fill(k-d, d)
    gs = []
    for f in range(2):
        own = list(range(t))+list(range(t+f*s, t+(f+1)*s))
        other = [j for j in range(d) if j not in own]
        g = tuple(ident(k)[j] for j in own)
        for j in range(d, k):
            g += (add((ident(k)[own[0]],), (ident(k)[j],))[0],)
        g += tuple(ident(k)[j] for j in other)
        assert rank(g) == k
        gs.append(g)
    local = [mul(g, v) for g in gs]
    ds = [x[:c] for x in local]
    js = [x[c:] for x in local]
    assert all(rank(x) == r and pos(x) for x in ds)
    assert rank(ds[0]+ds[1]) == d
    return gs, v, ds, js


def build_tails(m, k, n, c, s, p, packed, row, col, opened):
    b = [tr(vand(m, c, 1+i*c)) for i in range(p)]
    rr = [vand(n, c, 1+f*c) for f in range(2)]
    cs = [tr(orth(vand(m, s, p*c+1+i*s), tr(x))) for i, x in enumerate(b)]
    tt = [orth(vand(n, s, 2*c+1+f*s), x) for f, x in enumerate(rr)]
    if row:
        for f in range(2):
            t1 = orth(vand(n, 1, 2*c+1), rr[0]+rr[1])
            tt[f] = t1+orth(rr[1-f][:s-1], rr[f])
    if col:
        assert p == 2 and m > k
        h = orth(vand(m, 1, 2*c+1), tr(b[0])+tr(b[1]))
        for i in range(2):
            z = orth(tr(b[1-i]), tr(b[i]))
            cs[i] = tr(add(z[:1], scale(Q(1, 100), h))+z[1:])
    if opened:
        low, high = mul(cs[0], tt[0]), mul(cs[1], tt[1])
        factor = 7*one(high)/bound(low, s)
        cs[0] = scale(factor, cs[0])
        assert (factor*bound(low, s))**2 > 35*norm2(high)
    for x, y in zip(b, cs):
        assert rank(join(x, y)) == k and norm2(mul(tr(x), y)) == 0
    for x, y in zip(rr, tt):
        assert rank(x+y) == k and norm2(mul(x, tr(y))) == 0
    if packed and m > k:
        for i, j in combinations(range(p), 2):
            assert rank(join(b[i], cs[i], b[j], cs[j])) > k
    if packed and n > k:
        assert rank(rr[0]+tt[0]+rr[1]+tt[1]) > k
    return b, cs, rr, tt


def source_transform(c, s, b, cs, rr, ds):
    # Reduce the lower shear, then the scale of the last s columns.
    u = join(ident(c), fill(c, s, -1))+join(fill(s, c), ident(s))
    tau = Q(1)
    while True:
        l = join(ident(c), fill(c, s))+join(fill(s, c, tau), ident(s))
        e = mul(u, l)
        if all(pos(mul(e, z+fill(s, len(z[0])))) for z in ds+rr):
            break
        tau /= 2
    ei, eta = inv(e), Q(1)
    while True:
        xs = [mul(join(x, scale(eta, y)), ei) for x, y in zip(b, cs)]
        if all(map(pos, xs)):
            return e, eta, xs
        eta /= 2


def check_row_frontier(q, rr, tt, ds, b, cs, fs, actual, delta):
    w = rr[0]+rr[1]
    pr = proj(w)
    all_s = sum(actual, ())
    assert mul(pr, mul(tr(all_s), all_s)) == mul(mul(tr(all_s), all_s), pr)
    v = [mul(w, mul(right(r+t), d+fill(len(t), len(d[0]))))
         for r, t, d in zip(rr, tt, ds)]
    cost = 0
    for i, a in enumerate(actual):
        f = int(i != 0)
        ui = mul(a, right(w))
        assert mul(ui, v[f]) == fs[i]
        assert mul(ui, w) == mul(a, pr)
        loss = norm2(sub(a, mul(ui, w)))
        z = mul(cs[i], tt[f])
        assert loss == delta**2*norm2(sub(z, mul(z, pr)))
        cost += loss
    assert q == 2 and cost > 0
    return cost


def check_col_frontier(b, fs, actual, draws):
    u = join(*b)
    li = tr(right(tr(u)))
    pu = proj(tr(u))
    assert len(b) == 2 and all(mul(u, mul(li, x)) == x for x in fs)
    cost = 0
    for a in actual:
        w = mul(li, a)
        assert mul(u, w) == mul(pu, a)
        cost += norm2(sub(a, mul(u, w)))
    assert cost > 0 and len(draws) == len(actual)
    return cost


def check_open(b, cs, rr, tt, ds, fs, actual, delta):
    """Exercise the rank-r plane, a tilted plane and the limiting code."""
    t = tt[1]
    r = len(t)
    y = actual[1]
    z = mul(cs[1], t)
    high = 35*delta**2*norm2(z)
    d = ds[1][:r]
    # All repeated rows in D_H are row zero, so combine them into column zero.
    h = tr((tuple(row[0]+sum(row[r:]) for row in b[1]),)+tr(b[1])[1:r])
    assert mul(h, d) == fs[1]
    p = proj(tr(h))
    for g in (t, add(t, rr[1][:r])):
        q = proj(g)
        l = mul(h, g)
        assert mul(l, q) == l and mul(p, l) == l
        yq = mul(y, q)
        pyq = mul(p, yq)
        lhs = sum(norm2(sub(mul(x, q), l)) for x in actual[1:])
        trace = 35*norm2(sub(yq, pyq))+8*norm2(pyq)
        assert lhs == trace+3*norm2(sub(l, scale(3, pyq)))
        assert lhs > high and trace >= high
        assert (trace == high) == (g == t)
    assert mul(actual[0], mul(tr(right(tr(actual[0]))), fs[0])) == fs[0]
    for eps in (delta, delta/100):
        vh = scale(1/eps, mul(right(t), d))
        costs = 0
        for lam, a in zip((1, 3, 5), actual[1:]):
            u = add(scale(lam, mul(b[1], rr[1])), scale(eps, mul(h, t)))
            assert mul(u, vh) == fs[1]
            costs += norm2(sub(a, u))
        assert costs == high+3*eps**2*norm2(mul(h, t))


def compatible(m, k, n, r, s, p, l, *, packed=False):
    c = k-s
    assert 1 <= s <= r <= c
    assert p >= 2+(m == k)
    assert l == 1+(n == k)*(1 if packed else 2)
    q = l+1
    cap = p*q
    assert packed or cap & (cap-1) == 0
    row = not packed and n > k and 2*c == k
    col = not packed and p == 2 and 2*c == k
    opened = not packed and n == k and p == 2 and s == r and 2*r < k
    b, cs, rr, tt = build_tails(m, k, n, c, s, p, packed, row, col, opened)
    gs, v, ds, js = build_first(k, c, r, s)
    e, eta, xs = source_transform(c, s, b, cs, rr, ds)
    draws = [(0, 0, 1)]+[(i, 1, lam) for i in range(1, p) for lam in (1, 3, 5)[:l]]
    N = len(draws)
    fs = [mul(b[i], ds[int(i != 0)]) for i in range(p)]
    dom = [scale(lam, mul(b[i], rr[f])) for i, f, lam in draws]
    tails = [scale(lam, mul(cs[i], tt[f])) for i, f, lam in draws]
    assert len(set(fs)) == p and all(rank(x) == r for x in fs)
    assert len(set(dom)) == N and all(rank(x) == s for x in tails)
    total = sum(map(norm2, tails))
    # Require spectral gaps, separations and positive input entries.
    tests = [bound(x, c) for x in dom]
    tests.extend(max(map(abs, entries(sub(a, b1)))) for a, b1 in combinations(dom, 2))
    if row:
        tests.append(bound(sum(dom, ()), k))
    if 2*c > k:
        if m > k and p == 2:
            tests.append(bound(join(dom[0], dom[1]), min(m, 2*c)))
        if n > k:
            for x in dom[1:]:
                tests.append(bound(dom[0]+x, min(n, 2*c)))
    if not packed and n == k and p == 2 and s < r:
        for a, b1 in combinations(dom[1:], 2):
            tests.append(bound(sub(a, b1), c))
    delta = min(tests)/(16*max(1, sum(map(one, tails))))
    while not all(pos(mul(e, a+scale(delta/eta, t))) for a, t in zip(rr, tt)):
        delta /= 2
    assert 64*delta**2*total < min(tests)**2
    actual = [add(a, scale(delta, z)) for a, z in zip(dom, tails)]
    assert len(set(actual)) == N
    for (i, f, lam), x, z, a in zip(draws, dom, tails, actual):
        assert rank(a) == k and norm2(sub(a, x)) == delta**2*norm2(z)
        di = ds[f]+fill(s, len(v[0]))
        wi = scale(lam, rr[f]+scale(delta/eta, tt[f]))
        check_inputs(xs[i], mul(e, di), mul(e, wi), fs[i], a)
        assert mul(join(b[i], cs[i]), di) == fs[i]
        assert mul(join(b[i], cs[i]), scale(lam, rr[f]+scale(delta, tt[f]))) == a
        for eps in (Q(1, 7), Q(1, 137), Q(0)):
            ui = mul(join(b[i], scale(eps, cs[i])), gs[f])
            g = delta/eps if eps else 0
            w = scale(lam, mul(inv(gs[f]), rr[f]+scale(g, tt[f])))
            assert sub(mul(ui, v), fs[i]) == scale(eps, mul(cs[i], js[f]))
            assert mul(ui, w) == (a if eps else x)

    keep = {(a, h, w) for a, h, w in splits(cap)
            if a*h >= p and a*w >= N and h >= 2}
    if packed:
        # Full-rank U forces unique first words per row space when h=2.
        if n > k:
            keep = {(a, h, w) for a, h, w in keep
                    if w >= 2 and a >= p-1 and (m == k or a >= p)}
        elif p == 2:
            keep = {(a, h, w) for a, h, w in keep
                    if a >= p and (h != 2 or w >= l)}
        assert not keep
        endpoint = "zero excluded"
    else:
        endpoint = "rank"
        if n > k and not row:
            keep = {(a, h, w) for a, h, w in keep
                    if w >= 2 and a >= p-1 and (p > 2 or a >= 2)}
            assert not keep
        if n == k and p >= 4:
            assert not keep
        if n == k and p == 2:
            assert keep == {(4, 2, 1), (2, 2, 2), (1, 2, 4)}
        if row:
            row_cost = check_row_frontier(q, rr, tt, b=b, cs=cs, ds=ds, fs=fs,
                                          actual=actual, delta=delta)
            assert row_cost <= delta**2*total
            assert all(rank(join(x, y)) == k for x, y in combinations(fs, 2))
            assert all(w == 1 or (w == 2 and a*h == p) for a, h, w in keep)
            endpoint = "row"
        if col:
            col_cost = check_col_frontier(b, fs, actual, draws)
            assert col_cost <= delta**2*total
            endpoint = "column"
            if row:
                endpoint = "min(row,column)"
            else:
                assert col_cost < 2*delta**2*norm2(tails[1])
        if opened:
            check_open(b, cs, rr, tt, ds, fs, actual, delta)
            endpoint = "high (open)"
    print("joint m k n r d", m, k, n, r, r+s, "split", p, 1, q,
          "draws", N, "budget", endpoint)


if __name__ == "__main__":
    two_draws()
    overlap_test()
    capacity_checks()
    for u, v in product(range(2), repeat=2):
        for d in (2, 4):
            check_lift(4-u, 3, 4-v, 2, d, 2+u, 1+v)
        compatible(4-u, 3, 4-v, 2, 1, 2+u, 1+v, packed=True)
        compatible(5-u, 4, 5-v, 2, 2, 2+u, 1+v, packed=True)
        compatible(4-u, 3, 4-v, 2, 1, 2+2*u, 1+2*v)
        compatible(5-u, 4, 5-v, 2, 2, 2+2*u, 1+2*v)
    check_lift(4, 4, 4, 3, 5, 4, 3)
    compatible(6, 5, 5, 2, 2, 2, 3)
    compatible(4, 3, 3, 1, 1, 2, 3)
    compatible(3, 2, 2, 1, 1, 2, 3)
    compatible(5, 4, 6, 2, 2, 4, 1)
    print("all exact fixtures passed")
