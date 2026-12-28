"""Independent exact checks for the positive vector obstruction. Python 3.11."""

from fractions import Fraction as F
from itertools import combinations, permutations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def det3(x, y, z):
    a, b, c = x
    d, e, f = y
    g, h, i = z
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


# Each row of slots is stored by columns. The last two entries are a draw's
# second target. Exhaust labeled tables before taking any symmetry quotient.
first = ((1, 1), (2, 2), (4, 7), (11, 20))
other = ((2, 4), (2, 4), (3, 6), (3, 6))
C = F(1565, 7252)
H2 = F(4455805000, 5959274797)


def gram_ratio(p, labels, draws):
    # Squared projection residual as the ratio of Gram determinants.
    vectors = [[p[4*(labels.index(d)//2) + 2*j + k] for d in draws for k in (0, 1)]
               for j in (0, 1)]
    vectors.append([v for d in draws for v in other[d]])
    g = [[dot(a, b) for a in vectors] for b in vectors]
    return det3(*g), g[0][0]*g[1][1] - g[1][0]**2


def joint():
    best = {}
    winners = []
    counts = []
    for ids in permutations(range(4)):
        p = [x for i in ids for x in first[i]]
        if ids.index(0)//2 == ids.index(1)//2:
            continue
        for assignment in product((0, 1), repeat=4):
            groups = [tuple(i for i in range(4) if assignment[i] == w)
                      for w in sorted(set(assignment))]
            cost = sum(F(*gram_ratio(p, ids, g)) for g in groups)/4
            counts.append(cost)
            if ids[0] == 0:
                best[ids] = min(cost, best.get(ids, cost))
            if cost == C:
                winners.append((ids, groups))
    assert len(counts) == 256 and min(counts) == C
    assert len(winners) == 8
    assert all(sorted(g) == [(0, 2), (1, 3)] for _, g in winners)
    assert [best[t] for t in sorted(best)] == [F(5, 4), F(101, 292), F(2909, 2768), C]
    print("Mixed one-bit tables, 256 labeled assignment pairs, 8 winners")
    for key in sorted(best):
        print(f"  {key}  {best[key]}")
    print(f"  next distinct loss  {min(x for x in counts if x > C)}")

    labels = (0, 3, 2, 1)
    p = [x for i in labels for x in first[i]]
    groups = [(0, 2), (1, 3)]
    deriv = []
    for idx in range(8):
        def step(group, s):
            v = p.copy()
            v[idx] += s
            return gram_ratio(v, labels, group)

        value = F(0)
        for pair in groups:
            # Numerator and denominator each have degree at most four.
            # Differentiate them at zero by exact quartic interpolation.
            n, d = step(pair, 0)
            dn, dd = [F(m2 - 8*m1 + 8*p1 - p2, 12)
                      for m2, m1, p1, p2 in zip(*(step(pair, j) for j in (-2, -1, 1, 2)))]
            value += (dn*d - n*dd)/(4*d*d)
        deriv.append(value)
    assert 4*dot(deriv, deriv) == H2
    direction = [-4*x/H2 for x in deriv]
    assert dot(direction, direction)/4 == 1/H2

    def direct(u):
        words = ((F(1410, 1813), F(270, 1813)), (F(2510, 5439), F(1445, 5439)))
        v = [x + u*y for x, y in zip(p, direction)]
        loss = F(0)
        for i, label in enumerate(labels):
            row = 4*(i//2)
            for k in (0, 1):
                loss += (dot(v[row+k:row+4:2], words[label % 2]) - other[label][k])**2
        return loss/4

    gamma = direct(1) - C + 1
    assert direct(0) == C and direct(-1) == C + 1 + gamma and gamma > 0
    for A, tau in product((32, 97, 512), (0, F(1, 8), F(1, 2), F(3, 2))):
        u = (tau + F(1, A))/A**2
        assert direct(u) == C - u + gamma*u*u <= C - F(tau, A**2)
        assert max(abs(x + u*y) for x, y in zip(p, direction)) <= A
    print(f"Moving budget  H^2 = {H2}  fixed-word quadratic coefficient = {gamma}")


def scaled(h):
    length = 10*h*h
    a = tuple(range(length, length+h-1)) + (2*length,)
    twice_b = tuple(length+x for x in a[:-1]) + (6*length,)
    return length, a, twice_b


def separation(p, h):
    length, a, b2 = scaled(h)
    assert len({F(x, y) for x, y in permutations(a, 2)}) == h*(h-1)
    shift_scale = 100*p*length
    assert len({F((shift_scale+i)*a[j], b2[j])
                for i in range(2, p) for j in range(h)}) == (p-2)*h
    for x, y in combinations(sorted(F(v, 2*u) for u, v in zip(a, b2)), 2):
        assert y - x >= F(1, 8*length) and y/x >= 1 + F(1, 12*length)


def anchor_pairs(p, h):
    # Each tuple contains the scaled second physical coordinate, unshifted
    # coordinate difference and shift numerator. Only the third needs D.
    length, a, b2 = scaled(h)
    w = 100*p*length
    D = 100000*length**3*w
    high = [(a[j] + 3*b2[j], -3*b2[j], 2*a[j]*(w+i) if i > 1 else 0)
            for i in range(1, p) for j in range(h)]
    assert len(set(high)) == len(high)
    tests = essential = 0
    triples = list(combinations(range(h), 3))
    for top in combinations(high, h-1):
        row = ((length, 0, 0),) + top
        x, base1, tilt1 = zip(*row)
        remaining = [v for v in high if v not in top]
        for other_slots in permutations(remaining, h-1):
            for pos in range(h):
                row2 = other_slots[:pos] + ((2*length, 0, 0),) + other_slots[pos:]
                y, base2, tilt2 = zip(*row2)
                base, tilt = (base1, tilt1) if any(tilt1) else (base2, tilt2)
                assert any(tilt)
                tests += 1
                shifted = False
                for i, j, k in triples:
                    u = x[j]*y[k] - x[k]*y[j]
                    v = x[k]*y[i] - x[i]*y[k]
                    t = x[i]*y[j] - x[j]*y[i]
                    m = u*base[i] + v*base[j] + t*base[k]
                    r = u*tilt[i] + v*tilt[j] + t*tilt[k]
                    assert 5*abs(r) < D
                    if m:
                        assert D*m+r
                        break
                    shifted |= bool(r)
                else:
                    assert shifted
                    essential += 1
    print(f"Anchor rows  p={p} h={h}  pairs rejected {tests}  chosen row needed shift {essential}")


def projection(p, h):
    # For fixed counts sort a row increasingly to maximize its positive
    # dot product with a. This minimizes its projection residual.
    _, a, b2 = scaled(h)
    x = [u+3*v for u, v in zip(a, b2)]
    def residual(v):
        return dot(a, a)*dot(v, v) - dot(a, v)**2
    target = 9*residual(b2)
    assert target > 0 and residual(x) == target
    rows = {}
    for counts in product(range(p), repeat=h):
        if sum(counts) == h:
            arr = [v for n, v in zip(counts, x) for _ in range(n)]
            rows[counts] = residual(arr)
    # Can all p-1 rows simultaneously beat the proposed lower bound?
    frontier = {(0,)*h}
    cheaper = [c for c, loss in rows.items() if loss < target]
    for _ in range(p-1):
        frontier = {s for prev in frontier for add in cheaper
                    if max(s := tuple(i+j for i, j in zip(prev, add))) < p}
    assert not frontier
    print(f"Pure projection  p={p} h={h}  {len(cheaper)} of {len(rows)} row counts beat target alone, none together")


def capped(p, h, q, A):
    # Form the actual capped entries directly. None means strict positivity.
    A = F(A)
    L, scaled_a, scaled_b = scaled(h)
    a = [F(x, L) for x in scaled_a]
    b = [F(x, 2*L) for x in scaled_b]
    levels = [1 + F(i, q-1) for i in range(1, q)]
    s = dot(a, b)/dot(a, a)
    r2 = dot(b, b) - dot(a, b)**2/dot(a, a)
    N = h*(p+q-2)
    eps = 12/A**2
    for theta in (None, F(0), F(1, 11), F(7, 5), F(2)):
        lam = 3*(theta or 0)/(A-4)**2
        def priv(x, y):
            if theta is None:
                return ((6*x + 3*eps*y)/A, 6*y/A)
            return (3*y/(A-4)+x/2, 3*y/(A-4)-x/2)

        def row(x, y):
            if theta is None:
                return (A*x/6, A*(y-eps*x/2)/6)
            return (x + (A-4)*y/6, -x + (A-4)*y/6)

        vs = [priv(x, y) for x, y in zip(a, b)]
        ws = [priv(F(0), F(1))]
        for ell in levels:
            if theta is None:
                ws.append(priv(F(0), ell/eps))
            else:
                extra = min(ell, theta)/lam if lam else 0
                ws.append(priv(3*ell/2, 3*s*ell/2+extra))
        d1 = d2 = F(0)
        for i in range(p):
            shift = F(0) if i < 2 else (1 + F(i, 100*p*L))/(100000*L**3)
            if i:
                U = (row(1+shift, F(3)), row(F(1), F(6)))
            elif theta is None:
                U = (row(F(1), eps), row(F(1), 2*eps))
            else:
                U = (row(1+lam*s/2, -lam/2), row(1-lam*s/2, lam/2))
            entries = [x for vec in [*vs, *ws, *U] for x in vec]
            assert all(abs(x) <= A for x in entries)
            if theta is None:
                assert min(entries) > 0
            det = U[0][0]*U[1][1] - U[1][0]*U[0][1]
            assert (det == 0) == (i == 0 and theta == 0)
            for j in range(h):
                t = ((1+shift)*a[j] + 3*b[j], a[j] + 6*b[j]) if i else (a[j], a[j])
                for k in ([0] if i else range(1, q)):
                    m = 3 if i else levels[k-1]
                    for coord in (0, 1):
                        d1 += (dot(U[coord], vs[j]) - t[coord])**2
                        d2 += (dot(U[coord], ws[k]) - (coord+1)*m)**2
        if theta is None:
            assert d2 == 0 and d1 == 5*(q-1)*eps**2*dot(b, b)
        else:
            assert 2*d1 == (q-1)*lam**2*r2
            assert 2*d2 == h*sum(max(0, ell-theta)**2 for ell in levels)
        if (p, h, q, A) == (2, 2, 2, 16) and theta in (None, 2):
            assert d1/N == (F(225, 8192) if theta is None else F(1, 23040))
    print(f"Capped books  p={p} h={h} q={q} A={A}  {N} draws, positive and four real cases")


if __name__ == "__main__":
    joint()
    for size in (3, 4, 7, 17, 64):
        separation(size+2, size)
    print("Ordered amplitude ratios, positive tilts and slope gaps checked at h=3,4,7,17,64")
    for size in (3, 4):
        anchor_pairs(size, size)
    for dims in ((3, 8), (4, 5), (5, 4)):
        projection(*dims)
    for dims in ((2, 2, 2, 16), (6, 9, 7, F(33, 2)), (7, 5, 9, 91)):
        capped(*dims)
