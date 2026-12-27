"""Independent exact checks for the planar coupling. No source sampler imports."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil, comb, factorial, floor


def inequalities(x, y, w, swap, reflect):
    """Evaluate integer polynomials before replacing the homogeneous q by 1+(1+sqrt(2))x."""
    def trig(u, v):
        return 2*u*v, v*v-u*u, v*v+u*u

    def masses(angle, scale):
        s, c, d = angle
        assert scale % d == 0
        return [(scale//d)*v for v in (d-s, s+c-d, d-c)]

    # Evaluate at p=x, q=1. Interpolation does not require physical angles.
    u, v = x*(1+x)+y*(1-x), (1+x)*(1+y)
    a = sa, ca, da = trig(x, 1)
    b = sb, cb, db = trig(u, v)
    f = 4*da**2*db
    left, right = masses(a, f), masses(b, f)
    # Reconstruct D from the two given corners, structural zeros and marginals.
    d = [[0]*3 for _ in range(3)]
    d[0][2] = f-4*da*(sa*sb+ca*cb)
    d[2][2] = (da-ca)*(4*da*db-3*da*cb-sa*db)
    d[1][2] = right[2]-d[0][2]-d[2][2]
    d[1][0] = left[1]-d[1][2]
    d[0][0] = right[0]-d[1][0]
    d[0][1] = left[0]-sum(d[0])
    d[2][1] = left[2]-d[2][2]
    if swap:
        d, a, b, u, v = list(zip(*d)), b, a, x, 1
    if reflect:
        d = [row[::-1] for row in reversed(d)]
        a, b = (a[1], a[0], a[2]), (b[1], b[0], b[2])
        u, v = v-u, v+u
    theta = st, ct, dt = trig(u+w, v+w)
    total = f*dt
    d = [[dt*z for z in row] for row in d]
    l, m, r = [masses(angle, total) for angle in (a, b, theta)]
    # The ordered determinant table is triangular with prescribed trace.
    k = [[0]*3 for _ in range(3)]
    k[0][0], k[2][2] = r[0], m[2]
    k[1][1] = total-(st*b[1]-ct*b[0])*(f//b[2])-r[0]-m[2]
    k[0][1] = r[1]-k[1][1]
    k[0][2] = m[0]-sum(k[0])
    k[1][2] = m[1]-k[1][1]
    for table, rows, cols in ((d, l, m), (k, m, r)):
        assert list(map(sum, table)) == rows
        assert list(map(sum, zip(*table))) == cols
        yield from sum(table, [])
    for i in range(3):
        yield m[i]-d[1][i]-k[i][1]
    miss = total-(st*a[0]+ct*a[1])*(f//a[2])
    for opposite, cap in ((True, miss), (False, total-miss-l[1]-r[1])):
        for choice in product(range(3), repeat=3):
            yield cap-sum(d[j][i]+k[i][2-j if opposite else j]-m[i]
                          for i, j in enumerate(choice) if j != 1)


def interpolate(rows):
    """Coefficient vectors times degree factorial by forward differences at 0,...,degree."""
    scale = factorial(len(rows)-1)
    coeffs = [[0]*len(rows[0]) for _ in rows]
    basis = [1]
    for j in range(len(rows)):
        for i, z in enumerate(basis):
            t = z*(scale//factorial(j))
            coeffs[i] = [c+t*v for c, v in zip(coeffs[i], rows[0])]
        rows = [[b-a for a, b in zip(lo, hi)] for lo, hi in zip(rows, rows[1:])]
        basis = [a-j*b for a, b in zip([0]+basis, basis+[0])]
    return coeffs


def add(poly, ij, u, v):
    a, b = poly.get(ij, (0, 0))
    poly[ij] = a+u, b+v


def negative(pair):
    u, v = pair
    return (u if u*u > 2*v*v else v) < 0


def certify(swap, reflect):
    data = {arg: list(inequalities(*arg, swap, reflect))
            for arg in product(range(13), range(5), range(3))}
    assert all(len(values) == 75 for values in data.values())
    for degree in (12, 4, 2):
        lines = {}
        for (i, j, k), values in data.items():
            lines.setdefault((j, k), [None]*(degree+1))[i] = values
        data = {(j, k, i): vec for (j, k), rows in lines.items()
                for i, vec in enumerate(interpolate(rows))}
    count = 0
    for n in range(75):
        polys = [{}, {}, {}]
        for (i, j, k), values in data.items():
            u, v = values[n], 0
            if not u:
                continue
            # The coefficient of w^k is homogeneous in p,q of degree 8+(2-k)*e.
            power = 8+(2-k)*(1 if swap else 2)-i
            assert power >= 0
            for s in range(power+1):
                h = comb(power, s)
                add(polys[k], (i+s, j), h*u, h*v)
                u, v = u+2*v, u+v
        a, b, c = polys
        assert not any(negative(t) for p in (a, c) for t in p.values())
        bad = {ij: t for ij, t in b.items() if negative(t)}
        if bad:
            count += 1
            disc = {}
            for p, q, scale in ((a, c, 4), (bad, bad, -1)):
                for (i, j), (u, v) in p.items():
                    for (l, m), (r, s) in q.items():
                        add(disc, (i+l, j+m), scale*(u*r+2*v*s), scale*(u*s+v*r))
            assert not any(map(negative, disc.values()))
    return count


def transport():
    tested = 0
    for h in range(7):
        possible = {}
        for draws in combinations_with_replacement([j for j in range(9) if j != 4], h):
            rows = tuple(sum(j//3 == i for j in draws) for i in range(3))
            cols = tuple(sum(j % 3 == i for j in draws) for i in range(3))
            possible.setdefault((rows, cols), set()).add(draws.count(2)+draws.count(6))
        parts = [tuple(row.count(i) for i in range(3))
                 for row in combinations_with_replacement(range(3), h)]
        for p, q in product(parts, repeat=2):
            tested += 1
            values = possible.get((p, q), set())
            assert bool(values) == (p[1]+q[1] <= h)
            if values:
                lo = max(0, p[0]+q[2]-h, p[2]+q[0]-h)
                hi = h-p[1]-q[1]-max(0, p[0]+q[0]-h, p[2]+q[2]-h)
                assert (min(values), max(values)) == (lo, hi)
    print("integer transport margin pairs", tested)
    e, f, g = (1, 0), (1, 1), (0, 1)
    draws = [(e, e), (f, g), (f, g), (g, f), (g, f)]
    for factor in zip(*draws):
        assert [sum(v) for v in zip(*factor)] == [3, 4]
    assert all(a*x+b*y == 1 for (a, b), (x, y) in draws)
    assert all(v == g for w, v in draws if w == f)
    print("equal unit directions, product 1, conditional private label at f", g)


def examples():
    def dot(x, y):
        return sum(u*v for u, v in zip(x, y, strict=True))

    def hub(x, y):
        return [x, y]+[dot(a, (x, y))/4]*4+[dot(b, (x, y))/4]*4

    basis = [[F(i, 10) for i in row] for row in
             [(7, -1, 1, -7), (-1, -7, 7, 1), (5, -5, -5, 5)]]
    words = [[0, 0]+[0]*shift+w+[0]*(4-shift) for shift in (0, 4) for w in basis]
    assert all(dot(x, y) == (i == j) for i, x in enumerate(words) for j, y in enumerate(words))
    a = (F(12, 13), F(5, 13))
    for b, det, d2 in [((F(4, 5), F(3, 5)), 16, F(10358053, 3380000)),
                       ((F(-3, 5), F(4, 5)), 63, F(21914319, 6760000))]:
        assert a[0]*b[1]-a[1]*b[0] == F(det, 65)
        x, y = hub(F(7, 10), 0), hub(0, F(7, 10))
        last = [hub(F(i, k), F(j, k)) for i, j, k in
                [(3, 4, 20), (5, -12, 52), (-5, 12, 52), (4, 3, 20), (-3, 4, 20)]]
        assert all(dot(z, v) == 0 for v in words for z in last+[x, y])
        xx, xy, yy = dot(x, x), dot(x, y), dot(y, y)
        limit = F(147, 200)
        assert xx*yy > xy**2 and max(xx, yy) <= limit
        assert (limit-xx)*(limit-yy) >= xy**2
        assert sum(dot(z, z) for z in last) <= F(15, 32)
        one, two = words+[x, y], words[:1]+last
        assert all(max(map(abs, row)) == F(7, 10) for row in zip(*one))
        costs = [sum(sum(map(abs, v))-dot(v, v) for v in block) for block in (one, two)]
        assert costs == [F(16823, 2600), d2]
        assert 2*8*(len(x)+len(one)+len(two)) == 384
        print("normal minor", F(det, 65), "rank 8, 384 bits, floors", *costs)
    assert all(z*z >= 3*abs(z)-2*(z != 0) for z in range(-8, 9))
    first, second, private = set(range(14)), set(range(6, 20)), set(range(6, 11))
    assert private <= first & second and len(private) == 5
    assert len(first) == len(second) == 14
    assert F(len(first & second), 20) == F(2, 5)
    print("singleton overlap", F(len(first & second), 20))


def sums():
    counts = [0, 0, 0]
    for s, t, c in product([F(i, 10) for i in range(11)], repeat=3):
        d = 1-c
        x, y = t+d*s, c*s-t
        # Each atom gives the two totals, their mass in state A and their mass in B.
        if y >= 0:
            counts[0] += 1
            atoms = [(1, 0, t, d*s), (0, 1, y, 0), (0, 0, c*(1-s), d*(1-s))]
        elif x <= 1:
            counts[1] += 1
            atoms = [(i, j, c*p, d*p) for i, j, p in [(1, -1, -y), (1, 0, s), (0, 0, 1-x)]]
        else:
            counts[2] += 1
            atoms = [(2, -1, 0, x-1), (1, -1, c*(1-s), d*(1-s)), (1, 0, c*s, 1-t)]
        targets = (x, y, s, t, c)
        means = [0]*5
        for i, j, p, q in atoms:
            for mass, active in ((p, 1), (q, 0)):
                assert mass >= 0
                if mass:
                    for h, value in enumerate((i, j, i+j, i if active else -j, active)):
                        assert floor(targets[h]) <= value <= ceil(targets[h])
                        means[h] += mass*value
        assert sum(p+q for _, _, p, q in atoms) == 1
        assert tuple(means) == targets
    print("canonical sum and difference cases", counts)


if __name__ == "__main__":
    counts = [certify(s, r) for s, r in product(range(2), repeat=2)]
    assert counts == [4, 11, 13, 3]
    print("interpolation", 300-sum(counts), "direct, square tests", counts)
    transport()
    examples()
    sums()
