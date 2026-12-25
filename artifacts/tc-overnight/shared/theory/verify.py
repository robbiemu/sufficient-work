"""Independent arithmetic and finite-instance checks. Standard Python 3.11+."""
from fractions import Fraction as R
from math import acos, atan, cos, pi, sin, sqrt, tan
from random import Random

rng = Random(326541)
ELL = pi / 4
LIMIT = sqrt(2) - 1


def f(x):
    return cos(x) + sin(x) - 1


def norm2(x):
    return sum(t*t for t in x)


def norm1(x):
    return sum(map(abs, x))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def rotate_columns(columns, i, j, co, si):
    a, b = columns[i], columns[j]
    columns[i] = [co*x + si*y for x, y in zip(a, b)]
    columns[j] = [co*y - si*x for x, y in zip(a, b)]


def exact_compression():
    # Reflect e_9 to (1,...,1)/3. The other eight columns span 1-perp.
    v = [R(1)]*8 + [R(-2)]
    basis = [[int(i == j) - 2*v[i]*v[j]/norm2(v) for i in range(9)]
             for j in range(8)]
    total_count = 0
    for _ in range(37):
        assert all(sum(y) == 0 for y in basis)
        assert all(dot(x, y) == int(i == j) for i, x in enumerate(basis)
                   for j, y in enumerate(basis))
        # Sum directly by row pairs before checking column estimates.
        total = sum(norm1(x[i]-x[j] for x in basis)
                    for i in range(9) for j in range(i))
        assert (5 * total)**2 >= 2 * 256**2 and total > 72
        unused = set(range(9))
        for y in basis:
            pivot = max(range(9), key=lambda i: abs(y[i]))
            unused.discard(pivot)
            disp = sum(abs(y[i]-y[j]) for i in range(9) for j in range(i))
            assert disp**2 >= 72
            for i in range(9):
                if i == pivot:
                    continue
                gap = 5*disp - 24*abs(y[i])
                assert gap >= 0 and gap**2 >= 2 * 28**2
                total_count += 1
        assert unused
        for i in unused:
            assert sum(y[i]**2 for y in basis) == R(8, 9)
        i, j = rng.sample(range(8), 2)
        a, b = rng.choice([(3, 4), (5, 12), (7, 24)])
        s = int(sqrt(a*a + b*b))
        rotate_columns(basis, i, j, R(a, s), R(b, s))
    # Four-row boundary case with equality on every root.
    tetra = [[R(x, 2) for x in row] for row in
             [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
    assert all(norm1(a-b for a, b in zip(x, y)) == 2
               for i, x in enumerate(tetra) for y in tetra[:i])
    assert (R(256, 5)**2 * 2) > 72**2
    print("compression: 37 exact bases, %d column inequalities, tetrahedron" % total_count)


def exact_budget():
    # Target angles are obtained directly by two coordinate changes.
    # First pair has complementary angle. Axes e1,e2, and e4,e3 are preferred.
    t1 = [[R(1), 0, 0, 0], [0, 0, R(1), 0]]
    t2 = [[R(3, 5), R(4, 5), 0, 0], [0, 0, R(4, 5), R(3, 5)]]
    for a in (t1, t2):
        for col in a:
            h, k = col[2:4]
            col[2:] = [R(63, 65)*h+R(16, 65)*k,
                       R(63, 65)*k-R(16, 65)*h]
    for target, expected in [(t1, R(14, 65)), (t2, R(46, 65))]:
        # Exact integration of one uniform draw shared across entries.
        # The decoded weight is the identity.
        values = [v for col in target for v in col]
        cuts = sorted(set(map(abs, values)) | {0, 1})
        means = [R(0)] * len(values)
        loss = R(0)
        for lo, hi in zip(cuts, cuts[1:]):
            decoded = [int((lo+hi)/2 < abs(v)) * (1 if v >= 0 else -1)
                       for v in values]
            for i, (v, w) in enumerate(zip(values, decoded)):
                means[i] += (hi-lo)*w
                loss += (hi-lo)*(w-v)**2
        assert values == means and loss == expected
    assert R(4, 5)-R(46, 65) == R(6, 65)
    assert R(14, 65) > R(6, 65)
    print("budget: exact means, deterministic (14/65, 46/65), mixed (6/65, 46/65)")


def grouptest(columns, polar, thresholds):
    charges = []
    for x, y in zip(columns, polar):
        q = norm2(y)
        delta = norm1(x)-dot(x, y)
        assert delta >= -1e-10 and dot(x, y) >= q - 1e-10
        beta = ELL - acos(min(1, (1+max(0, delta))/sqrt(2)))
        charges.append((beta, q))
    counts = [0, 0, 0]
    for c in thresholds:
        groups = {}
        for (beta, q), x, y in zip(charges, columns, polar):
            if c*q <= beta + 1e-9:
                continue
            pivot = max(range(len(x)), key=lambda i: abs(x[i]))
            a = abs(x[pivot])
            t = norm1(x)-a
            theta = atan(t/a)
            assert a > t and abs(y[pivot]) > 1/sqrt(3)
            assert theta <= beta + 1e-9
            groups.setdefault(pivot, []).append((beta, q, theta))
        for group in groups.values():
            assert len(group) in (1, 2)
            theta = min(i[2] for i in group)
            assert sum(c*q-b for b, q, _ in group) <= c-theta + 1e-9
            counts[len(group)-1] += 1
            if len(group) == 2 and theta < ELL*(sum(i[1] for i in group)-1):
                counts[2] += 1
    return charges, counts


def charges_for_frame(frame, extra):
    r = len(frame)
    scales = [1.0] + [rng.choice([1, 1, 1.05, 1.3, 2, 4]) for _ in range(r-1)]
    rng.shuffle(scales)
    zero = [[0.0]*len(frame[0]) for _ in range(extra)]
    columns = [[a*u for u in x] for x, a in zip(frame, scales)] + zero
    polar = [x[:] for x in frame] + [x[:] for x in zero]
    if len(columns) > 1:
        for _ in range(rng.randrange(2*len(columns)+1)):
            i, j = rng.sample(range(len(columns)), 2)
            t = rng.choice([rng.uniform(-1, 1), rng.uniform(-.16, .16)])
            for cols in [columns, polar]:
                rotate_columns(cols, i, j, cos(t), sin(t))
    assert abs(sum(norm2(x) for x in polar)-r) < 1e-10
    return grouptest(columns, polar, [ELL, ELL/3, 2*ELL/3])


def angle_tests():
    # Include a duplicate pivot in the Q>1, theta<T0 branch of (7).
    y = [[.70, 0], [.71, .10]]
    a, b, d = 1-.7**2-.71**2, -.071, .99
    y += [[sqrt(a), b/sqrt(a)], [0, sqrt(d-b*b/a)]]
    rows = list(zip(*y))
    assert all(abs(dot(x, z) - int(i == j)) < 1e-13
               for i, x in enumerate(rows) for j, z in enumerate(rows))
    _, counter = grouptest(y, y, [ELL])
    assert counter[2] == 1
    tested = 0
    for trial in range(360):
        h = rng.randrange(1, 5)
        active = [rng.uniform(.01, pi/2-.01) for _ in range(h)]
        phi = [min(t, pi/2-t) for t in active]
        common, solo1, solo2, spare = [rng.randrange(3) for _ in range(4)]
        m = 2*h + common + solo1 + solo2 + spare
        axes = [[float(i == j) for i in range(m)] for j in range(m)]
        for _ in range(rng.randrange(3*m)):
            i, j = rng.sample(range(m), 2)
            t = rng.choice([rng.uniform(-1, 1), rng.uniform(-.1, .1)])
            rotate_columns(axes, i, j, cos(t), sin(t))
        f1 = axes[:h] + axes[2*h:2*h+common+solo1]
        f2 = [[cos(t)*x+sin(t)*y for x, y in zip(axes[j], axes[h+j])]
              for j, t in enumerate(active)]
        f2 += axes[2*h:2*h+common]
        f2 += axes[2*h+common+solo1:2*h+common+solo1+solo2]
        all_charges = []
        for frame in (f1, f2):
            charges, newcount = charges_for_frame(frame, rng.randrange(4))
            all_charges += charges
            counter = [a+b for a, b in zip(counter, newcount)]
        # Both sides of (1) with cq are piecewise affine. Check all their knots.
        knots = [0, ELL] + phi + [min(ELL, b/q) if q else 0 for b, q in all_charges]
        for c in knots:
            assert sum(min(c, t) for t in phi) <= sum(
                min(c*q, b) for b, q in all_charges) + 1e-8
            tested += 1
        assert sum(map(f, phi)) <= sum(f(b) for b, _ in all_charges) + 1e-8
    print("angles: 360 frame pairs, %d knot evaluations, group counts %s" % (tested, counter))


def scalar_test():
    for i in range(101):
        v = i/100
        k = (1+v**(4/3))**1.5
        assert k >= 1+v*v+LIMIT*v*v*(3-v*v)-1e-12
        for j in range(101):
            t = ELL*v*v*j/100
            left = k*(1+tan(t))/(1+v*tan(t))-(1+v*v)
            assert left + 1e-12 >= 2*f((t+ELL*v*v)/2)
    print("scalar: 10201 comparisons in (8)")


if __name__ == "__main__":
    exact_compression()
    exact_budget()
    angle_tests()
    scalar_test()
