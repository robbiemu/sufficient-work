"""Independent rational checks for direction-shells.md. Run with Python 3.11."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product


def signed_square(x):
    return abs(x) * x


def priorities():
    cases = 0
    ids = range(1, 5)
    for scores in product((-5, -2, 0, 1), repeat=4):
        keys = dict(zip(ids, scores, strict=True))
        order = sorted(ids, key=lambda i: (-keys[i], i))
        for k in (1, 2, 3):
            for winners in combinations(ids, k):
                losers = set(ids) - set(winners)
                # Integer scores. A gap of one can pay two slacks of 1/3.
                feasible = any(
                    max(3 * keys[i] + (i <= j) for i in losers)
                    <= min(3 * keys[i] - (i > j) for i in winners)
                    for j in range(5)
                )
                assert feasible == (set(winners) == set(order[:k]))
                cases += 1
    print("Priority tests over all proposed sets", cases)


def pooled_rows():
    # Each row is (axial, perpendicular length). Allow half-integer thresholds.
    trials = holes = 0
    for a, e, lower, upper, twice_t, sign in product(
        (-3, 0, 2), (0, 2), range(4), range(4), (-4, -1, 0, 1, 4), (-1, 1)
    ):
        if lower > upper:
            continue

        def legal(z, w2, size):
            # Compare at the average coordinates z/size and sqrt(w2)/size.
            radius2 = z*z + w2
            numerator = 2 * (a*size + e*z)
            return (size*lower)**2 <= radius2 <= (size*upper)**2 and (
                sign * signed_square(numerator)
                >= sign * signed_square(twice_t) * (2*size*size + radius2)
            )

        rows = [(z, w) for z in range(-upper, upper+1) for w in range(upper+1)
                if legal(z, w*w, 1)]
        for b in (2, 3):
            for choice in combinations_with_replacement(rows, b):
                z = sum(i for i, _ in choice)
                w = sum(j for _, j in choice)
                radius2 = z*z + w*w
                holes += radius2 < (b*lower)**2
                if sign * twice_t >= 0:
                    target = max(radius2, (b*lower)**2)
                else:
                    target = (b*upper)**2
                assert target - z*z >= w*w and legal(z, target - z*z, b)
                trials += 1
    assert holes > 0
    print("Pooled pairs and triples", trials, "inside the excluded inner ball", holes)


def rank_three():
    # Classes 00, 10, 01, 11, with IDs 4, 1, 3, 2. Identical unit heads,
    # unit query head, validation body zero and axial coordinates zero.
    cases = [
        ((-4, -4, -12), (0, 0, -8), (3, -3, -4), (5, -5, 0)),
        ((-2, 2, -2), (-2, 2, -1), (-1, -1, -1), (-1, -1, -2)),
    ]

    def det(a, b, c):
        return sum(a[i] * (b[i-2]*c[i-1] - b[i-1]*c[i-2]) for i in range(3))

    for case, rows in enumerate(cases):
        assert any(det(*triple) for triple in combinations(rows, 3))
        x = [(b+d-a-c)//2 for a, b, c, d in zip(*rows, strict=True)]
        y = [(c+d-a-b)//2 for a, b, c, d in zip(*rows, strict=True)]
        assert all(2*i == b+d-a-c and 2*j == c+d-a-b
                   for (a, b, c, d), i, j in zip(zip(*rows), x, y, strict=True))
        triples = []
        for s in (-1, 0, 1):
            # The endpoints each kill one coordinate. A surviving coordinate
            # scales by sqrt(2), accounted for exactly in the inner product.
            def dot(p, q):
                return (1+s)*p[0]*q[0] + (1-s)*p[1]*q[1] + p[2]*q[2]

            lengths2 = [dot(p, p) for p in rows]
            assert lengths2 == [sum(u*u for u in p) for p in rows]
            assert min(lengths2[:2]) > max(lengths2[2:])
            triples.append((dot(x, x), dot(y, y), dot(x, y)))
        if case == 0:
            assert all(b == 4*a for a, b, c in triples)
            margins = [c - F(19, 20)*2*a for a, _, c in triples]
            assert margins[0] < margins[1] < 0 < margins[2]
        else:
            assert all(a == 0 for a, b, c in triples)
        print("Rank reduction, endpoint / original / endpoint", triples)


def hull(points):
    points = sorted(set(points))

    def chain(seq):
        out = []
        for x, y in seq:
            while len(out) >= 2:
                (a, b), (u, v) = out[-2:]
                if (u-a)*(y-b) > (v-b)*(x-a):
                    break
                out.pop()
            out.append((x, y))
        return out[:-1]

    return set(chain(points) + chain(reversed(points)))


def projected_sets():
    # Prepend head coordinate 1 and use q=(1,0,0). All heads have norm² 26.
    # The head cut is after ID 5 and the priority split is after ID 8.
    blocks = (
        [(3, 4), (0, 5), (3, 4), (-3, 4), (-5, 0)],
        [(0, -5), (4, -3), (-4, -3)],
        [(5, 0), (3, -4), (-3, -4)],
    )
    diffs = {(x-u, y-v) for block in blocks
             for (x, y), (u, v) in combinations(block, 2) if (x, y) != (u, v)}
    orders = set()
    for (a, b), (c, d) in combinations(diffs, 2):
        det = a*d-b*c
        if not det:
            continue
        for e, f in product((-1, 1), repeat=2):
            u, v = (d*e-b*f)*det, (a*f-c*e)*det
            if all(u*x+v*y for x, y in diffs):
                orders.add(tuple(tuple(sorted(block, key=lambda p: -u*p[0]-v*p[1]))
                                 for block in blocks))

    def total(parts):
        return tuple(sum(p[i] for block in parts for p in block) for i in range(2))

    counts = vertices = interior = 0
    for ks in product(range(6), range(4), range(4)):
        if sum(ks) != 5:
            continue
        choices = [combinations(block, k) for block, k in zip(blocks, ks, strict=True)]
        sums = {total(parts) for parts in product(*choices)}
        corners = hull(sums) if len(sums) > 1 else sums
        tested = {total([block[:k] for block, k in zip(order, ks, strict=True)])
                  for order in orders}
        assert corners <= tested <= sums
        vertices += len(corners)
        interior += len(sums - tested)
        counts += 1
    assert interior
    print("Projection count patterns", counts, "vertices", vertices, "omitted sums", interior)


def lower_squared(r):
    d = F(22, 5)
    center = max(0, (d-2-2*r)/4)
    dot = 135 - d*d/4 + center*center
    gap = 144*(36+d*d) + 36*center*center
    return dot*dot/(gap + dot*dot)


def endpoints():
    # The inverse squared cosine gives an independent expression.
    x, y = lower_squared(0), lower_squared(2)
    target = F(33, 40)**2
    assert x == F(10647169, 15637669)
    assert y == lower_squared(F(6, 5)) == F(1627, 1973)**2
    assert F(4, 5)**2 < y < target < x < F(413, 500)**2
    assert lower_squared(F(185725, 10**6)) > target > lower_squared(F(185726, 10**6))
    mixed = 288 - F(413, 500)*(306 + F(121, 25)) - F(87, 20)**2
    assert mixed > 12
    # Centered scalar updates at R=.19 with one example from each of A and B.
    lam, r = F(17, 5) - F(1, 10**6), F(19, 100)
    assert 11*(17+2*lam)**2 > 289*(10+lam*lam)
    a, b = (-3-lam-2*r)/4, (1+3*lam-2*r)/4
    cos2 = (135+a*b)**2/((153+a*a)*(153+b*b))
    assert lower_squared(r) < cos2 < target
    print("Squared limits", x, y, "mixed lower bound", mixed)
    print("At cosine 33/40, critical radius in (0.185725, 0.185726)")
    print("Strict failure at R=0.19 with B length", lam)


def panel():
    # m=2, two body coordinates in hundredths. Each C can be zero or one
    # of the four axial endpoints of its disk. Its numerator is negative.
    rows_a = [(-100, 0), (-80, 0), (-60, 80), (0, 0)]
    rows_b = [(-1000, 0), (-25, 0), (0, 0), (200, 200), (339, 0), (340, 0)]
    radii = [0, 18, 19, 120, 200]
    bounds = {r: lower_squared(F(r, 100)) for r in radii}
    c_sums = {r: {(i*r, j*r) for i, j in product(range(-4, 5), repeat=2)
                  if abs(i)+abs(j) <= 4} for r in radii}

    def score(i, body):
        z, w = body
        num = (1900 if i < 2 else 1700) + 2*z
        return F(signed_square(num), 100000+z*z+w*w)

    def winners(rows):
        return tuple(sorted(sorted(range(4), key=lambda i: (-score(i, rows[i]), i))[:2]))

    tie = [rows_a[0]]*2 + [rows_b[-1]]*2
    assert score(0, tie[0]) == score(2, tie[2]) and winners(tie) == (0, 1)
    base = [rows_a[1]]*2 + [rows_b[1]]*2
    assert winners(base) == (0, 1)
    for i in range(4):
        other = base.copy()
        other[i] = rows_a[0] if i < 2 else rows_b[2]
        assert winners(other) != (0, 1)
    seen = set()
    trials = 0
    for rows in product(rows_a, rows_a, rows_b, rows_b):
        win = winners(rows)
        seen.add(win)
        swaps = sum(i >= 2 for i in win)
        # Scale the two centered sums by 400.
        z, w = zip(*rows, strict=True)
        x0, y0 = 4*sum(z[:2])-sum(z), 4*sum(z[i] for i in win)-sum(z)
        x1, y1 = 4*sum(w[:2])-sum(w), 4*sum(w[i] for i in win)-sum(w)
        for r in radii:
            bound = bounds[r]
            for i, j in c_sums[r]:
                a, b, c, d = x0-i, x1-j, y0-i, y1-j
                head = 2400*(1-swaps)
                xx = 9600**2 + 2400**2 + a*a + b*b
                yy = 9600**2 + head**2 + c*c + d*d
                xy = 9600**2 + 2400*head + a*c + b*d
                assert xy > 0 and xy*xy*bound.denominator > xx*yy*bound.numerator
                trials += 1
    assert seen == set(combinations(range(4), 2))
    print("Centered cosine checks", trials, "distinct sets", len(seen), "single flips", len(base))


if __name__ == "__main__":
    assert __debug__
    priorities()
    pooled_rows()
    rank_three()
    projected_sets()
    endpoints()
    panel()
