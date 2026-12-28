"""Exact checks for the shear criterion. Standard library only. No model data."""
from fractions import Fraction as Q
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def dist2(x, y):
    return sum((a-b)**2 for a, b in zip(x, y, strict=True))


def masks(lines, radius2=None):
    """Read every face of a line arrangement meeting a closed disk.

    Each comparison is a*x+b*y>d. None removes the disk constraint.
    Trace each line from its nearest point to the origin along (-b,a).
    Signs on each open edge are constant, as are the signs immediately
    to either side. Test the vertices, tangencies and center separately.
    """
    strict, preferred = set(), set()

    def record(values):
        mask = sum(1 << i for i, v in enumerate(values) if v > 0)
        preferred.add(mask)
        if all(values):
            strict.add(mask)

    record([-d for _, _, d in lines])
    for a, b, d in lines:
        n2 = a*a+b*b
        if not n2:
            continue
        parallel = [a*j-b*i for i, j, _ in lines]
        normal = [a*i+b*j for i, j, _ in lines]
        intercept = [Q(d*w, n2)-c for w, (_, _, c) in zip(normal, lines)]

        def values(t):
            return [v+t*w for v, w in zip(intercept, parallel)]

        def norm2(t):
            return Q(d*d, n2)+n2*t*t

        cuts = {Q(0)} | {Q(-v, w) for v, w in zip(intercept, parallel) if w}
        cuts = sorted(cuts)
        for t in cuts:
            if radius2 is None or norm2(t) <= radius2:
                record(values(t))
        for lo, hi in zip([None]+cuts, cuts+[None]):
            closest = lo if lo is not None and lo >= 0 else hi
            if radius2 is not None and norm2(closest) >= radius2:
                continue
            # The edge meets the open disk. Its sign data apply everywhere on it.
            t = hi-1 if lo is None else lo+1 if hi is None else (lo+hi)/2
            v = values(t)
            record(v)
            for side in (-1, 1):
                record([x or side*w for x, w in zip(v, normal)])
    return strict, preferred


def boundary_tests():
    bases = [((1, 0), (0, 1)), ((1, 2), (2, -1)), ((-2, 1), (1, 1)),
             ((0, -1), (-2, 3)), ((1, 1), (2, Q(201, 100))),
             ((2, -3), (-4, 6)), ((1, 0), (1, 0)),
             ((1, 0), (0, 0)), ((0, 0), (0, 0))]
    counts = [0, 0, 0, 0]
    for u, v in bases:
        for s, t in product((-2, -1, 0, Q(1, 3), 1), repeat=2):
            if u[0]*v[1] == u[1]*v[0]:
                lines = [(*u, s), (*v, t)]
                for radius2 in (None, 0, 1, 4):
                    assert all(len(m) < 4 for m in masks(lines, radius2))
                    counts[0] += 1
                continue
            # Pick h first to force zeros and both sign choices on the boundary.
            z = tuple(s*i+t*j for i, j in zip(u, v))
            lines = [(*u, dot(u, z)), (*v, dot(v, z))]
            star = dot(z, z)
            caps = [None, star, star+Q(1, 100)]
            if star:
                caps.append(Q(star, 2))
            for cap in caps:
                above = cap is None or cap > star
                boundary = cap == star and s < 0 and t < 0
                strict, preferred = masks(lines, cap)
                assert (len(strict) == 4) == above
                assert (len(preferred) == 4) == (above or boundary)
                counts[1] += 1
                counts[2] += boundary
                counts[3] += cap == star and (s == 0 or t == 0)
    print(f"Rank deficient {counts[0]} checks, full rank {counts[1]} checks")
    print(f"Boundary all negative {counts[2]} checks, zero component {counts[3]} checks")


def two_entry_examples():
    # A=(1,0), transformed to (1,z). A dummy second variable leaves masks unchanged.
    a = (1, 0)

    def line(u, v):
        return v[1]-u[1], 0, Q(dist2(a, v)-dist2(a, u), 2)

    b = (2, 1)
    assert masks([line(a, b)], 1) == ({0}, {0})
    assert masks([line(b, a)], 1) == ({1}, {0, 1})
    assert masks([line(a, b)], Q(101, 100)) == ({0, 1}, {0, 1})
    assert masks([line(a, (2, 0))]) == ({0}, {0})
    assert masks([line(a, a)]) == (set(), {0})
    obstruction = ((0, 0), (1, 2))
    assert masks([line(*obstruction)], Q(9, 16)) == ({0}, {0})
    assert masks([line(*obstruction)], Q(10, 16)) == ({0, 1}, {0, 1})
    assert [(1-u[0])**2 for u in obstruction] == [1, 0]
    print("One-row examples and an identical-word case passed")

    first, second = ((1, -1), (2, 0)), ((3, 0), (1, 2))
    strict, preferred = masks([line(*first), line(*second)], 1)
    assert strict == preferred == {0, 3}
    losses = [(1-first[m & 1][0])**2 + (1-second[m >> 1][0])**2 for m in range(4)]
    assert losses == [4, 5, 0, 1]
    print("Linked rows admit masks 0 and 3 with losses 4 and 1 on each product")


def shared_example():
    # F = (x,y)^T (1,-1). The columns below are decoded exactly at unit scale.
    rows = [(8, 1, 1, -1), (16, 4, 4, -4)]
    inputs = [(127, 0, 1, 1), (0, 127, 2, 2)]
    assert all(max(map(abs, c)) == 127 and c[2] == c[3] for c in inputs)
    books, lines = [], []
    for a, row in enumerate(rows, 1):
        peak = max(map(abs, row))
        s = Q(585*a, 512)
        assert Q(peak, 8) == a and abs(Q(peak, 7)-s) < Q(a, 2048)
        assert s == 1170*Q(a, 1024)  # binary16 step in [a,2a)
        book = [tuple(scale*max(-7, min(7, round(Q(w, scale)))) for w in row)
                for scale in (s, Q(a))]
        books.append(book)
        u, v = book
        slope = (v[2]-u[2])-(v[3]-u[3])
        lines.append((row[0]*slope, row[1]*slope, (dist2(row, v)-dist2(row, u))/2))
    (a, b, d), (c, e, f) = lines
    determinant = a*e-b*c
    assert determinant == Q(5329, 1024)
    x, y = (d*e-b*f)/determinant, (a*f-d*c)/determinant
    star = 2*(x*x+y*y)
    h = (2*(e*x-c*y)/determinant, 2*(a*y-b*x)/determinant)
    assert star == Q(1154959353, 536870912) and h[0] > 0 > h[1]
    print(f"W4A8 determinant {determinant}, joint bisector ({x}, {y}), R* squared {star}")
    costs = []
    for mask, point in enumerate([(0, 0), (Q(-3, 8), Q(5, 4)), (Q(-1, 8), 0), (Q(-1, 4), 0)]):
        assert 2*dot(point, point) <= (4 if mask == 1 else 1)
        weights = []
        for i, (row, book) in enumerate(zip(rows, books)):
            offset = dot(row[:2], point)
            transformed = (*row[:2], row[2]+offset, row[3]-offset)
            assert all(dot(transformed, col) == dot(row, col) for col in inputs)
            bit = (mask >> i) & 1
            assert dist2(transformed, book[bit]) < dist2(transformed, book[1-bit])
            weights.append(book[bit])
        costs.append(tuple(sum(((dot(w, col)-dot(row, col))*Q(512, 127))**2
                               for row, w in zip(rows, weights)) for col in inputs))
    assert costs == [(5, 90593), (262148, 85264), (1048577, 5329), (1310720, 0)]
    for label, cap in [("1", 1), ("R*", star), ("2", 4)]:
        strict, preferred = masks(lines, Q(cap, 2))  # divide out the basis norm squared
        assert strict == preferred == ({0, 2, 3} if cap <= star else set(range(4)))
        optimum = min(costs[m][0] for m in preferred if costs[m][1] <= 85264)
        assert optimum == (1048577 if cap <= star else 262148)
        print(f"R = {label} admits {sorted(preferred)}, best first loss at 85264 is {optimum}")
    support = [85264*u+1048572*v for u, v in costs]
    assert support[0] == support[2] < support[1] == support[3]
    assert tuple((15*x+y)/16 for x, y in zip(costs[0], costs[2])) == (Q(262163, 4), 85264)
    print("Masks 0 and 2 at weights 15/16 and 1/16 attain (262163/4, 85264)")


if __name__ == "__main__":
    boundary_tests()
    two_entry_examples()
    shared_example()
