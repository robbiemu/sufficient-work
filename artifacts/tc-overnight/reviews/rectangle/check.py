"""Small exact checks for the joint nearest-factor results. No project imports."""

from fractions import Fraction as Q
from itertools import combinations, product


def e(n, i):
    return tuple(int(j == i) for j in range(1, n + 1))


def sparse(m, k, *entries):
    a = [[0] * k for _ in range(m)]
    for i, j, value in entries:
        a[i - 1][j - 1] += value
    return tuple(map(tuple, a))


def flat(a):
    return tuple(x for row in a for x in row)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def mm(a, b):
    return tuple(tuple(dot(row, col) for col in zip(*b)) for row in a)


def rank(a):
    pivots = {}
    for row in a:
        v = list(map(Q, row))
        for j, x in enumerate(v):
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [y / x for y in v]
                break
            v[:] = [y - x * z for y, z in zip(v, pivots[j], strict=True)]
    return len(pivots)


def loss(x, v):
    return sum((a - b) ** 2 for a, b in zip(x, v, strict=True))


def nearest(x, book):
    """All minimizers in priority order. The first wins."""
    costs = [loss(x, v) for v in book]
    best = min(costs)
    return tuple(i for i, c in enumerate(costs) if c == best)


def ties(x, weights):
    return nearest(flat(x), map(flat, weights))


def permutation(k, images):
    unused = iter(sorted(set(range(1, k + 1)) - set(images.values())))
    cols = [e(k, images[i] if i in images else next(unused)) for i in range(1, k + 1)]
    return tuple(zip(*cols))


def polynomial_trials():
    # A = I3. Both columns of B are e1. The last weight row is fixed at zero.
    h = (sparse(3, 3, (1, 2, 1)), sparse(3, 3, (2, 2, 4)))
    p = sparse(3, 3, (2, 2, 1), (3, 3, 1))
    diffs = (sparse(3, 2, (1, 1, 2)), sparse(3, 2, (2, 2, 2)))
    q = ((Q(1, 2),) * 2,) * 2
    assert rank([flat(mm(a, p)) for a in h]) == rank([flat(mm(a, q)) for a in diffs]) == 2
    private = (((-2, 0, 0), (0, 0, 0)), ((0, -1, 0), (0, 1, 0)))
    weights = (((0, 0, 0), (0, 1, 0)), ((0, -3, 0), (0, 1, 0)))
    bad_z = bad_t = valid = 0
    masks = set()
    for a, b, i, j in product(range(2), repeat=4):
        u, v = weights[0][i][1], weights[1][j][1]
        for step in range(1, 5):
            z = step * (Q(1, 24), Q(1, 8))[a]
            x = (1 - z) * (-2, Q(-1, 3))[a] + z
            y = (1 - z) * (-1, 1)[b]
            col = (x, y, 0)
            assert [nearest(col, book) for book in private] == [(a,), (b,)]
            rows = [(0,) * (3 * r) + col + (0,) * (6 - 3 * r) for r in range(3)]
            joint_rank = rank(rows + list(map(flat, h)))
            if joint_rank < 5:
                assert a == 1 and z == Q(1, 4) and joint_rank == 3
                bad_z += 1
                continue
            for numerator in (0, 1, 2, 3, 4, 12):
                t = Q(numerator, 12)
                w = (1 - t) * v - 2 * t
                g = (((1 - u * y) / x, u, 0), (-w * y / x, w, 0), (0, 0, t))
                assert mv(g, col) == e(3, 1)
                if t == 1:
                    assert rank(g) == 3
                    continue
                assert [nearest(g[r], weights[r]) for r in (0, 1)] == [(i,), (j,)]
                if t == 0:
                    assert rank(g) < 3
                elif rank(g) < 3:
                    assert j == 1 and t == Q(1, 3)
                    bad_t += 1
                else:
                    valid += 1
                    masks.add((a, b, i, j))
    assert (len(masks), valid, bad_z, bad_t) == (16, 196, 8, 28)
    print(f"Two polynomial searches recovered {len(masks)} masks with {valid} strict witnesses")
    print(f"Rejected {bad_z} deficient systems and {bad_t} singular positive trials")


def rank_edges():
    unit, other = e(2, 1), e(2, 2)
    weights = ((unit, other), (unit, (0, 2)))
    books = ((unit, (-1, 0)), ((-1, 0), unit))
    # B = [e1,e1]. The two first private choices together force y_1 = 0.
    swap = (other, unit)
    assert mv(swap, other) == unit and rank(swap) == 2
    assert all(nearest(other, book) == (0, 1) for book in books)
    assert ties(swap, weights) == (0,)
    for sign, d in product((-1, 1), (1, 2)):
        g = ((sign, 0), (0, d))
        y = (sign, 0)
        assert rank(g) == 2 and mv(g, y) == unit
        assert all(book[nearest(y, book)[0]] == y for book in books)
        assert ties(g, weights) == (d - 1,)
        # B = 0 keeps the private ties even when the weight changes.
        assert mv(g, (0, 0)) == (0, 0)
        assert all(nearest((0, 0), book) == (0, 1) for book in books)
    # Full B, zero A. All projected words coincide, their norms still matter.
    zero = sparse(2, 2)
    assert ties(zero, (weights[1], weights[0])) == (1,)
    assert ties(zero, (sparse(2, 2, (1, 1, 1)), sparse(2, 2, (1, 1, -1)))) == (0, 1)
    for s, t in product((-1, 1), repeat=2):
        g = ((s, 0), (0, t))
        assert rank(g) == 2 and mm(zero, g) == zero
        for i, y in enumerate(g, 1):
            assert mv(g, y) == e(2, i)
            assert nearest(y, (e(2, i), tuple(-a for a in e(2, i)))) == (int(y[i - 1] < 0),)
    # B = [e1,e2] in dimension 3. The weight difference vanishes on e3.
    w = tuple(((d, 0, 0), e(3, 2), e(3, 3)) for d in (1, 2))
    private = ((0, 0, -1), (0, 0, 1))
    for d, s, t in product((1, 2), (-1, 1), (-1, 1)):
        g = ((d, 0, 0), (0, 1, 0), (-d * s, -t, 1))
        assert rank(g) == 3 and ties(g, w) == (d - 1,)
        for i, y, sign in ((1, (Q(1, d), 0, s), s), (2, (0, 1, t), t)):
            assert mv(g, y) == e(3, i) and nearest(y, private) == ((sign + 1) // 2,)
    print("Checked zero rank, repeated inputs, priority ties and all 8 masks with a failed projection")


def isolated_tie():
    # B = [e1,e1]. The two first words force the common preimage onto e2.
    target = e(2, 1)
    weights = tuple((target, (-2, d)) for d in (1, 2))
    first = ((1, 1), (-1, 1))
    second = ((-1, -1), (1, -1))
    passing = {}
    for h, i, j in product((0, 1), repeat=3):
        costs = (loss(target, mv(weights[h], first[i])), loss(target, mv(weights[h], second[j])))
        if costs[1] <= 4:
            passing[h, i, j] = costs
    assert passing == {(1, 0, 0): (0, 4), (1, 1, 0): (20, 4)}
    swap = (e(2, 2), target)
    assert mv(swap, e(2, 2)) == target and ties(swap, weights) == (0,)
    assert nearest(e(2, 2), first) == nearest(e(2, 2), second) == (0, 1)
    g, y = ((-1, 0), (0, 2)), (-1, 0)
    assert rank(g) == 2 and mv(g, y) == target and ties(g, weights) == (1,)
    assert nearest(y, first) == (1,) and nearest(y, second) == (0,)
    print("Budget 4 leaves (0, 4) excluded by a forced private tie and (20, 4) attained")


def affine_spaces(n, codim, values):
    # Unique reduced row-echelon directions and offset zero at the pivots.
    for pivots in combinations(range(n), n - codim):
        free = sorted(set(range(n)) - set(pivots))
        slots = [(i, j) for i, p in enumerate(pivots) for j in free if j > p]
        for entries in product(values, repeat=len(slots)):
            rows = [list(e(n, p + 1)) for p in pivots]
            for (i, j), x in zip(slots, entries):
                rows[i][j] = x
            for offset in product(values, repeat=codim):
                v = [0] * n
                for j, x in zip(free, offset):
                    v[j] = x
                yield v, rows


def flanders():
    for width, values in ((2, (-1, 0, 1)), (3, (0, 1))):
        def singular(z):
            return all(z[i] * z[width + j] == z[j] * z[width + i]
                       for i, j in combinations(range(width), 2))

        for codim in (width - 1, width):
            count = left = right = 0
            for offset, rows in affine_spaces(2 * width, codim, values):
                count += 1
                basis = [offset, *rows]
                # Every minor is quadratic. Test its coefficients by polarization.
                if not all(map(singular, basis)):
                    continue
                if not all(singular([x + y for x, y in zip(a, b)])
                           for a, b in combinations(basis, 2)):
                    continue
                assert codim == width and not any(offset)
                by_col = [(z[i], z[i + width]) for z in rows for i in range(width)]
                fixed_left = rank(by_col) < 2
                fixed_right = width == 2 and rank([z[i:i + 2] for z in rows for i in (0, 2)]) < 2
                assert fixed_left != fixed_right
                left += fixed_left
                right += fixed_right
            expected = (0, 0) if codim < width else {2: (4, 4), 3: (3, 0)}[width]
            assert (left, right) == expected
            print(f"2x{width} codimension {codim} checked {count} spaces, "
                  f"singular with fixed left null {left}, fixed right null {right}")


def boundary_cells():
    # A includes R3 in R4. All private preimages yielding the desired pair
    # have y_12 >= 0, y_13 <= 0 and y_22, y_23 >= 1 (column index first).
    weights = [sparse(4, 3, (4, 1, 1))] + [sparse(4, 3, (3, 1, s)) for s in (-1, 1)]
    first = ((0, 1, -1), (0, -1, -1), (0, 1, 1))
    second = ((0, 2, 2), (0, 0, 2), (0, 2, 0))
    g = (e(3, 1), (0, Q(1, 2), 0), (0, -1, 1))
    x = g + ((0, 0, 0),)
    assert rank(g) == 3 and mv(g, e(3, 1)) == e(3, 1) and mv(g, second[0]) == e(3, 2)
    assert ties(x, weights) == nearest(e(3, 1), first) == (0, 1, 2)
    assert nearest(second[0], second) == (0,)
    reverse = (first[1], first[0], first[2])
    assert reverse[nearest(e(3, 1), reverse)[0]] != first[0]
    assert weights[::-1][ties(x, weights[::-1])[0]] != weights[0]
    # Rank-deficient A, D of rank one, same weight ties.
    g = permutation(3, {2: 3, 3: 2})
    a = sparse(4, 3, (1, 1, 1), (3, 3, 1))
    assert rank(a) == rank(mm(a, g)) == 2 and ties(mm(a, g), weights) == (0, 1, 2)
    assert mv(g, e(3, 1)) == e(3, 1) and mv(g, e(3, 3)) == e(3, 2)
    assert mv(a, e(3, 2)) == (0,) * 4
    # Shift the affine cell to X_31 = 1, then put the normal in J with c = 0.
    g = permutation(3, {1: 3, 2: 1, 3: 2})
    assert mv(g, e(3, 2)) == e(3, 1) and mv(g, e(3, 3)) == e(3, 2)
    x = g + ((0,) * 3,)
    shifted = [sparse(4, 3, (4, 1, 1), (3, 1, 1)), sparse(4, 3, (3, 1, 2)), sparse(4, 3)]
    assert ties(x, weights)[0] != 0 and ties(x, shifted) == (0, 1, 2)
    a = sparse(4, 3, (1, 1, 1))
    along_j = [weights[0]] + [sparse(4, 3, (1, 1, s)) for s in (-1, 1)]
    assert rank(mm(a, g)) == 1 and ties(mm(a, g), along_j) == (0, 1, 2)
    # Moving one normal from column 1 to column 2 breaks the common input line.
    u = sparse(5, 4, (5, 1, 1))

    def book(j):
        return [u] + [sparse(5, 4, (i, col, s))
                      for i, col in ((3, 1), (4, j)) for s in (-1, 1)]

    cycle = permutation(4, {1: 4, 2: 3, 3: 1, 4: 2})
    assert all(mv(cycle, e(4, i + 2)) == e(4, i) for i in (1, 2))
    assert ties(cycle + ((0,) * 4,), book(1))[0] != 0
    assert ties(cycle + ((0,) * 4,), book(2)) == tuple(range(5))
    swap = permutation(4, {2: 4, 4: 2})
    assert mv(swap, e(4, 1)) == e(4, 1) and mv(swap, e(4, 4)) == e(4, 2)
    assert ties(swap + ((0,) * 4,), book(1)) == tuple(range(5))
    print("Checked priority reversals, deficient products, shifted cells and two normal spaces")


def frontier(pairs):
    return {x for x in pairs if not any(y != x and y[0] <= x[0] and y[1] <= x[1]
                                        for y in pairs)}


def sharp_family():
    cases = triples = corners = 0
    for l, eps in product(range(1, 5), (Q(1, 5), Q(1, 2), Q(9, 10))):
        k, m, s, t = l + 2, l + 3, l + 1, l + 2
        common = [(1, s, 1), (2, t, 1)]
        weights = [sparse(m, k, *common, (m, 1, 3))]
        for j, sign in product(range(1, l + 1), (-1, 1)):
            weights.append(sparse(m, k, *common, (3, j, sign), (m, s, 2), (m, t, 2)))
        assert all(dot(flat(w), flat(w)) == 11 for w in weights)
        books = []
        for i in (s, t):
            center = e(k, i)
            books.append([center] + [tuple(a + b * step for a, b in zip(center, e(k, j)))
                                     for j, step in product((s, t), (-eps, eps))])
        dets = [(1 + a) * (1 + d) - b * c
                for a, b, c, d in product((-eps / 2, eps / 2), repeat=4)]
        assert min(dets) == 1 - eps > 0
        corners += len(dets)
        # Drop only the forbidden triple, retaining every other output as a lower bound.
        relaxed = set()
        for h, i, j in product(range(len(weights)), range(5), range(5)):
            costs = tuple(loss(e(m, r + 1), mv(weights[h], books[r][idx]))
                          for r, idx in enumerate((i, j)))
            triples += 1
            if h == i == j == 0:
                assert costs == (0, 0)
            else:
                relaxed.add(costs)
        actual = set()
        for y, other in (((1, t), s), ((s, 1), t)):
            g = permutation(k, {y[0]: 1, y[1]: 2, other: 3})
            assert rank(g) == k
            x = g + ((0,) * k,)
            assert ties(x, weights) == tuple(range(len(weights)))
            selected = []
            for i, col in enumerate(y):
                v = e(k, col)
                assert mv(g, v) == e(k, i + 1)
                idx, = nearest(v, books[i])
                selected.append(loss(e(m, i + 1), mv(weights[0], books[i][idx])))
            actual.add(tuple(selected))
        assert frontier(relaxed) == actual == {(eps ** 2, 0), (0, eps ** 2)}
        cases += 1
    print(f"Sharp family recovered both breakpoints in {cases} cases, "
          f"{triples} output triples and {corners} determinant corners")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions to run this check")
    polynomial_trials()
    rank_edges()
    isolated_tie()
    flanders()
    boundary_cells()
    sharp_family()
