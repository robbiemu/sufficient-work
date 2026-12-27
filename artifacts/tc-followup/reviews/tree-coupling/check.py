"""Independent rational checks of simultaneous caps and projected product costs."""

from fractions import Fraction as F
from itertools import combinations, product
from math import prod

if not __debug__:
    raise RuntimeError("Assertions required")


def cap_check():
    # A pentagon with two copies of a chord, one oriented each way.
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (1, 3), (3, 1)]
    cycles = [(0, 1, 2, 3, 4), (5, 6)]
    for i in (5, 6):
        cycles.extend([(1, 2, i), (0, 3, 4, i)])
    p = [1, 1, 2, 1, 2]  # thirds
    columns = [[sum(1 << j for j in c) for c in combinations(range(6), 2*v)] for v in p]
    columns[0] = columns[0][:1]  # Permute six equally weighted atoms.
    stride = [4**i for i in range(7)]
    laws = {sum(((x[u] ^ x[v]).bit_count() // 2)*s for (u, v), s in zip(edges, stride))
            for x in product(*columns)}
    # Bit k represents the cap tuple whose base-four digits form k.
    size = 4**7
    room = [sum(1 << k for k in range(size) if k//s % 4 < 3) for s in stride]
    enough = [sum(1 << k for k in range(size) if sum(k//stride[i] % 4 for i in c) >= 3)
              for c in cycles]

    def upward(bits):
        for mask, s in zip(room, stride):
            for _ in range(3):
                bits |= (bits & mask) << s
        return bits

    count = 0
    for signs in product((0, 1), repeat=7):
        flip = sum(3*s*neg for neg, s in zip(signs, stride))
        realized = upward(sum(1 << (k ^ flip) for k in laws))
        d = sum(abs(p[u] - (3-p[v] if neg else p[v]))*s
                for (u, v), neg, s in zip(edges, signs, stride))
        test = upward(1 << d)
        for mask, c in zip(enough, cycles):
            if sum(signs[i] for i in c) % 2:
                test &= mask
        assert test == realized
        count += realized.bit_count()
    print("Pentagon with doubled chord,", count, "of", 128*size, "cap systems feasible")


def direct(p, edges):
    # Coordinates in the order (second, first). Each word gives raw squared
    # errors. Keep the constant and singleton means as the only equalities.
    n = len(p)
    words = list(product((0, 1), repeat=n))
    costs = [[sum(w*((x[i]-p[i])-s*(x[j]-p[j]))**2
                  for i, j, s, task, w in edges if task == t) for x in words]
             for t in (2, 1)]
    order = sorted(range(n), key=p.__getitem__, reverse=True)

    def support(a, b):
        # Feasible initial basis from the nested threshold words, with ties.
        basis = [words.index(tuple(int(i in order[:k]) for i in range(n)))
                 for k in range(n+1)]
        columns = [[1] + [x[i] for i in order] + [0] for x in words + [p]]
        rows = [[F(x[k]-x[k+1]) for x in columns] for k in range(n+1)]
        reduced = [cost + [0] for cost in costs]

        def eliminate(row, pivot, j):
            if row[j]:
                row[:] = [u-row[j]*v for u, v in zip(row, pivot)]

        for row, j in zip(rows, basis):
            for cost in reduced:
                eliminate(cost, row, j)
        # Lexicographic minimization with Bland's rule.
        for _ in range(1000):
            j = next((j for j, (u, v) in enumerate(zip(*reduced)) if j < len(words)
                      and (a*u+b*v, u if b else v) < (0, 0)), None)
            if j is None:
                break
            k = min((row[-1]/row[j], basis[i], i)
                    for i, row in enumerate(rows) if row[j] > 0)[2]
            basis[k] = j
            pivot = rows[k] = [x/rows[k][j] for x in rows[k]]
            for row in rows + reduced:
                if row is not pivot:
                    eliminate(row, pivot, j)
        else:
            raise AssertionError("pivot limit reached")
        mass = [row[-1] for row in rows]
        assert min(mass) >= 0 and sum(mass) == 1
        assert all(sum(m*words[j][i] for m, j in zip(mass, basis)) == p[i] for i in order)
        point = tuple(sum(m*c[j] for m, j in zip(mass, basis)) for c in costs)
        # Recover an affine minorant and check it on every word and at p.
        values = [a*u+b*v for u, v in zip(*costs)]
        dual = [z-a*u-b*v for z, u, v in zip(values, *reduced)]

        def bound(x):
            return dual[0]+sum(x[i]*(dual[1 << (n-i-1)]-dual[0]) for i in order)

        assert all(bound(x) <= z for x, z in zip(words, values))
        assert bound(p) == a*point[0]+b*point[1]
        return point

    def between(left, right):
        if left == right:
            return [left]
        a, b = left[1]-right[1], right[0]-left[0]
        assert a > 0 and b > 0
        mid = support(a, b)
        if mid == left:
            return [left, right]
        return between(left, mid)[:-1]+between(mid, right)

    return between(support(1, 0), support(0, 1))


def path_check():
    # Three mixed paths, one pure path and opposite direct edges.
    p = (F(1, 2), F(1, 2), F(1, 3), F(7, 12), F(1, 2), F(2, 5))
    paths = [[(0, 2, 1, 1), (2, 1, 1, 2)],
             [(0, 3, 1, 1), (3, 1, -1, 2)],
             [(0, 4, -1, 1), (4, 1, -1, 2)],
             [(0, 5, -1, 2), (5, 1, 1, 2)],
             [(0, 1, 1, 2)], [(0, 1, -1, 1)]]

    def d(i, j, s, *_):
        return abs(p[i]-(p[j] if s == 1 else 1-p[j]))

    for index, weights in enumerate([(4, 2, 3, 5, 2, 3, 7, 1, 2, 4),
                                     (0, 2, 3, 0, 2, 3, 0, 1, 2, 4),
                                     (2, 4, 1, 2, 3, 6, 7, 1, 2, 4),
                                     (0,)*10]):
        it = iter(weights)
        current = [[e+(next(it),) for e in path] for path in paths]
        edges = sum(current, [])
        floors = [sum(e[-1]*d(*e)*(1-d(*e)) for e in edges if e[3] == t) for t in (2, 1)]
        curve = [(x-floors[0], y-floors[1]) for x, y in direct(p, edges)]
        # Enumerate all single-edge allocations at every knot, without sorting
        # weights or assuming any one task can always pay.
        signs = [prod(e[2] for e in path) for path in current]
        lengths = [sum(d(*e) for e in path) for path in current]
        knots = {0, 1} | {l if s == 1 else 1-l for l, s in zip(lengths, signs)}
        candidates, ordered = set(), []
        for q in knots:
            r = [max(0, (q if s == 1 else 1-q)-l) for l, s in zip(lengths, signs)]
            for choice in product(*current):
                candidates.add(tuple(sum(e[-1]*v for e, v in zip(choice, r) if e[3] == t)
                                     for t in (2, 1)))
            # Reproduce the proposed order just for this graph. The last three
            # paths are pure. A zero in the first three removes the whole cost.
            x = r[3]*min(weights[6:8])+r[4]*weights[8]
            y = r[5]*weights[9]
            moves = []
            for j in range(3):
                u, v = weights[2*j:2*j+2]
                if u*v:
                    y += u*r[j]
                    moves.append((F(u, v), u*r[j], v*r[j]))
            ordered.append((x, y))
            for _, saving, charge in sorted(moves, reverse=True):
                x, y = x+charge, y-saving
                ordered.append((x, y))
        assert set(curve) <= set(ordered) <= candidates
        assert len(ordered) <= (len(paths)+2)*(len(paths)+1)
        assert min(candidates)[0] == curve[0][0]
        assert min(y for x, y in candidates) == curve[-1][1]
        for (x, y), (u, v) in zip(curve, curve[1:]):
            assert all((y-v)*(z-x)+(u-x)*(w-y) >= 0 for z, w in candidates)
        print("Path case", index, "excess vertices", [(str(x), str(y)) for x, y in curve])


def chain_check():
    edges = [(i, j, -1, 1 if (i, j) in ((1, 2), (2, 3)) else 2, 1)
             for i, j in combinations(range(5), 2) if j-i <= 2]
    for p in (F(1, 3), F(2, 5), F(9, 20), F(1, 2)):
        h = 2*p*(1-2*p)
        curve = [(x-5*h, y-2*h) for x, y in direct((p,)*5, edges)]
        r, s = max(0, 6*p-2), max(0, 10*p-4)
        assert curve == sorted({(s, 2*r-s), (r, r), (3*r, 0)})
    print("Chain without symmetry reduction, four complete curves matched")


def clique_check():
    edges = [(i, j, -1, 1 if (i, j) == (0, 1) else 2, 1)
             for i, j in combinations(range(4), 2)]
    for p in (F(1, 4), F(251, 1000), F(1, 3), F(3, 8)):
        h = 2*p*(1-2*p)
        curve = [(x-5*h, y-h) for x, y in direct((p,)*4, edges)]
        gap = 2*(4*p-1)
        start = max(0, 6*p-2)
        assert curve == sorted({(start, gap-start), (gap, 0)})
    print("K4 with first task 01, excess at 3/8", [(str(x), str(y)) for x, y in curve])


cap_check()
path_check()
chain_check()
clique_check()
