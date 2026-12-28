"""Independent finite controls for the signed upper-bound test."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Assertions required")


def odd_distance(n, edges, caps):
    """Compute shortest flipped walks in thirds, truncating at one."""
    d = [[0 if i == j else 3 for j in range(2*n)] for i in range(2*n)]
    for (i, j, s), a in zip(edges, caps, strict=True):
        for h in (0, 1):
            u, v = 2*i+h, 2*j+(h ^ s)
            d[u][v] = d[v][u] = min(d[u][v], a)
    for k, row in enumerate(d):
        for r in d:
            for j, t in enumerate(row):
                r[j] = min(r[j], r[k]+t)
    return min(d[2*i][2*i+1] for i in range(n))


def parallel_triangle():
    pairs = list(combinations(range(3), 2))
    edges = [(i, j, s) for i, j in pairs for s in (0, 1)]
    # All probabilities below are counts out of six, means and caps out of three.
    laws = set()
    for words in combinations_with_replacement(product((0, 1), repeat=3), 6):
        counts = tuple(map(sum, zip(*words)))
        if any(t % 2 for t in counts):
            continue
        p = tuple(t//2 for t in counts)
        v = [sum((x[i] ^ x[j]) != s for x in words) for i, j, s in edges]
        for caps in product(*(range((t+1)//2, 4) for t in v)):
            laws.add((p, caps))
    predicted = set()
    for y in product(range(4), repeat=6):
        cycles = (y[0]+y[1], y[2]+y[3], y[4]+y[5], y[1]+y[3]+y[5],
                  y[1]+y[2]+y[4], y[0]+y[3]+y[4], y[0]+y[2]+y[5])
        assert min(3, *cycles) == odd_distance(3, edges, y)
        if min(cycles) < 3:
            continue
        for p in product(range(4), repeat=3):
            if all(abs(p[i]-(3-p[j] if s else p[j])) <= z
                   for (i, j, s), z in zip(edges, y, strict=True)):
                predicted.add((p, y))
    assert predicted == laws
    print("parallel triangle", 4**9, "systems", len(laws), "with laws on six atoms")


def switched_subdivision():
    # Each route contains one odd link. Several zero-length arms meet at 0.
    routes = [(0, 4, 5, 1), (0, 2), (0, 3), (1, 6, 2), (1, 7, 3), (2, 8, 9, 3)]
    retained = [(i, j, int(k == (len(r)-1)//2)) for r in routes
                for k, (i, j) in enumerate(zip(r, r[1:]))]
    switches = (1, 1, 0, 0, 0, 1, 1, 0, 0, 1)
    extra = [(0, 4, 1), (5, 8, 0)]
    graph = [(i, j, s ^ switches[i] ^ switches[j]) for i, j, s in retained+extra]
    p = tuple(1+t for t in switches)
    y = [s for _, _, s in retained] + [3, 3]
    assert sum(y[:-2]) == 6 and odd_distance(10, graph, y) == 3
    assert all(abs(p[i]-(3-p[j] if s else p[j])) <= z
               for (i, j, s), z in zip(graph, y, strict=True))

    def cost(x):
        return sum((x[i] ^ x[j]) != s for i, j, s in graph[:-2])

    for x in product((0, 1), repeat=10):
        t = sum(x[i] ^ switches[i] for i in range(4))
        assert cost(x) >= 6-t*(4-t) >= 4-t

    law = []
    for k, copies in [(1, 3), (2, 1)]:
        for chosen in combinations(range(4), k):
            owners = (0, 1, 2, 3, 0, 1, 1, 1, 2, 3)
            law.extend([tuple((a in chosen) ^ b for a, b in zip(owners, switches))]*copies)
    assert tuple(map(sum, zip(*law))) == tuple(6*a for a in p)
    assert F(sum(map(cost, law)), len(law)) == F(8, 3)
    print("switched subdivision", 2**10, "words, retained minimum 8/3 vs cap sum 2")


def split_fifth_vertex():
    # The last two vertices contract to one. Only four degrees reach four.
    graph = [(i, j, 1) for i, j in combinations(range(4), 2)]
    graph += [(i, 4+i//2, 1) for i in range(4)] + [(4, 5, 0)]
    assert odd_distance(6, graph, [1]*10+[0]) == 3
    costs = [tuple((x[i] ^ x[j]) != s for i, j, s in graph)
             for x in product((0, 1), repeat=6)]
    assert min(sum(c) for c in costs if not c[-1]) == 4
    assert min(map(sum, costs)) == 3
    # Weighted odd cycles prove the same unrestricted lower bound for (1).
    weights = [0]*len(graph)
    walks = [(tuple(c), 1) for c in combinations(range(4), 3)]
    walks += [((0, 1, 4), 2), ((2, 3, 5), 2)]
    walks += [((4, a, b, 5), 1) for a in (0, 1) for b in (2, 3)]
    lookup = {(a, b): k for k, (a, b, _) in enumerate(graph)}
    for cycle, scale in walks:
        total = 0
        for u, v in zip(cycle, cycle[1:]+cycle[:1]):
            k = lookup[min(u, v), max(u, v)]
            weights[k] += scale
            total += graph[k][2]
        assert total % 2
    assert max(weights) == 4 and sum(t for _, t in walks) == 12
    print("split K5, joining edge cap zero forces 4 vs 10/3, unrestricted total 3")


def path_transfer():
    # Brute force every private word on the same four equiprobable atoms.
    words = list(product((0, 1), repeat=4))
    count = inside = 0
    for u, w, sign in product(words, words, (1, -1)):
        a, b = sum(u), sum(w)
        c = b if sign == 1 else 4-b
        v = sum((i != j) == (sign == 1) for i, j in zip(u, w))
        old = sum((4*(i-sign*j)-(a-sign*b))**2 for i, j in zip(u, w))
        assert old == 16*v-4*(a-c)**2
        for q in range(5):
            best = min(sum((4*(i-k)-a+q)**2+(4*(sign*j-k)-sign*b+q)**2
                           for i, j, k in zip(u, w, y)) for y in words if sum(y) == q)
            assert best == 16*max(v, abs(a+c-2*q))-4*((a-q)**2+(c-q)**2)
            if min(a, c) <= q <= max(a, c):
                assert best-old == 8*(a-q)*(q-c)
                inside += 1
            count += 1
    print("two-row products", count, "private means checked,", inside, "inside copy interval")


parallel_triangle()
switched_subdivision()
split_fifth_vertex()
path_transfer()
