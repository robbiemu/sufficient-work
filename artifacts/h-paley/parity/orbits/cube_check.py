"""Physical row check for the modular boundary case. Python 3.11."""
from collections import Counter
from itertools import combinations, permutations, product

q = 659
points = (1, 16, 241, 321)
squares = {i*i % q for i in range(1, q)}


def require(ok):
    if not ok:
        raise ValueError("failed check")


def ratio(x, y):
    return x*pow(y, -1, q) % q


def invariant(x):
    return ratio((x*x-x+1)**3, x*x*(1-x)**2)


def deck(a, b):
    return tuple(sorted(invariant(x) for x in
                        (a, b, ratio(b, a), ratio(1-b, 1-a), ratio(a*(1-b), b*(1-a)))))


def row(a):
    return (1 << q) + sum(1 << ((v+a) % q) for v in squares)


def moment(labels):
    v = 0
    for a in labels:
        v ^= row(a)
    return 2*v.bit_count() - q-1 if len(labels) % 2 else q+1 - 2*v.bit_count()


def key(a, b):
    marks = (0, 1, a, b)
    return (moment(marks),) + tuple(moment(tuple(x for x in marks if x != y)) for y in marks)


require(all((b-a) % q in squares for a, b in combinations((0,)+points, 2)))
require(len({ratio(i, j) for i, j in permutations(points, 2)}) == 12)
edges = {}
for triple in combinations(points, 3):
    orbit = set()
    for i, j, k in permutations(triple):
        orbit.add((ratio(j, i), ratio(k, i)))
        orbit.add((ratio(i, j), ratio(i, k)))
    require(len(orbit) == 12 and len({deck(*edge) for edge in orbit}) == 1)
    edges.update({edge: triple for edge in orbit})
require(len(edges) == 48 and len({deck(*edge) for edge in edges}) == 4)
for side in range(2):
    for x in {e[side] for e in edges}:
        fiber = {e[1-side]: t for e, t in edges.items() if e[side] == x}
        require(sorted(Counter(fiber.values()).values()) == [2, 2])
        require(all(ratio(x, y) != y and fiber[ratio(x, y)] == t for y, t in fiber.items()))
keys = Counter(key(*e) for e in edges)
residues = {tuple(x % 32 for x in k) for k in keys}
require(residues == {(12, 20, 20, 20, 20)} and len(keys) > 1)
print("edges, exact keys, mod 32", len(edges), len(keys), residues)
print("T_0ij", [moment((0, a, b)) for a, b in combinations(points, 2)])
print("T_ijk", [moment(t) for t in combinations(points, 3)])
print("Q_0ijk", [moment((0,)+t) for t in combinations(points, 3)])
print("decks", sorted({deck(*e) for e in edges}))

# Even the normalized five-row lists are distinct and agree at this precision.
lists = set()
for a, b, c, d in permutations(points):
    lists.add((0, 1, ratio(b, a), ratio(c, a), ratio(d, a)))
    lists.add((0, 1, ratio(a, b), ratio(a, c), ratio(a, d)))
require(len(lists) == 48 and len({p[:4] for p in lists}) == 48)
profiles = {tuple(moment(s) for n in (3, 4, 5) for s in combinations(p, n)) for p in lists}
require(len({tuple(a % 32 for a in p) for p in profiles}) == 1)
print("five-row lists, exact moment vectors, last two moments", len(lists), len(profiles),
      {p[-2:] for p in profiles})
