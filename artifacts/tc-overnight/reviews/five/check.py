"""Independent rational checks of the five-bit section of vector-closure.md."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def scale(u, t):
    return tuple(x * t for x in u)


def plus(u, v, t=1):
    return tuple(x + t * y for x, y in zip(u, v, strict=True))


def tr(A):
    return tuple(zip(*A, strict=True))


def action(A, v):
    return tuple(dot(row, v) for row in A)


def mult(A, B):
    return tuple(tuple(dot(row, col) for col in tr(B)) for row in A)


def det(A):
    (a, b), (c, d) = A
    return a * d - b * c


def inverse(A):
    (a, b), (c, d) = A
    t = Q(1, det(A))
    return ((d * t, -b * t), (-c * t, a * t))


def transition(src, dst):
    return mult(tr(dst), inverse(tr(src)))


def peak(rows):
    return max(abs(x) for row in rows for x in row)


def positive(rows):
    return all(x > 0 for row in rows for x in row)


def square(v):
    return dot(v, v)


fields = [x for x in product(range(1, 17), repeat=3)
          if sum((j - 1).bit_length() for j in x) <= 4]
assert {x for x in fields if x[0] > 2 and min(x[1:]) > 1} == {(3, 2, 2), (4, 2, 2)}
print("Field sizes at four bits or less", len(fields), "remaining cases (3,2,2) (4,2,2)")

M = (((3, 7), (2, 6)), ((7, 5), (11, 9)), ((5, 5), (11, 14)), ((5, 4), (17, 19)))
E = ((1, Q(1, 10)), (Q(1, 10), 1))
f = ((17, 23), (43, 31))
c = ((13, 37), (11, 7), (59, 17))
b = scale(plus(f[0], f[1], 2), Q(1, 200))
gamma = (17, 43)
group = (0, 1, 0)
main = tuple(product(range(3), repeat=2))
codes = tuple((i, group[i], j) for i, j in main) + ((3, 0, 3), (3, 1, 3))
X = tuple(mult(A, inverse(E)) for A in M)
assert len(set(X)) == 4 and all(positive(A) and det(A) for A in X)
table = []
for i, l, j in codes:
    u = action(E, f[l] if i == 3 else (gamma[l], 0))
    v = action(E, b if i == 3 else c[j])
    assert positive((u, v))
    table.append((X[i], u, v))
assert len(set(table)) == 11
for column in range(3):
    policy = {}
    for draw, triple in zip(table, codes, strict=True):
        assert policy.setdefault(draw[column], triple[column]) == triple[column]
    assert len(set(policy.values())) == (4, 2, 4)[column]
draws = tuple((action(A, u), action(A, v)) for A, u, v in table)
first, second = map(frozenset, tr(draws))
labels = first | second
assert (len(first), len(second), len(labels)) == (5, 10, 15)
assert min(abs(det(pair)) for pair in combinations(labels, 2)) == Q(6237, 100)
G = draws[9][0], draws[10][0]
Z = draws[9][1]
print("Sources positive, separate encoder consistent, 15 labels in general position")


def losses(U, V, W):
    result = [0, 0]
    for (i, l, j), targets in zip(codes, draws, strict=True):
        for k, word in enumerate((V[l], W[j])):
            result[k] += square(plus(action(U[i], word), targets[k], -1))
    return tuple(Q(s, 11) for s in result)


for n in (12, 24):
    eps = Q(1, n * n)
    V = tuple((x, y * eps) for x, y in f)
    W = c + ((b[0], b[1] * eps),)
    U = M[:3] + (tuple((x, y / eps) for x, y in M[3]),)
    assert losses(U, V, W) == (Q(791220, 11) * eps ** 2, 0)
    assert peak(V + W) <= 59 and max(map(peak, U)) <= 59 * n * n
    H = tuple(tuple((x - y * eps * f[l][1] / gamma[l], y) for x, y in M[i])
              for i, l in enumerate(group)) + U[3:]
    assert positive(V + W) and all(positive(A) for A in U + H)
    d1, d2 = losses(H, V, W)
    assert d1 == 0 and d2 > 0
    if n == 12:
        initial = d2
    else:
        assert 16 * d2 == initial
rows = [M[0], M[2]]
for k, pair in enumerate(draws):
    word = c[k % 3] if k < 3 or 6 <= k < 9 else c[0]
    if 3 <= k < 6 or k >= 9:
        rows.append(transition(((17, 0), word), pair))
    assert any((action(A, (17, 0)), action(A, word)) == pair for A in rows)
assert len(rows) == 7
print("Positive approximations, exact first correction and seven-row reallocation passed")


# Generate all linear maps matching at least three labels, without using
# primitive triple relations. Integer numerators avoid repeated rational solves.
scaled = {v: tuple(int(200 * t) for t in v) for v in labels}
assert all(scale(v, 200) == w for v, w in scaled.items())
lookup = {w: v for v, w in scaled.items()}
maps = set()
for x, y in combinations(lookup, 2):
    den = det((x, y))
    coeffs = [(v, det((w, y)), det((x, w))) for w, v in lookup.items()]
    for a, b0 in permutations(lookup, 2):
        matches = set()
        for v, t, s in coeffs:
            h, r0 = divmod(t * a[0] + s * b0[0], den)
            if r0:
                continue
            k, r1 = divmod(t * a[1] + s * b0[1], den)
            if not r1 and (h, k) in lookup:
                matches.add((v, lookup[h, k]))
        if len(matches) >= 3:
            maps.add(frozenset(matches))
expected = {frozenset((v, v) for v in labels)}
for i, j in permutations(range(3), 2):
    pairs = {(draws[3 * i + t][1], draws[3 * j + t][1]) for t in range(3)}
    if {i, j} == {0, 2}:
        pairs.add((draws[3 * i][0], draws[3 * j][0]))
    expected.add(frozenset(pairs))
assert maps == expected and Counter(map(len, maps)) == {15: 1, 3: 4, 4: 2}
orbits = set()
for trip in combinations(labels, 3):
    orbit = set()
    for pairs in maps:
        relation = dict(pairs)
        if all(x in relation for x in trip):
            mapped = tuple(relation[x] for x in trip)
            assert mapped == trip or set(mapped).isdisjoint(trip)
            orbit.add(frozenset(mapped))
    orbits.add(frozenset(orbit))
assert len(orbits) == 450
print("Linear maps on at least three labels", len(maps), "including identity, triple classes", len(orbits))


# Exact covers of 11 draws by admissible row masks. For forced overlaps
# of size at least three, one linear map must realize all required matches.
available = [[] for _ in draws]
occupied = {}
for mask in range(1, 1 << len(draws)):
    indices = [j for j in range(11) if mask >> j & 1]
    left, right = map(frozenset, tr(tuple(draws[j] for j in indices)))
    if len(left) <= 2 and len(right) <= 4:
        available[indices[0]].append(mask)
        occupied[mask] = left, right


@cache
def enough(i, j):
    required = tuple(max(0, len(A) + len(B) - capacity)
                     for A, B, capacity in zip(occupied[i], occupied[j], (2, 4), strict=True))
    if sum(required) < 3:
        return True
    return any(all(sum(u in A and v in B for u, v in pairs) >= low
                   for A, B, low in zip(occupied[i], occupied[j], required, strict=True))
               for pairs in maps)


def covers(unassigned, room):
    if not unassigned:
        yield ()
    elif room:
        for block in available[(unassigned & -unassigned).bit_length() - 1]:
            if block & unassigned == block:
                for tail in covers(unassigned ^ block, room - 1):
                    yield (block,) + tail


cases = tuple(covers(2047, 4))
passing = [case for case in cases if all(enough(i, j) for i, j in combinations(case, 2))]
assert len(cases) == 4567 and passing == [(7, 56, 448, 1536)]
print("Admissible partitions", len(cases), "surviving row masks", passing)

side = []
for src, dst, ext in product(permutations(c, 2), permutations(c, 2), permutations(G)):
    coeff = action(inverse(tr(ext)), Z)
    assert set(coeff) == {Q(1, 200), Q(1, 100)}
    y1 = action(transition(src, dst), (43, 0))[1] * coeff[1]
    y2 = action(transition(dst, src), (17, 0))[1] * coeff[0]
    side.append(max(abs(y1), abs(y2)))
assert len(side) == 72 and max(side) <= Q(43 * 37**2, 100 * 226) < min(v[1] for v in c)
print("Two-shared-slot cases", len(side), "largest limiting absolute second coordinate", max(side))


# Direct dual certificate for the first-order lower bound. Act on all
# coordinates of the linearized parameters, including both free anchor shifts.
e, ey = (1, 0), (0, 1)
S = []
for l in (0, 1):
    rows_l = [row for i in range(3) if group[i] == l for row in M[i]]
    S.append(mult(tr(rows_l), rows_l))
direction = tuple(action(inverse(A), ey) for A in S)
assert tuple(v[1] for v in direction) == (Q(3, 70), Q(85, 32))
r = Q(43, 17)
coef = (-r, 1)
q = (1, -Q(1561, 1707))
kappa = sum(dot(q, v)**2 for v in c)
assert action(tr(c), tuple(dot(q, v) for v in c)) == (kappa, 0)
weight = tuple(scale(action(M[i], direction[group[i]]), coef[group[i]]) for i in range(3))
alpha = tuple(scale(weight[i], Q(1, 3)) for i, j in main)
beta = tuple(scale(weight[i], -gamma[group[i]] * dot(q, c[j]) / kappa) for i, j in main)
for k in range(22):
    basis = [int(m == k) for m in range(22)]
    z = (basis[:2], basis[2:4])
    K = tuple((basis[m:m+2], basis[m+2:m+4]) for m in (4, 8, 12))
    y = tuple(basis[m:m+2] for m in (16, 18, 20))
    value = 0
    for (i, j), a, d in zip(main, alpha, beta, strict=True):
        l = group[i]
        value += dot(a, action(M[i], plus(z[l], action(K[i], e), gamma[l])))
        value += dot(d, action(M[i], plus(y[j], action(K[i], c[j]))))
    assert value == z[1][1] - r * z[0][1]
a2, b2 = (11 * sum(map(square, vec)) for vec in (alpha, beta))
assert (a2, b2) == (Q(10433797, 971040), Q(2440803453, 104195840))
R, reverse = (Q(37, 2) * peak([plus(v, u, -r)]) for u, v in permutations(G))
assert R == Q(162393, 17) < reverse
assert R**2 / a2 == Q(8055290406240, 948527)
assert R**2 / b2 == Q(83266641897035520, 21375521149)
assert R**2 / (a2 + b2) == Q(149879955414663936, 56124610841)
print("Dual identity on 22 basis inputs, squared constants", a2, b2, "cap prices", R, reverse)


# Recover local factors from the dual coefficients, then evaluate all
# eleven draws. Enforce the finite second budget including the cutoff.
def trial(root, s, t):
    A = root**2
    L = A - root
    D = ((1, Q(L, 37)), (-1, Q(L, 37)))
    V = []
    U = []
    for i, l in enumerate(group):
        p = scale(action(inverse(M[i]), alpha[3 * i]), 11 * s / a2)
        u = scale(action(inverse(M[i]), beta[3 * i]), 11 * t / (b2 * dot(q, c[0])))
        B = tuple(plus(row, q, val / L**2) for row, val in zip((e, ey), u, strict=True))
        U.append(mult(M[i], mult(B, inverse(D))))
        v = action(mult(D, inverse(B)), plus((gamma[l], 0), p, Q(1, L**2)))
        if i < 2:
            V.append(v)
        else:
            assert v == V[0]
    U.append(transition(V, G))
    W = tuple(action(D, v) for v in c) + (action(inverse(U[3]), Z),)
    assert W[3] == scale(plus(V[0], V[1], 2), Q(1, 200))
    assert max(peak(V), peak(W), *map(peak, U)) <= A
    d1, d2 = losses(U, V, W)
    assert (L**4 * a2 * d1, L**4 * b2 * d2) == (s**2, t**2)
    return d1, d2


for root in (64, 256, 1024):
    A, L = root**2, root**2 - root
    for ratio in (0, Q(1, 3), Q(4, 5), 1, Q(4, 3)):
        tau = (R * ratio)**2 / b2
        t = min(R, R * ratio * Q(L, A)**2)
        d1, d2 = trial(root, R - t, t)
        assert A**4 * d2 <= tau
        assert (A**4 * d2 == tau) == (ratio <= 1)
        assert (d1 == 0) == (ratio > 1)
    t = R * b2 / (a2 + b2)
    assert sum(trial(root, R - t, t)) * L**4 == R**2 / (a2 + b2)
print("Exact constructions at three caps passed 15 budget checks and 3 sum checks")
