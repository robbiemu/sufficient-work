"""Small deterministic rational tests for the C4 finite-book extension."""
from fractions import Fraction as F
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def dot(x, y):
    return sum(i*j for i, j in zip(x, y, strict=True))


def mv(M, y):
    return tuple(dot(row, y) for row in M)


def det(M):
    if not M:
        return 1
    return sum((-1)**j * m * det([r[:j] + r[j+1:] for r in M[1:]])
               for j, m in enumerate(M[0]))


def push(v, w):
    """Rank-one change sending v to w. The zero pair uses the identity."""
    assert any(v) == any(w)
    u = v if dot(v, w) else tuple(x+y for x, y in zip(v, w))
    den = dot(v, u) if any(v) else 1
    assert not any(v) or dot(u, w)
    return tuple(tuple((i == j) + F((w[i]-v[i])*u[j], den) for j in range(len(v)))
                 for i in range(len(v)))


def orbit():
    count = 0
    for k in (1, 2, 3):
        reps = {}
        for x, y in product(product((-1, 0, 1), repeat=k), repeat=2):
            a, b = reps.setdefault((dot(x, y), any(x), any(y)), (x, y))
            M = tuple(zip(*push(a, x)))
            N = push(mv(M, y), b)
            G = tuple(zip(*(mv(N, col) for col in zip(*M))))
            assert det(G) and mv(G, y) == b and mv(zip(*G), a) == x
            count += 1
    print("Invertible maps from orbit representatives verified", count)


# Every midpoint can independently break in either direction.
BOOKS = ((0,), (-2,), (-2, 1), (-1, 1), (1, 2), (-2, -1, 1),
         (-1, 0, 1), (-2, 0, 1))
RULES = [(A, mask) for A in BOOKS for mask in range(1 << (len(A)-1))]


@cache
def nearest(rule, x):
    A, mask = rule
    costs = [abs(x-a) for a in A]
    i = costs.index(min(costs))
    return A[i+1] if i+1 < len(A) and costs[i+1] == costs[i] and mask & (1 << i) else A[i]


@cache
def sums(U, V, k):
    return {sum(z) for z in product({u*v for u in U for v in V}, repeat=k)}


def zero_fixture():
    A = (-2, 1)
    G = ((1, -1), (0, 1))
    x, y = (1, -1), (1, 1)
    assert det(G) and mv(G, y) == (0, 1) and mv(zip(*G), (1, 0)) == x
    for mask in (0, 1):
        def rounded(v):
            return tuple(nearest((A, mask), s) for s in v)
        z = rounded((0, 0))
        assert dot(z, z)**2 == 4
        assert dot(rounded(x), rounded(y))**2 == min(s*s for s in sums(A, A, 2)) == 1
    print("Missing-zero objection reproduced with losses 4 and 1")


def lattice():
    # Enumerate transformed real pairs x=i/4, y=j/4 directly. Retain a subset
    # with half-integral products. No pivot repair or basis search is used.
    grid = range(-40, 41)
    pts = [(i, j, i*j//8, (i != 0) + 2*(j != 0)) for i, j in product(grid, repeat=2)
           if i*j % 8 == 0 and abs(i*j) <= 160]
    table = {r: {i: nearest(r, F(i, 4)) for i in grid} for r in RULES}
    total, gaps, seen = 0, 0, {}
    for L, R in product(RULES, repeat=2):
        A, B = L[0], R[0]
        # h = twice the real product, w = decoded output, g = nonzero flags
        atoms = {(p, table[L][i]*table[R][j], f) for i, j, p, f in pts}
        states = {(0, 0, 0)}
        for k in (1, 2, 3):
            states = {(p+h, z+w, f|g) for p, z, f in states for h, w, g in atoms
                      if k < 3 or abs(p+h) <= 3}
            best = {}
            for p, z, f in states:
                if abs(p) <= 3:
                    d = (p-2*z)**2
                    best[p, f] = min(best.get((p, f), d), d)
            expect = {}
            for f in range(4):
                U = A if f & 1 else (nearest(L, 0),)
                V = B if f & 2 else (nearest(R, 0),)
                for p in range(-3, 4):
                    if (p and f != 3) or (not p and k == 1 and f == 3):
                        continue
                    d = min((p-2*z)**2 for z in sums(U, V, k))
                    expect[p, f] = d
                    gaps += d > min((p-2*z)**2 for z in sums(A, B, k))
            assert best == expect == seen.setdefault((A, B, k), expect), (L, R, k, best, expect)
            total += len(expect)
    print("Exact grid minima matched all orbit lower bounds", total)
    print("Strict gaps against ordinary alphabet among those checks", gaps)


@cache
def mids(A):
    return tuple(F(u+v, 2) for u, v in zip(A, A[1:]))


def sampled(L, R, a, b):
    cuts = {m/a for m in mids(L[0]) if a and m/a > 0}
    cuts |= {b/m for m in mids(R[0]) if m and b/m > 0}
    nodes = [F(0), *sorted(cuts)]
    samples = cuts | {(h+l)/2 for l, h in zip(nodes, nodes[1:])} | {nodes[-1]+1}
    return {(nearest(L, a*t), nearest(R, b/t)) for t in samples}


@cache
def cells(rule, sign):
    """Allowed open/closed magnitudes on one ray for each rounded value."""
    if not sign:
        return [(nearest(rule, 0), 0, None, False, False)]
    A = sorted(sign*x for x in rule[0])
    bounds = (0, *mids(tuple(A)), None)
    result = []
    for u, l, h in zip(A, bounds, bounds[1:]):
        if h is not None and h <= 0:
            continue
        left = l > 0 and nearest(rule, sign*l) == sign*u
        right = h is not None and nearest(rule, sign*h) == sign*u
        result.append((sign*u, max(0, l), h, left, right))
    return result


def by_product(L, R, a, b):
    p = abs(a*b)
    pairs = set()
    for (u, l, h, i, j), (v, m, n, s, t) in product(
            cells(L, (a > 0)-(a < 0)), cells(R, (b > 0)-(b < 0))):
        # With a zero factor the other ray is free. Otherwise magnitudes
        # can be chosen iff their product interval contains |ab|.
        if not p or ((p > l*m or (p == l*m and i and s)) and
                     (h is None or n is None or p < h*n or (p == h*n and j and t))):
            pairs.add((u, v))
    return pairs


def diagonal():
    n = 0
    entries = tuple(F(x, 2) for x in (-4, -3, -1, 0, 1, 3, 4))
    for case in product(RULES, RULES, entries, entries):
        assert sampled(*case) == by_product(*case), case
        n += 1
    print("Diagonal code-pair sets matched independent magnitude products", n)
    # Constant zero tie on one coordinate changes the diagonal optimum.
    losses = []
    for mask in (0, 1):
        sets = [sampled(((-1, 1), mask), ((1,), 0), F(i), F(j))
                for i, j in ((0, 1), (1, 2))]
        losses.append(min((2-sum(u*v for u, v in z))**2 for z in product(*sets)))
    assert losses == [4, 0]
    print("Diagonal losses for low and high ties at zero", losses)


if __name__ == "__main__":
    orbit()
    zero_fixture()
    lattice()
    diagonal()
