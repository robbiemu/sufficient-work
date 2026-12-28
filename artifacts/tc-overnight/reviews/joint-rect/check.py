"""Independent rational checks for the rectangular shared decoder. Run from the project root."""
from fractions import Fraction as Q
from itertools import combinations, product

delta = Q(1, 100)
g, c, z = (1, 1, 1), (-1, 0, 1), (1, 2, 3)
one, two = (1, 0), (0, 1)
N = (one, two, (1, 1))
P = ((1, 1), (2, 3))
low = ((3, 0), (3, 0), (20 - 2*delta, delta))


def act(U, v):
    # Matrices are tuples of columns.
    return tuple(a*v[0] + b*v[1] for a, b in zip(*U))


def mat(U, W):
    return tuple(act(U, v) for v in W)


def diff2(x, y):
    return sum(((a-b)**2 for a, b in zip(x, y, strict=True)), Q(0))


def cross(x, y):
    a, b, c0 = x
    d, e, f = y
    return b*f-c0*e, c0*d-a*f, a*e-b*d


def direction(x):
    a = next(t for t in x if t)
    return tuple(Q(t, a) for t in x)


def normal(cols):
    return direction(next(n for u, v in combinations(cols, 2) if any(n := cross(u, v))))


def positive(U, v, W, k):
    E = ((1, k), (k, 1))
    T = ((1/(1-k*k), -k/(1-k*k)), (-k/(1-k*k), 1/(1-k*k)))
    X, y, Z = mat(U, T), act(E, v), mat(E, W)
    assert min(min(t) for t in (*X, y, *Z)) > 0
    assert (act(X, y), mat(X, Z)) == (act(U, v), mat(U, W))
    return X, y, Z


def source(p, eps):
    targets = []
    costs = [[Q(0), Q(0)] for _ in range(3)]
    maps = [[{}, {}, {}] for _ in costs]
    for i, j in product(range(p), range(2)):
        H = ((1, 1, 2 + Q(i, p)), (1, 2, 1))
        f, a = P[j], j+1
        if i:
            U, v, W = H, f, N
            F, S = (2 + 3*j, 3 + 5*j, (2 + Q(i, p))*a + 1 + 2*j), (*H, act(H, (1, 1)))
            path, cut = (H, f, N), (H, f, N)
            upgrade = (mat(H, P), (one, two)[j], ((3, -1), (-2, 1), (1, 0)))
        else:
            U, v, W = (g, z), (a, 0), low
            F, S = (a, a, a), ((3,)*3, (3,)*3, tuple(20 + delta*t for t in c))
            path = ((g, tuple(eps*t for t in z)), f, (*low[:2], (low[2][0], delta/eps)))
            cut = ((g, (0,)*3), f, (*low[:2], (20, 0)))
            upgrade = (U, v, W)
        inputs = positive(U, v, W, Q(1, 10))
        assert all(Q(1, 10) <= t <= 20 for col in (*inputs[0], inputs[1], *inputs[2]) for t in col)
        assert (act(U, v), mat(U, W)) == (F, S)
        targets.append((F, S))
        for rules, loss, books in zip(maps, costs, (positive(*path, eps/10), cut, upgrade)):
            for rule, key, value in zip(rules, inputs, books):
                assert rule.setdefault(key, value) == value
            X, y, Z = books
            loss[0] += diff2(F, act(X, y))/(2*p)
            loss[1] += sum(diff2(a0, b) for a0, b in zip(S, mat(X, Z)))/(2*p)
    assert len({F for F, S in targets}) == 2*p
    assert len({direction(F) for F, S in targets}) == 2*p-1
    assert len({normal(S) for F, S in targets}) == p
    assert len({normal(tuple(zip(*S))) for F, S in targets}) == 2
    assert [[len(set(r.values())) for r in rules] for rules in maps] == [[p,2,2],[p,2,2],[p,3,2]]
    assert costs == [[70*eps**2/p, 0], [0, 2*delta**2/p], [0, 0]]
    return targets


def det(a, b, c0, d, e, f, x, y, z0):
    return a*(e*z0-f*y) - b*(d*z0-f*x) + c0*(d*y-e*x)


def box(entries, vary_u=False):
    # All entries in the four-draw example are multiples of 1/200.
    t = [200*x for x in entries]
    assert all(int(x) == x for x in t)
    sides = [(int(x)-5, int(x)+5+200*(vary_u and k == 6)) for k, x in enumerate(t)]
    ds = [det(*corner) for corner in product(*sides)]
    return Q(min(ds), 200**3), Q(max(ds), 200**3)


def rank_test(rows):
    """Forbid sharing by any nominal minor or a minor with fixed sign on its whole box."""
    exact = False
    for block in combinations(rows, 3):
        for cols in combinations(range(len(rows[0])), 3):
            entries = tuple(row[k] for row in block for k in cols)
            if det(*entries):
                exact = True
                lo, hi = box(entries)
                if lo*hi > 0:
                    return True, True
    return exact, False


def exhaustive(targets):
    F, S = zip(*targets)
    pairs = list(combinations(range(4), 2))
    assert all(max(abs(a-b) for a, b in zip(F[i], F[j])) > Q(1, 20) for i, j in pairs)
    tests = {}
    for i, j in pairs:
        panels = [(F[i], *S[i], F[j], *S[j]), tuple(zip(*S[i]))+tuple(zip(*S[j])),
                  tuple(zip(F[i], *S[i]))+tuple(zip(F[j], *S[j]))]
        tests[i, j] = tuple(zip(*(rank_test(panel) for panel in panels)))

    # All partitions of the four draws, up to renaming the words of one book.
    parts = [x for x in product(range(4), repeat=4)
             if x[0] == 0 and all(x[k] <= max(x[:k])+1 for k in range(1, 4))]
    assert len(parts) == 15
    for near, capacity in ((True, 8), (False, 12)):
        survivors = []
        for u, v, w in product(parts, repeat=3):
            shape = tuple(len(set(x)) for x in (u, v, w))
            r, h, q = shape
            if r*h*q > capacity or len(set(zip(u, v))) < 4:
                continue
            independent, dependent = set(), set()
            for i, j in pairs:
                bad_u, bad_w, bad_vw = tests[i, j][near]
                same_u, same_w = u[i] == u[j], w[i] == w[j]
                if (same_u and bad_u) or (same_w and (bad_w or (v[i] == v[j] and bad_vw))):
                    break
                # Exact W and S fix U by right inversion. Exact S also makes U injective.
                if same_u or (not near and same_w and S[i] == S[j]):
                    key = frozenset((v[i], v[j]))
                    if direction(F[i]) != direction(F[j]):
                        independent.add(key)
                    elif not near:
                        dependent.add(key)
            else:
                if not near and independent & dependent:
                    continue
                survivors.append((r*h*q, shape))
                if near:
                    # For exact first outputs, a parallel pair using a forced basis
                    # incurs at least the projection residual in every second column.
                    rows = {i for i, j in pairs if u[i] == u[j] and
                            frozenset((v[i], v[j])) in independent and direction(F[i]) == direction(F[j])}
                    cost = sum(Q(sum(t*t for t in cross(F[k], s)), sum(t*t for t in F[k]))
                               for k in range(4) if any(u[k] == u[i] for i in rows) for s in S[k])/4
                    assert cost == Q(1, 10000)
        assert min(survivors)[0] == capacity
        assert len(survivors) == (2 if near else 4)
        assert {shape for _, shape in survivors} == {(2, 2 if near else 3, 2)}
        print("near" if near else "exact", "minimum capacity", capacity, "surviving partitions",
              len(survivors), "splits", sorted({x for _, x in survivors}))


def zero_first_boundary():
    # Outside the rank assumptions, the two-bit alignment need not hold.
    e1, e2, e3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    A, B = (e1, e2), (e2, e3)
    W, Z = tuple(zip(*A)), tuple(zip(*B))
    S0, S1 = mat(A, W), mat(B, Z)
    assert S0 == (e1, e2, (0,)*3) and S1 == ((0,)*3, e2, e3)
    assert normal(S0) != normal(S1)  # S0, S1 are symmetric, so both spaces differ.
    assert act(A, (0, 0)) == (0,)*3 and act(B, one) == e2
    for eps in (Q(1), Q(1, 101)):
        U = tuple(tuple(eps*t for t in col) for col in A)
        Y = tuple(tuple(t/eps for t in col) for col in W)
        assert mat(U, Y) == S0 and diff2(act(U, one), (0,)*3)/2 == eps**2/2
    print("two-bit zero-first boundary OK")


if __name__ == "__main__":
    for j, m in enumerate(((1,1,2,1,2,3,3,3,20), (2,1,1,3,1,2,5,1,1), (1,1,1,1,2,1,2,1,1))):
        lo, hi = box(m, j == 2)
        assert lo*hi > 0
        print("M" + str(j+1), "determinant interval", lo, hi)
    for p in (2, 4, 8, 32, 128):
        for eps in (Q(1), Q(1, 101)):
            draws = source(p, eps)
        print("p", p, "draws", len(draws), "cut", 2*delta**2/p, "local constructions OK")
        if p == 2:
            exhaustive(draws)
    zero_first_boundary()
