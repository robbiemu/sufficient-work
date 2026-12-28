"""Independent finite checks of closedness.md. Run from the repository root."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
from pathlib import Path


def bits(mask):
    while mask:
        yield mask & -mask
        mask &= mask - 1


def marked(r, cols):
    """Look for the interior path between neighbors of each candidate edge."""
    adj = {1 << i: 0 for i in range(r + len(cols))}
    rows = (1 << r) - 1
    for j, neighbors in enumerate(cols):
        col = 1 << (r + j)
        adj[col] = neighbors
        for row in bits(neighbors):
            adj[row] |= col

    def reach(start, allowed):
        seen = work = start & allowed
        while work:
            v = work & -work
            work ^= v
            new = adj[v] & allowed & ~seen
            seen |= new
            work |= new
        return seen

    high = sum(v for v in adj if adj[v].bit_count() >= 3)
    for u in bits(rows):
        component = reach(u, -1)
        if all(adj[i] == component & ~rows for i in bits(component & rows)):
            continue
        for v in bits(adj[u]):
            if reach(adj[u], high & ~(u | v)) & adj[v]:
                return True
    return False


def pattern(r, cols):
    """A row order has nested eligible sets. Keep at most r-1 full columns."""
    full = (1 << r) - 1
    retained = [c for c in cols if c != full] + [full] * min(r - 1, cols.count(full))

    @cache
    def visit(t):
        if not t:
            return True
        needed = r + 1 - t.bit_count()
        return (sum(c & t == t for c in retained) >= needed
                and any(visit(t ^ i) for i in bits(t)))

    return visit(full)


def rank(matrix):
    """Fraction-free row elimination."""
    a = [list(row) for row in matrix]
    h = 0
    for col in range(len(a[0]) if a else 0):
        pivot = next((i for i in range(h, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[h], a[pivot] = a[pivot], a[h]
        for i in range(h + 1, len(a)):
            if a[i][col]:
                a[i] = [a[h][col]*x - a[i][col]*y for x, y in zip(a[i], a[h])]
        h += 1
    return h


@cache
def binary_rank(t, vectors):
    return rank([[int(bool(i & v)) for i in bits(t)] for v in vectors])


@cache
def null_support(t, vectors):
    # A dependence with all coordinates nonzero exists exactly when dropping
    # any one coordinate leaves rank unchanged. Work over the reals.
    d = binary_rank(t, vectors)
    return all(binary_rank(t ^ i, vectors) == d for i in bits(t))


def binary_failures():
    """All 3x5 binary partial tables, up to column permutations."""
    choices = [(m, v) for m in range(8) for v in range(8) if v & ~m == 0]
    bad = set()
    n = 0
    for table in combinations_with_replacement(choices, 5):
        n += 1
        if binary_rank(7, frozenset(v for m, v in table if m == 7)) == 3:
            continue
        for t in range(1, 8):
            vs = frozenset(v & t for m, v in table if m & t == t)
            if null_support(t, vs):
                break
        else:
            bad.add(tuple(m for m, _ in table))
    print(f"3x5 binary partial tables up to column permutation = {n}")
    return bad


def four_failure(cols):
    # Test every supported placement of a permutation matrix. For such a
    # table a row subset t can carry a null vector exactly when no column
    # covering t has its one in t. An all-full permutation has rank four.
    if 0 in cols or cols[0] == 15:
        return False
    for ones in permutations((1, 2, 4, 8)):
        pairs = list(zip(cols, ones))
        if all(m & u for m, u in pairs) and all(
                any(m & t == t and u & t for m, u in pairs) for t in range(1, 16)):
            return True
    return False


def supports():
    binary = binary_failures()
    for r, c in [(3, 5), (4, 4)]:
        total = two = near = 0
        for cols in combinations_with_replacement(range(1 << r), c):
            count = factorial(c) // prod(factorial(n) for n in Counter(cols).values())
            path = marked(r, cols)
            test = pattern(r, cols)
            if r == 3:
                assert test == path == (cols in binary)
            else:
                assert test == four_failure(cols)
            total += count
            two += count * path
            near += count * test
        assert total == 2**(r*c)
        assert two == (14175 if r == 3 else 37692)
        extra = "" if r == 3 else f", width 3 failures = {near}"
        print(f"{r}x{c} labelled supports = {total}, width 2 failures = {two}{extra}")
    # K3,3 with one extra column leaf. The top-left 2x2 has twin pairs.
    cols = (7, 7, 7, 4)
    rows = [sum(1 << j for j, m in enumerate(cols) if m & i) for i in (1, 2, 4)]
    assert rows[0] == rows[1] and cols[0] == cols[1]
    assert rows[2] & ~rows[0] == 8 and marked(3, cols)
    assert not marked(2, (3, 3, 1))  # A four-edge chain returns to its root.
    assert not marked(3, (7, 7, 7))  # Complete component.


def seven_draws():
    note = Path("artifacts/tc-overnight/shared/theory/partial/closedness.md").read_text()
    table = [line.split()[1::2] for line in note.splitlines() if line.startswith(("| 1 |", "| 2 |"))]
    assert len(table) == 7 and sum(int(row[0]) for row in table) == 10
    assert [len({row[i] for row in table}) for i in (1, 2, 3)] == [5, 3, 4]
    adj, costs = {}, {}
    for mass, i, j, k, x, y in table:
        adj.setdefault(i, set()).update((j, k))
        for task, col, target in [(1, j, x), (2, k, y)]:
            key = (task, i, col)
            old, w = costs.get(key, (int(target), 0))
            assert old == int(target)
            costs[key] = (old, w + Q(int(mass), 10))
    assert all(len(a & b) < 2 for a, b in combinations(adj.values(), 2))
    bonds = [(1, '0', '1'), (1, '2', '1'), (1, '2', '3'), (1, '4', '3'), (2, '4', '5')]
    assert [costs[e] for e in bonds] == [(0, Q(w, 10)) for w in (2, 1, 1, 1, 2)]
    assert costs[2, '0', '5'] == (1, Q(1, 5))
    for v in '1234':
        assert any(v in e[1:] and t == 1 and w >= Q(1, 10) for e, (t, w) in costs.items())
    a, b = 1 / costs[bonds[0]][1], sum(1 / costs[e][1] for e in bonds[1:4])
    assert (a, b) == (5, 30)
    last_lo, last_hi = 0, 1
    for d in (5, 17, 101, 100001):
        s, c = Q(2*d, d*d+1), Q(d*d-1, d*d+1)
        u, v = s*(3-4*s*s), c*(1-4*s*s)  # u = A^-2
        assert 0 < u < 1 and v > 0
        for exact in (True, False):
            z = {'0': (1, 0), '1': (0, 1), '5': (u, v)}
            middle = [(-c, s), (-2*s*c, 2*s*s-1), (v, -u)] if exact else [(-1, 0), (0, -1), (1, 0)]
            z.update(zip('234', middle))
            z.update({leaf: z[ix] for leaf, ix in zip('sgtf', '1234')})
            assert all(x*x + y*y == 1 for x, y in z.values())
            z['h'] = z['j'] = (0, 0)
            loss = [0, 0]
            for (task, i, j), (target, weight) in costs.items():
                dot = sum(x*y for x, y in zip(z[i], z[j]))
                pred = dot * u**(int(i in '1234') + int(j in '1234') - 1)
                loss[task-1] += weight * (target-pred)**2
            if exact:
                assert loss == [Q(3, 10)*s*s*u*u, 0]
                upper = loss[0] / u**4
            else:
                assert loss == [0, u*u/5]
        q = 1 - 2*s*u  # q <= 1 - sqrt(10 F(A)) from the upper bound
        assert q > 0
        lower = q**4 / (b + a*u*u*q*q)
        assert last_lo < lower < Q(1, 30) < upper < last_hi
        last_lo, last_hi = lower, upper
    assert last_hi - last_lo < Q(1, 10**8)
    print("Seven draws, two budgets, four exact rational checks, final scaled gap < 1e-8")


def lifts():
    for k in (1, 2):
        for h in (1, 2, 5):
            def lift(old):
                cross = [[1 + int(i == j) for j in range(h)] + [1]*(k+1) for i in range(h)]
                return cross + [[1]*h + [x + Q(h, h+1) for x in row] for row in old]

            for t in (-2, 0, 3):
                old = [[0, 1], [1, t]] if k == 1 else [[1, t, 2*t], [0, 1, -t], [0, 0, 1]]
                assert rank(lift(old)) == k+h+1
            for n in (3, 19):
                if k == 1:
                    old = [[Q(1, n), 1], [1, n]]
                    seen = [(0, 0), (0, 1), (1, 0)]
                else:
                    old = [[1, -n, 0], [0, 1, -n], [Q(-1, n*n), 0, 1]]
                    seen = [(i, j) for i in range(3) for j in range(i+1)]
                lifted = lift(old)
                assert rank(lifted) == k+h
                assert all(lifted[h+i][h+j] > 0 for i, j in seen)
    print("Positive lifts, base widths 1 and 2, h in {1, 2, 5}, exact ranks agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    supports()
    seven_draws()
    lifts()
