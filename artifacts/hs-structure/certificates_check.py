"""Exact tiny certificate, regular embedding and reflection checks. Python >= 3.10.

Run python3 -B artifacts/hs-structure/certificates_check.py with assertions.
All indices start at zero.
"""

from functools import cache
from itertools import combinations, product
from math import isqrt

from algebra_check import apply, check_table, dot, tensor, walsh


def tables(n, rows=()):
    if len(rows) == n:
        yield rows
    else:
        for x in product([1, -1], repeat=n):
            if all(dot(x, y) == 0 for y in rows):
                yield from tables(n, rows + (x,))


def encode(a):
    n = len(a)
    return sum((x < 0) << (i*n+j) for i, row in enumerate(a)
               for j, x in enumerate(row))


def minimum(a, alternatives):
    # Discard a change when a previously kept support is contained in it.
    target = list(map(sum, a))
    base = encode(a)
    changes = sorted({base ^ encode(b) for b in alternatives
                      if list(map(sum, b)) != target}, key=int.bit_count)
    edges = []
    for diff in changes:
        if all(e & diff != e for e in edges):
            edges.append(diff)
    assert min(map(int.bit_count, edges)) >= len(a)
    universe = range(len(a)**2)
    for k in range(1, len(a)**2 + 1):
        count = sum(all(e & mask for e in edges)
                    for support in combinations(universe, k)
                    for mask in [sum(1 << i for i in support)])
        if count:
            return k, count
    raise AssertionError("missing certificate")


def ordered(a):
    n = len(a)
    moves = set()
    for i, row in enumerate(a):
        for k in range(1, n+1):
            for cols in combinations(range(n), k):
                orient = [r[cols[0]]*row[cols[0]] for r in a]
                group = sum(1 << j for j, r in enumerate(a)
                            if all(orient[j]*r[p] == row[p] for p in cols))
                correct = sum(1 << j for j, r in enumerate(a)
                              if orient[j]*sum(r) == sum(row))
                moves.add((group, group & ~correct, k))

    @cache
    def solve(live):
        if all(sum(r) == 0 or not (live >> j & 1) for j, r in enumerate(a)):
            return 0
        return min((group & live).bit_count()*cost + solve(live & ~group)
                   for group, invalid, cost in moves if group & live and not invalid & live)

    return solve((1 << n) - 1)


def regular(a):
    # The structural review, section 2. Add the Walsh pair first if necessary.
    if isqrt(len(a))**2 != len(a):
        a = tensor(a, walsh(2))
    n = len(a)
    c = [[1]]
    while len(c) < n:
        c = tensor(c, [[1 - 2*(i == j) for j in range(4)] for i in range(4)])
    positions = list(product([0, 1], range(n), [1, -1]))
    b = [[c[i][j] if s == t else x*y*(a[i][j] if s == 0 else a[j][i])
          for t, j, y in positions] for s, i, x in positions]
    check_table(b)
    assert b == [list(r) for r in zip(*b)]
    assert len({r[i] for i, r in enumerate(b)}) == 1
    assert {sum(r) for r in b} == {2*isqrt(n)}
    assert [sum(r[2*n::2]) for r in b[:2*n:2]] == list(map(sum, a))


def tiny():
    count = 0
    for n in [1, 2, 4]:
        family = list(tables(n))
        for a in family:
            regular(a)
            count += 1
        cases = {}
        for signs in product([1, -1], repeat=n):
            a = [[x*y for x, y in zip(row, signs)] for row in walsh(n)]
            k = sum(sum(row) != 0 for row in a)
            if k not in cases:
                hits = minimum(a, family)
                assert hits[0] == n+k-1
                cases[k] = hits
                axis = {tuple(x*y for x in row) for row in a for y in (1, -1)}
                signed = [b for b in family if set(b) <= axis]
                assert minimum(a, signed)[0] == ordered(a)
        print("order", n, "by nonzero sums, minimum size and count", cases)
        if n == 4:
            assert cases[4] == (7, 28)
    assert count == 778
    print("regular lifts", count)


def reflected():
    f = walsh(16)

    def signs(S):
        return [1 - 2*(i in S) for i in range(16)]

    def vector(S, T):
        return [int(i in S) - int(i in T) for i in range(16)]

    sigma = signs({0, 3, 4, 6, 9, 11, 12, 13, 15})
    tau = signs({5, 7, 8, 9, 10, 12, 15})
    w = vector({1, 5}, {2, 15})
    p, u = vector({1}, {4}), vector({4}, {11})
    g, z = apply(f, sigma), apply(f, tau)
    assert dot(w, g) == 16
    y = [a-8*b for a, b in zip(g, w)]
    v = [a-8*b for a, b in zip(apply(f, w), p)]
    b = [[x-4*w[i]*p[j]+2*u[i]*v[j] for j, x in enumerate(r)]
         for i, r in enumerate(f)]
    alt = [r[:] for r in f]
    for r in alt:
        r[2], r[3] = r[3], r[2]
        r[8], r[9] = r[9], r[8]
    alt[2], alt[11] = alt[11], alt[2]
    check_table(alt)
    assert (encode(alt) ^ encode(f)).bit_count() == 44
    for a in [b, alt]:
        at = list(zip(*a))
        assert a[0] == f[0] and list(at[0]) == f[0]
        assert apply(a, sigma) == y != g and apply(a, z) == [16*x for x in tau]
        assert apply(at, tau) == z and apply(at, y) == [16*x for x in sigma]
    assert dot(b[4], b[4]) == 848
    assert sum(r[1]**2 for r in b) == 816
    assert max(abs(x) for r in b for x in r) == 19
    assert 2*f[1][1] - w[1]*apply(f, w)[1] == 0
    print("order 16, largest integer entry 19, alternate sign witness 44 edits")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    tiny()
    reflected()
