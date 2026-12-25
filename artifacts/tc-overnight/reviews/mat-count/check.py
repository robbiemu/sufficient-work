"""Independent exact checks of the packed witnesses. Python 3.11, stdlib only."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product


def mul(a, b):
    assert len(a[0]) == len(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def scale(t, a):
    return tuple(tuple(t*x for x in row) for row in a)


def add(a, b):
    return tuple(tuple(x+y for x, y in zip(left, right, strict=True))
                 for left, right in zip(a, b, strict=True))


def column(values):
    return tuple((x,) for x in values)


def reduce_rows(rows):
    basis = {}
    for row in rows:
        work = list(map(Q, row))
        for j in range(len(work)):
            if not work[j]:
                continue
            if j not in basis:
                basis[j] = [x/work[j] for x in work]
                break
            work = [x-work[j]*y for x, y in zip(work, basis[j])]
    for j in sorted(basis, reverse=True):
        for i in basis:
            if i < j and basis[i][j]:
                basis[i] = [x-basis[i][j]*y for x, y in zip(basis[i], basis[j])]
    return tuple(tuple(basis[j]) for j in sorted(basis))


def rank(rows):
    return len(reduce_rows(rows))


def inverse(a):
    k = len(a)
    identity = tuple(tuple(int(i == j) for i in range(k)) for j in range(k))
    reduced = reduce_rows([row+unit for row, unit in zip(a, identity)])
    result = tuple(row[k:] for row in reduced)
    assert mul(result, a) == identity
    return result


def projectable(draws, indices, size, k=2):
    # Each leading square second minor is invertible. One row of
    # G_u = inverse(U_u[:k]) has k unknowns per shared label.
    # Equal private indices require equal rows of G_u F[:k] or G_u S[:k].
    equations, owner = [], {}
    for (f, s), (u, v, w) in zip(draws, indices, strict=True):
        for kind, j, target in ((0, v, f), (1, w, s)):
            for col, values in enumerate(zip(*target[:k])):
                row = [0]*(k*size)
                row[k*u:k*u+k] = values
                key = (kind, j, col)
                if key in owner:
                    equations.append(tuple(a-b for a, b in zip(row, owner[key])))
                else:
                    owner[key] = row
    # Projection of the kernel onto block i is full exactly when removing
    # the block leaves the rank unchanged. Each block must pass.
    r = rank(equations)
    return all(rank([row[:i]+row[i+k:] for row in equations]) == r
               for i in range(0, k*size, k))


def invariants(f, s, k):
    # Necessary identities on U, V, W, (U,V), (U,W), (V,W), respectively.
    base = tuple(row[:k] for row in s)
    inv = inverse(base[:k])
    left = mul(base, inv)
    assert mul(left, f[:k]) == f and mul(left, s[:k]) == s
    return (left, reduce_rows(f), mul(inv, s[:k]), f, s, mul(inv, f[:k]))


def keys(u, v, w):
    return (u, v, w, (u, v), (u, w), (v, w))


def search(draws, capacity, k=2):
    # Admit unused indices. Quotient only by independent index renamings,
    # using order of first appearance. A saturated key must also agree on
    # repeated instances of the same invariant.
    targets = [invariants(f, s, k) for f, s in draws]
    required = tuple(len(set(t)) for t in zip(*targets))
    splits = Counter()
    checked = 0
    for a in range(1, capacity+1):
        for h in range(1, capacity//a+1):
            for q in range(1, capacity//(a*h)+1):
                checked += 1
                limit = (a, h, q)
                caps = (a, h, q, a*h, a*q, h*q)
                if any(x < y for x, y in zip(caps, required)):
                    continue
                splits[limit] = 0
                full = tuple(x == y for x, y in zip(caps, required))
                allowed = list(product(range(a), range(h), range(q)))
                tags = {t: keys(*t) for t in allowed}
                equal = [[tuple(x == y for x, y in zip(t, old)) for old in targets[:i]]
                         for i, t in enumerate(targets)]

                def visit(path, used):
                    if len(path) == len(draws):
                        splits[limit] += 1
                        assert not projectable(draws, path, a, k), (limit, path)
                        return
                    for t in allowed:
                        if any(x > z for x, z in zip(t, used)):
                            continue
                        if any((x == y and not same) or (sat and same and x != y)
                               for prev, matches in zip(path, equal[len(path)])
                               for x, y, same, sat in zip(tags[t], tags[prev], matches, full)):
                            continue
                        visit(path+[t], tuple(max(z, x+1) for x, z in zip(t, used)))

                visit([], (0, 0, 0))
    print(f"M={capacity} draws={len(draws)} splits={checked} "
          f"complete assignments by surviving split={dict(splits)} exact=0")


def check_upgrade(draws, assignment, k=2):
    # Check a known exact larger code via the same equations and equality keys.
    book = {}
    for (f, s), t in zip(draws, assignment, strict=True):
        for i, (key, value) in enumerate(zip(keys(*t), invariants(f, s, k))):
            assert book.setdefault((i, key), value) == value
    assert projectable(draws, assignment, max(t[0] for t in assignment)+1, k)


def vector(m, n):
    p, ell = 2+(m == 2), 1+(n == 2)
    delta = Q(1, 4096)
    g = column([1]*m)
    c = column([-1]+[0]*(m-2)+[1])
    t = ((4, 3)+(1,)*(n-2),)
    w = ((Q(-3, 5), Q(4, 5))+(0,)*(n-2),)
    low = add(mul(g, t), scale(delta, mul(c, w)))
    draws = [(scale(j, g), low) for j in (1, 2)]
    upgraded = [(0, 0, 0), (0, 1, 0)]
    for i in range(1, p):
        x = (1,)*(m-1)+(m-1+Q(i, 4*p),)
        y = (1, 2)+(1,)*(m-2)
        hi = tuple(zip(x, y))
        right = ((1, 0)+(1,)*(n-2), (0, 1)+(0,)*(n-2))
        for j, f in enumerate(((1, 1), (2, 3))):
            for index, mode in enumerate((1, 3)[:ell], 1):
                draws.append((mul(hi, column(f)), scale(mode, mul(hi, right))))
                upgraded.append((i, 2*j, index))
    check_upgrade(draws, upgraded)
    search(draws, 2*p*(ell+1))


def two_lines(m, n, p, ell):
    # k=2 and r=1. Two different directions fit in one first word.
    delta = Q(1, 4096)
    draws, upgraded = [], []
    for i in range(p):
        z, kind = i+1, int(i > 0)
        y = 1+kind
        b = column([z**j for j in range(m)])
        c = column([-z, 1]+[0]*(m-2))
        r = (tuple(y**j for j in range(n)),)
        t = ((-y, 1)+(0,)*(n-2),)
        first = mul(b, ((1, y),))
        for j, mode in enumerate((1, 3, 5)[:ell if i else 1]):
            second = scale(mode, add(mul(b, r), scale(delta, mul(c, t))))
            for eps in (Q(1, 4), Q(1, 128)):
                u = tuple((x[0], eps*z1[0]) for x, z1 in zip(b, c))
                private = scale(mode, r+scale(delta/eps, t))
                if kind:
                    u = tuple(row[::-1] for row in u)
                    private = private[::-1]
                assert mul(u, private) == second
                assert mul(u, ((1, 1), (1, 2))) == add(
                    first, scale(eps, mul(c, ((1, 3-y),))))
            draws.append((first, second))
            upgraded.append((i, kind, (j+1) if i else 0))
    check_upgrade(draws, upgraded)
    search(draws, p*(ell+1))


def lift(distinct):
    # k=m=n=3. In the disjoint case no single coordinate works for both spaces.
    print("k=3 m=n=3 r=2", "disjoint planes" if distinct else "one plane")
    z = column((1, 0, 1, 0))
    delta = Q(1, 4096)
    g, c, extra = (1, 1, 1), (-1, 1, 0), (1, 1, 2)
    t, w, e = (4, 3, 0), (Q(-3, 5), Q(4, 5), 0), (0, 0, 1)
    low = add(mul(column(g), (t,)), mul(column(extra), (e,)))
    low = add(low, scale(delta, mul(column(c), (w,))))
    draws, upgraded = [], []
    for j, (a, b) in enumerate(((1, 1), (2, 3))):
        shift = 2 if distinct and j else 0
        alpha = tuple(int(i == shift) for i in range(4))
        beta = tuple(-int(i == shift+1) for i in range(4))
        v = (tuple(a*x for x in alpha), tuple(b*x for x in alpha), beta)
        first = add(mul(column(g), v[:1]), mul(column(extra), (beta,)))
        assert rank(first) == 2 and mul(first, z) == scale(a, column(g))
        for eps in (Q(1, 4), Q(1, 128), Q(0)):
            u = tuple(zip(g, (eps*x for x in c), extra))
            private = (t, tuple((delta/eps if eps else 0)*x for x in w), e)
            assert mul(u, v) == add(first, scale(eps*b, mul(column(c), (alpha,))))
            if eps:
                assert mul(u, private) == low
            else:
                assert rank(mul(u, private)) == 2
        draws.append((first, low))
        upgraded.append((0, j, 0))
        for i in (1, 2):
            x = (1, 1+Q(i, 12), 1)
            hi = tuple(zip(x, (1, 2, 1), (x[0], x[1], 2)))
            first = mul(hi, v)
            assert rank(first) == 2 and mul(first, z) == mul(hi, column((a, b, 0)))
            for idx, mode in enumerate((1, 3), 1):
                draws.append((first, scale(mode, hi)))
                upgraded.append((i, 2*j, idx))
    assert rank([row for first, _ in draws for row in first]) == (4 if distinct else 2)
    check_upgrade(draws, upgraded, 3)
    search(draws, 18, 3)


def overlaps():
    identity = ((1, 0), (0, 1))

    def test(groups, expected):
        draws, indices = [], []
        for i, pairs in enumerate(groups):
            for j, v in pairs:
                draws.append((column(v), identity))
                indices.append((i, j, i))
        assert projectable(draws, indices, len(groups)) == expected

    # Partial overlaps, all local row spaces of dimension one.
    for ratio in (5, 6):
        test([[(0, (1, 0)), (1, (2, 0))],
              [(1, (0, 1)), (2, (0, 3))],
              [(0, (1, 0)), (2, (ratio, 0))]], ratio == 6)
    # A common pair with private labels and a loss of joint rank.
    for t in (0, 1):
        test([[(0, (1, 0)), (1, (0, 1)), (2, (1, 3))],
              [(0, (1, 0)), (1, (1, t)), (3, (2, 3))]], t == 1)
    print("Overlap cycles and a common pair with private labels passed")


if __name__ == "__main__":
    overlaps()
    lift(False)
    lift(True)
    for m, n in product((3, 2), repeat=2):
        u, v = int(m == 2), int(n == 2)
        print(f"k=2 m={m} n={n}")
        vector(m, n)
        two_lines(m, n, 2+u, 1+v)
        for b in (2+u+v, 3+u+v):
            p, ell = 2**(b-1-v), 1+2*v
            if (p, ell) != (2+u, 1+v):
                two_lines(m, n, p, ell)
    print("All larger-code controls passed")
