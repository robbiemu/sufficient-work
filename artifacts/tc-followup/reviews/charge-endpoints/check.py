"""Independent exact checks of grouped costs and the two extreme prices."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, product


def count_rows():
    tested = 0
    for c2 in (F(16, 25), F(1, 2), F(49, 625)):
        s2 = 1-c2
        for r in range(1, 7):
            for i, j, k in combinations_with_replacement(range(2*r+1), 3):
                x, y, u, v = i, j-i, k-j, 2*r-k
                if x+c2*y+s2*u != r or c2*x+y+s2*v != r:
                    continue
                assert x+y == r and (u, v) == (y, x)
                # Count possible alignment slots after placing heavy columns.
                for h1, h2 in product(range(x+1), range(y+1)):
                    tied = r-h1-h2
                    assert 0 <= x-h1 <= tied and tied-(x-h1) == y-h2
                    tested += 1
    print("trace and heavy-column counts", tested)


def row_boundary():
    c, s = F(4, 5), F(3, 5)
    v = [(c, 0), (0, c), (s*c, s*s), (-s*s, s*c)]

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    x, y = zip(*v)
    assert dot(x, x) == dot(y, y) == 1 and dot(x, y) == 0
    assert [dot(row, row) for row in v] == [c*c, c*c, s*s, s*s]
    cross = dot(v[0], v[2])
    assert 0 < cross < c*s
    print("row equality, incompatible private rows", cross, "<", c*s)


def angle_ok(c, s, k):
    assert c*c+s*s == 1 and 0 < c < 1 and s > 0 and k > 1
    q = F(2*k, k*k+1)
    beta2 = (1-q)**2/(4*(1+q))
    # kappa = scale * (1 - sqrt(t)).
    scale, t = (1+c)/(2*(1+c+s)), (1-c)/2
    gap = 1+t-beta2/scale**2
    return gap <= 0 or gap**2 <= 4*t


@cache
def orders(n):
    """All ordered set partitions, including all singleton permutations."""
    return [tuple(tuple(i for i in range(n) if labels[i] == j)
                  for j in range(max(labels)+1))
            for labels in product(range(n), repeat=n)
            if len(set(labels)) == max(labels)+1]


def certificates(data, price, k):
    if not all(angle_ok(c, s, k) for a, b, c, s in data):
        return set()
    bounds = {}
    for size in range(1, len(data)+1):
        for indices in combinations(range(len(data)), size):
            group = [data[i] for i in indices]
            keys = {(min(a, price*b), c, s) for a, b, c, s in group}
            if len(keys) != 1:
                continue
            m, c, s = keys.pop()
            a = max(row[0] for row in group)
            b = price*max(row[1] for row in group)
            bounds[indices] = ((m*s)**2, k*k*(a*a+b*b+2*c*a*b))
    return {order for order in orders(len(data))
            if all(g in bounds for g in order)
            and all(bounds[g][0] >= bounds[h][1] for g, h in combinations(order, 2))}


def contacts(data, price):
    # Sum adjacent ternary variances for each endpoint, then remove the floors.
    def variance(terms):
        return sum(x*(1-x) for x in terms)

    values = set()
    for flags in product((0, 1), repeat=len(data)):
        first = second = F(0)
        for (a, b, c, s), align_first in zip(data, flags):
            if align_first:
                second += variance((b*c, b*s))-variance((b,))
            else:
                first += variance((a*c, a*s))-variance((a,))
        values.add((first+price*second, second))
    best = min(values)[0]
    assert best == sum(min(a, price*b)*(c+s-1) for a, b, c, s in data)
    return sorted(x for value, x in values if value == best)


def examples():
    u, v, w = (F(4, 5), F(3, 5)), (F(7, 25), F(24, 25)), (F(5, 13), F(12, 13))
    one, half = F(1), F(1, 2)
    large, small = (one, one, *u), (F(1, 32), F(1, 32), *v)
    pair = [large, small]
    assert certificates(pair, 1, 12) == {((0,), (1,))}
    assert not certificates(pair, 1, 13)
    assert contacts(pair, 1) == [0, F(3, 400), F(2, 5), F(163, 400)]
    print("single break, second excesses", *contacts(pair, 1))
    assert not certificates([large, (one, one, *u[::-1])], 1, 12)

    mixed = [(one, half, *u), (half, one, *u), (half, half, *u),
             (half, half, *u), (F(1, 64), F(1, 64), *v)]
    assert certificates(mixed, 1, 12) == {((0, 1, 2, 3), (4,))}
    assert not certificates(mixed, half, 12) and not certificates(mixed, 2, 12)
    assert contacts(mixed, 1) == [F(j, 800) for j in (160, 163, 320, 323, 480, 483)]
    print("mixed group, second excesses", *contacts(mixed, 1))

    # Each cross pair passes at 12. The two separate group maxima fail there.
    narrow = [(F(1, 32), F(1, 64), *u), (F(1, 64), F(1, 32), *u)]
    assert all(certificates([large, z], 1, 12) for z in narrow)
    assert not certificates([large, *narrow], 1, 12)

    data = [(one, F(1, 4), *u)]*2 + [(F(3, 160), F(3, 160), *v),
                                      (F(1, 2048), F(1, 4096), *w)]
    assert {a/b for a, b, c, s in data} == {1, 2, 4}
    order = {((0, 1), (2,), (3,))}
    assert certificates(data, 1, 5) == certificates(data, 4, 7) == order
    assert not certificates(data, 2, 7) and not angle_ok(*u, 4)
    for j in range(8, 33):
        assert certificates(data, F(j, 8), 5) == order
    assert all(not certificates(data, t, 5) for t in (F(1, 100), 100))
    print("25 prices from 1 to 4 pass at K=5, price 2 fails at K=7")


if __name__ == "__main__":
    count_rows()
    row_boundary()
    examples()
