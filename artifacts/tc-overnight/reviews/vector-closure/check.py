"""Exact independent examples for the shared vector fit review."""

from fractions import Fraction as F
from itertools import combinations


def norm2(v):
    return sum(x * x for x in v)


def difference(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def local():
    # Two nonorthogonal columns. Subtracting the test diagonal at
    # theta = 10/13 gives 7 times the all-ones matrix.
    a, b = (4, 1), (1, 3)
    w = (F(1, 7), F(1, 5))
    d = (w[0] * F(100, 13), w[1] * F(9, 13))
    theta = F(10, 13)
    da, db = d[0] / (w[0] * theta), d[1] / (w[1] * (1 - theta))
    cross = sum(x * y for x, y in zip(a, b, strict=True))
    assert norm2(a) - da == norm2(b) - db == cross == 7
    p = (F(22, 13), F(33, 13))
    assert tuple(weight * norm2(difference(q, p))
                 for weight, q in zip(w, (a, b), strict=True)) == d
    # Quartering both allowances passes the positive definite test strictly.
    assert (norm2(a) - da / 4) * (norm2(b) - db / 4) > cross**2
    print("nonorthogonal pair reaches dependence at eta=1, quarter allowances pass")


def assignments():
    e, f, a = (1, 0), (0, 1), (1, 1)
    # The first two rows force z3=z4=z1+z2. These are the
    # two global scalar solutions extending the standard basis on 1,2.
    extensions = [(x, y, x + y, x + y) for x, y in (e, f)]
    assert list(zip(*extensions, strict=True)) == [e, f, a, a]
    ranks = []
    for slots in [(0, 1, 2), (0, 1, 3), (2, 3)]:
        cols = [tuple(row[j] for row in extensions) for j in slots]
        ranks.append(2 if any(det(u, v) for u, v in combinations(cols, 2))
                     else int(any(any(u) for u in cols)))
    assert ranks == [2, 2, 1]
    # Reassign only row 3. Every row map can now be the identity.
    book = (None, e, f, a, a)
    rerouted = ((1, 2, 3), (1, 2, 4), (1, 2))
    assert tuple(tuple(book[j] for j in row) for row in rerouted) == (
        (e, f, a), (e, f, a), (e, f))
    print("four slots give restriction ranks 2,2,1 and an exact joint reassignment")
    # On slots 1,2,3 the target [e,e,0] alone would impose z1=z2.
    # Enlarging its scalar space to z3=0 allows [e,f] on slots 1,2.
    lifted = (e, f, (0, 0))
    assert tuple((x + y, 0) for x, y in lifted) == (e, e, (0, 0))
    assert det(*lifted[:2]) == 1
    print("enlarging a rank-one local space permits an exact rank-two restriction")
    # Absolute minors agree for two fully observed triples. Signed minors
    # cannot be proportional. A 3 by 3 stacked minor also has absolute value 2.
    triples = [(e, f, a), (e, f, (1, -1))]
    minors = [[det(u, v) for u, v in combinations(row, 2)] for row in triples]
    assert minors == [[1, 1, -1], [1, -1, -1]]
    assert abs(triples[0][-1][1] - triples[1][-1][1]) == 2
    print("incompatible triples have identical absolute minors and stacked rank 3")


def tree():
    # Slopes 0,t^2,-t,1,-1 with amplitudes 1,-2,3,-1,2 and u5=1.
    # Indexed from 1. Store the order and signed leading coefficient.
    leading = {(1, 2): (2, -2), (1, 3): (1, -3), (1, 4): (0, -1),
               (1, 5): (1, -2), (2, 3): (1, 6), (2, 4): (0, 2),
               (2, 5): (1, 4), (3, 4): (0, -3), (3, 5): (1, -6),
               (4, 5): (1, 4)}
    first = {1: (1, 0), 2: (-2, 0), 3: (3, 0), 4: (-1, -1), 5: (0, 0)}
    second = {1: (1, 0), 2: (-2, 0), 3: (3, -3), 5: (0, -2)}
    pair = {1: (1, 0), 2: (0, 1)}
    for basis, minimum, scale in [(first, 0, 1), (second, 1, 1), (pair, 2, F(-1, 2))]:
        assert min(leading[p][0] for p in combinations(basis, 2)) == minimum
        for j, k in combinations(basis, 2):
            d, c = leading[j, k]
            assert det(basis[j], basis[k]) == (scale * c if d == minimum else 0)
    # The first table has rank 2, so its parallel first two columns force
    # parallel private columns. The pair row forces them to be independent.
    assert det(first[1], first[4]) and not det(first[1], first[2]) and det(*pair.values())
    for n in (2, 5, 17, 101):
        t = F(1, n)
        v = {1: (1, 0), 2: (-2, -2*t*t), 3: (3, -3*t), 4: (-1, -1), 5: (2*t, -2*t)}
        for (j, k), (d, c) in leading.items():
            assert abs(det(v[j], v[k]) / t**d - c) <= 6*t
        # Explicit row maps in R^3, including a rank-one row and a singleton.
        # The common factor t on maps is cancelled by 1/t on private columns.
        rows = [(first, (1, 0, 0), (0, 1, 0)),
                (second, (1, 0, 0), (0, n, 0)),
                (pair, (1, 0, 0), (-n*n, -F(n*n, 2), 0)),
                ({j: (x+y, 0) for j, (x, y) in second.items()}, (1, 0, 0), (n, 0, 0)),
                ({5: (1, 0)}, (F(n, 2), 0, 0), (0, 0, 0))]
        error = 0
        assert max(abs(z / t) for word in v.values() for z in word) <= 3*n
        for targets, u, w in rows:
            assert max(abs(t*z) for z in u+w) <= 3*n
            for j, target in targets.items():
                x, y = v[j]
                prediction = tuple(x*a+y*b for a, b in zip(u, w, strict=True))
                error += norm2(difference(prediction, target+(0,)))
        assert error == 33*t*t + 4*t**4
    print("tree minima 0,1,2 pass for n=2,5,17,101 with cap 3n and error 33/n^2+4/n^4")


if __name__ == "__main__":
    local()
    assignments()
    tree()
