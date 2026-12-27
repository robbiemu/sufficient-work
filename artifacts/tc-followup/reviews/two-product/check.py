"""Independent rational checks of the two-product obstruction. Python 3.11."""

from fractions import Fraction as F
from itertools import combinations, product


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def compare(u, v, h):
    """Return a quantity with the sign of (sqrt(u) + sqrt(v))**2 - h."""
    assert min(u, v, h) >= 0
    d = h - u - v
    return 1 if d < 0 else 4*u*v - d*d


def simplex():
    # Scale the centered box to radius one. Leave the last coordinate free.
    vertices = [s + (-sum(s),) for s in product((-1, 1), repeat=4)
                if abs(sum(s)) <= 1]
    assert {dot(v, v) for v in vertices} == {4}
    for j in range(1, 4):
        w = [F(int(i >= j)) - F(4-j, 4) for i in range(4)]
        cost = sum(abs(p-q) for p, q in combinations(w, 2))
        assert cost**2 / dot(w, w) == 4*j*(4-j) >= 12

    x = [F(0), F(3, 200), F(1, 25), F(1, 20)]
    y = [F(447, 100), F(5), F(263, 50), F(133, 25)]
    for t, c in zip(x, y, strict=True):
        assert (1-t)**2 > F(5, 16)
        assert compare(20*(1-t)**2, 12*t*(2-t), c*c) > 0
    assert compare(F(25, 4), F(33, 4), y[-1]**2) > 0
    slopes = [(y[i]-y[i-1]) / (x[i]-x[i-1]) for i in range(1, 4)] + [0]
    weights = [slopes[i]-slopes[i+1] for i in range(3)]
    assert min(weights) > 0
    assert [y[0] + dot(weights, [min(t, z) for z in x[1:]]) for t in x] == y
    assert sum(y) == F(401, 20)
    print("Knot and endpoint checks passed. Cap weights", *weights)

    projected = [[5*int(i == k)-1 for k in range(5)] for i in range(5)]
    cases = 0
    for j in range(1, 5):
        for ids in combinations(range(5), j):
            for s in product((-1, 1), repeat=j):
                cols = [[z*c for c in projected[k]] for k, z in zip(ids, s, strict=True)]
                for i, k in product(range(j), repeat=2):
                    assert dot(cols[i], cols[k]) == 25*int(i == k) - 5*s[i]*s[k]
                cases += 1
        u, v = F(5*(j-1)**2, 4), F(5-j, 4)
        threshold = j - sum(x[:j])
        assert threshold > 0
        test = compare(u, v, threshold**2)
        assert test == 0 if j == 1 else test < 0
        if j > 1:
            assert compare(u, v, j*(j-1)) > 0
    print("Signed Grams", cases, "with prefix bounds", *(sum(x[:j]) for j in range(1, 5)))
    return sum(y)


def identity_loss(matrix):
    # Use a common uniform threshold in {1,...,128} for all input entries.
    loss = F(0)
    for row in matrix:
        for t in row:
            draws = [(1 if t >= 0 else -1)*int(h <= 128*abs(t)) for h in range(1, 129)]
            assert sum(draws) == 128*t and all(abs(z-t) < 1 for z in draws)
            loss += sum((z-t)**2 for z in draws)/128
    return loss


def products(bound):
    edges = list(combinations(range(5), 2))
    d = [[int(k == i)-int(k == j) for i, j in edges] for k in range(5)]
    for i, j in product(range(5), repeat=2):
        assert dot(d[i], d[j]) == 5*int(i == j)-1
    a, b = F(1, 2), F(1, 128)
    s = [F(j, 16) for j in range(1, 11)]
    assert len(set(s)) == 10 and min(s) > 0
    assert a*a + 5*b*b == F(4101, 16384) < 1
    assert max(s)**2 == F(25, 64) < 1
    c1 = [[a*(i == j) for j in range(10)] for i in range(10)]
    c1 += [[b*z for z in row] for row in d]
    c2 = [[v*(i == j) for j, v in enumerate(s)] for i in range(15)]
    bits = 2*(15**2 + sum(map(len, c1+c2)))
    assert bits == 1050
    d1, d2 = identity_loss(c1), identity_loss(c2)
    f1 = sum(dot(row, row) for row in c1)
    assert d1 == 10*a + 20*b - f1 == F(10875, 4096)
    assert d2 == sum(s) - dot(s, s) == F(495, 256)
    print("Identity losses", d1, d2, "with scalar bits", bits)

    # The diffuse-column branch, matched-column coefficient and alternate bound.
    assert 2*a*a > (a + bound*b)**2
    assert a*a > 72*b*b > 20*b*b
    lower = 10*a + bound*b - f1
    assert lower - d1 == F(1, 2560)
    print("Compressed lower bound", lower, "and gap", lower-d1)

    # Equal second singular values. Normalize the rows w and wD only symbolically.
    tied = [[F(i == j, 2) for j in range(10)] for i in range(15)]
    assert identity_loss(tied) == F(5, 2)
    w = [[int(i < j) - j*int(i == j) for i in range(5)] for j in range(1, 5)]
    wd = [[dot(row, col) for col in zip(*d, strict=True)] for row in w]
    for i, j in product(range(4), repeat=2):
        assert sum(w[i]) == 0
        assert dot(wd[i], wd[j]) == 5*dot(w[i], w[j]) == 5*(i+1)*(i+2)*(i == j)
    assert 4**2 * 5 < 20**2
    print("Equal-spectrum control has four orthogonal lower rows of squared norm 5")


if __name__ == "__main__":
    products(simplex())
