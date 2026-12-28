"""Exact checks for the attainable end faces. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import product, combinations


def cost(points):
    mass = sum(w for x, w in points)
    center = F(sum(x * w for x, w in points), mass)
    return sum((x - center)**2 * w for x, w in points)


def partitions(points):
    return [cost(points[:i]) + cost(points[i:]) for i in range(1, len(points))]


def local(p, h, q):
    Q = 2 * q + 1
    a = [4 * Q**i for i in range(p-1)]
    b = [q * Q**j for j in range(h-1)]
    c = 2 * b[-1]
    N = (p - 1)*(h - 1)*q + 2
    states = [(0, b[0], 0), (1, c, 0), *product(a, b, range(1, q + 1))]
    T = (h - 1) * sum(x*x for x in a)
    threshold = F(T * a[0]**2, N * (T + a[0]**2))
    best = min(cost([(i, T if i else r*r), (j, T)])
               for r in a for i, j in combinations(range(q+1), 2))
    assert best == N * threshold
    for face in range(2):
        U = {x: x for x in a}
        V = {y: y for y in b}
        W = {z: z for z in range(1, q+1)}
        U[0] = 0
        if face == 0:
            U[1] = a[0]
            V[c] = F(c, a[0])
            W[0] = W[1] = F(T, T + a[0]**2)
        else:
            U[1] = 0
            V[c] = b[0]
            W[0] = 1
        for book, size in zip((U, V, W), (p, h, q)):
            assert len(set(book.values())) <= size
        value = (sum((U[x]*V[y]-x*y)**2 for x, y, z in states) * F(1, N),
                 sum((U[x]*W[z]-x*z)**2 for x, y, z in states) * F(1, N))
        assert value == [(0, threshold), (F(c*c, N), 0)][face]
    return N


def joint():
    assert partitions([(0, 1), (4, 5), (8, 1)]) == [F(40, 3)]*2
    assert partitions([(0, 1), (2, 4), (4, 4), (8, 1)]) == [F(272, 9), 16, 16]
    assert partitions([(0, 2), (2, 4), (4, 4)]) == [8, F(16, 3)]
    assert partitions([(0, 1), (4, 1), (8, 1)]) == [8, 8]
    for u, v, w, expected in (
        ([1,1,1,2], [F(10,3),F(10,3),8,F(10,3)], [0,0,4,4], (F(10,3),0)),
        ([1,1,2,2], [0,4,4,4], [F(4,3)]*3+[4], (0,F(4,3)))):
        assert max(len(set(col)) for col in (u,v,w)) == 2
        value = tuple(sum((x*y-z)**2 for x,y,z in zip(u,col,targets))*F(1,4)
                      for col, targets in ((v,[0,4,8,8]),(w,[0,0,4,8])))
        assert value == expected
        print("joint", *value)


if __name__ == "__main__":
    counts = [local(*args) for args in product(range(2, 7), range(2, 7), range(1, 10))]
    print("local", len(counts), "alphabets", sum(counts), "states on each face")
    joint()
