"""A common residual model with all full lengths invariant at the endpoints."""
from fractions import Fraction as Q
from itertools import combinations

from one_exchange import ROWS, centered

Y = [r[2] for r in ROWS]
assert sum(Y) == Q(7, 4)


def design(i, scale):
    if i == 64:
        v, z, y = Q(1, 2), Q(), Q()
    elif i == 15:
        v, z, y = Q(), Q(1, 8), Y[i]
    else:
        v, z, y = Q(1, 16), Q(), Y[i]
    return (1-v*scale, v*scale, z*scale, y*scale)


def gradient(row, sign):
    u, v, z, y = row
    a, b, c = 1, sign, -sign
    hidden = (u+a*(v+b*z)+c*z, y)
    assert hidden[0] == 1  # common scalar logit, binary cross-entropy at label zero
    # The omitted positive factor is the same sigmoid(1) on every example.
    return (*hidden, v+b*z, a*z, z)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def ranking(data):
    q = data[-1]
    assert len(data) == 65 and all(dot(z, q) > 0 for z in data)
    scores = [dot(z, q)**2/dot(z, z) for z in data[:-1]]
    assert len(set(scores)) == 64
    return sorted(range(64), key=lambda i: -scores[i])


def trial(scale):
    assert scale > 0
    x = [design(i, scale) for i in range(65)]
    states = [[gradient(z, s) for z in x] for s in (1, -1)]
    assert [i for i, (g, h) in enumerate(zip(*states)) if g != h] == [15]
    assert all(dot(g, g) == dot(h, h) and g[:2] == h[:2] for g, h in zip(*states))
    a = ranking([z[:2] for z in states[0]])
    assert a[:17] == list(range(17))
    for j, g in enumerate(states):
        b = ranking(g)
        assert b[:16] == list(range(15))+[15+j]
        assert sum(b.index(r)>b.index(s) for r,s in combinations(a,2)) == j
        u, v = centered(g[:-1], a), centered(g[:-1], b)
        assert any(v) and u == tuple((1 if j == 0 else -3)*z for z in v)
    norms = [dot(g, g) for g in states[0]]
    assert 1 <= min(norms) <= max(norms) <= 1+3*scale**2
    return (max(norms)-1)/scale**2


def edge(i, j, sign):
    # Signed-square comparison divided by h = scale**2.
    def terms(k):
        g = gradient(design(k, Q(1)), sign)
        q = gradient(design(64, Q(1)), sign)
        return dot(g, q)-1, dot(g, g)-1
    a, b = terms(i)
    c, d = terms(j)
    return (2*(a-c)+d-b, a*a-c*c+2*(a*d-b*c), a*a*d-c*c*b)


if __name__ == "__main__":
    assert __debug__
    for sign, ranking_order in [(1, [14, 15, 16, 18]), (-1, [14, 16, 15, 18])]:
        # ID 14 has the largest |y| in the first set of 15. Among rows
        # 17..63 the smallest |y| is on the positive first row, ID 18.
        assert min(range(17, 64), key=lambda j: abs(Y[j])) == 18
        for i, j in zip(ranking_order, ranking_order[1:]):
            a, b, c = edge(i, j, sign)
            control = (a, a+b/2, a+b+c)
            assert min(control) > 0
            print("sign", sign, "comparison", i, j, "Bernstein", *control)
    for r in [1, 2, 3, 16, 2**20, 2**60]:
        print("scale", 1 if r == 1 else Q(1, r), "excess coefficient", trial(Q(1, r)))
