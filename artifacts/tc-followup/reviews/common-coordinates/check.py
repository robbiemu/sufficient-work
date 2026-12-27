"""Exact checks for common-coordinates.md. Requires Python 3.11."""

from fractions import Fraction as Q
from itertools import pairwise, product


def row_tests():
    # Enclose c, r=2c-3/2 and R=3c-2 by the coarse bounds in the proof.
    s, t = Q(1, 2), Q(11, 100)
    cl, ch = Q(866, 1000), Q(867, 1000)
    rl, rh = 2*cl-3*s, 2*ch-3*s
    low, high = 3*cl-2, 3*ch-2
    tau_hi = 2-2*cl
    assert cl**2 < 1-s*s < ch**2
    assert 0 < t < 1-cl < rl < rh < s < low < high < cl < ch < 1
    assert cl+rl-2*(1+tau_hi)*rh-2*tau_hi*s > 0
    assert (low-rh)*(cl-high) > (rh-t)*(ch-t)
    assert (1-ch)*(cl-s) > (1-low)*(high-s)
    assert cl*low > t and (cl*low-t)**2 > s*s*(1-low**2)
    assert cl-s-tau_hi > 0

    # S=<e1>, T=<c e1+s e2, e3>. For the axis (x,z,h), force cz-sx=w.
    for x, y, w in [(Q(1, 20), Q(4, 5), Q(3, 5)), (Q(4, 25), Q(24, 25), Q(7, 25))]:
        z2 = (w+s*x)**2/(1-s*s)
        h2 = 1-x*x-z2
        assert y*y+w*w == 1 and 0 < x < rl and high < y
        assert 0 < h2 == y*y-(x+s*w)**2/(1-s*s)
        amin = (rl-x)*(cl-x)-(y-rl)*max(0, ch-y)
        amax = (rh-x)*(ch-x)-(y-rh)*max(0, cl-y)
        bmin, bmax = (y-s)*(y-high), (y-s)*(y-low)
        cmin, cmax = cl*rl*h2, ch*rh*h2
        if y < cl:
            assert x < t and 0 < bmin <= bmax < cmin < cmax < amin
        else:
            assert y > ch and x > 1-y and 0 < amin <= amax < cmin < cmax < bmin
        print("mixed row", x, y, "orthogonal mass", h2, "exclude" if y < cl else "include")

    c, s = Q(45, 53), Q(28, 53)
    r = c*s/(1+c)
    R = c+r-s
    x, y = Q(3, 40), Q(29, 50)
    assert x < r < s < R < y < c and 2*y*y < 1
    assert (1-x*x)*(1-y*y) > (c-x*y)**2
    assert (r-x)*(c-x) > (y-r)*(c-y) and (y-s)*(y-R) > 0


def rank_tests():
    # One angle pi/6 and m,n exclusive axes. Include i,j exclusive axes in H.
    count = 0
    for m in range(9):
        for n in range(m, 9):
            for i, j in product(range(m+1), range(n+1)):
                p, q, k = 1+m, 1+n, 1+i+j
                gs, gt = min(m-i, j), 1+min(n-j, i)  # units of b
                assert gs+gt+max(p-k, 0)+max(k-q, 0) == 1+m
                assert 2*(gs+gt)+abs(p-k)+abs(q-k) == 2+m+n
                count += 1
    print("rank equalities", count)


def loss(columns):
    # One uniform variate. The deterministic weight discards the kernel row.
    values = [v for col in columns for v in col]
    cuts = sorted({0, 1, *map(abs, values)})
    assert cuts[-1] == 1
    means = [0]*len(values)
    total = 0
    for lo, hi in pairwise(cuts):
        for i, v in enumerate(values):
            draw = (v >= hi) - (v <= -hi)
            means[i] += (hi-lo)*draw
            if (i+1) % len(columns[0]):
                total += (hi-lo)*(draw-v)**2
    assert means == values
    return total


def shared_weight(remainder):
    pairs = [(Q(15, 17), Q(8, 17)), (Q(12, 13), Q(5, 13)), (Q(24, 25), Q(7, 25))]
    assert all(c*c+s*s == 1 and 2*s <= 1 for c, s in pairs)
    half = Q(1, 2)
    scales = [[1, half, half], [half, Q(3, 4), half]]
    m = 10 if remainder else 6

    def axis(j, a=1):
        return [a if i == j else 0 for i in range(m)]

    targets = [[axis(2*i, a) for i, a in enumerate(scales[0])], []]
    for i, ((c, s), b) in enumerate(zip(pairs, scales[1])):
        col = axis(2*i, b*c)
        col[2*i+1] = b*s
        targets[1].append(col)
    if remainder:
        for task, indices in enumerate([[6, 7], [6, 8, 9]]):
            targets[task].extend(axis(j, half) for j in indices)
            scales[task].extend([half]*len(indices))
    floors = [sum(a-a*a for a in task) for task in scales]

    def weight(col):
        out = col[:-1]
        out[0] += col[-1]
        return out

    costs = {}
    for paid in product(range(2), repeat=3):
        def rotate(col, inverse=False):
            out = col[:]
            for i, (c, s) in enumerate(pairs):
                if paid[i] == 0:
                    x, y = col[2*i:2*i+2]
                    if inverse:
                        s = -s
                    out[2*i:2*i+2] = [c*x+s*y, c*y-s*x]
            return out

        def lift(col):
            out = rotate(col[:-1], inverse=True)
            out[0] -= 7*col[-1]
            return out+[7*col[-1]]

        for j in range(m+1):
            basis = axis(j)+[int(j == m)]
            assert rotate(weight(lift(basis))) == basis[:-1]
        excess = []
        for task, columns in enumerate(targets):
            transformed = []
            for j, col in enumerate(columns):
                k = (-1)**(j+task)*(j+1)
                original = col[:]+[k]
                original[0] -= k
                inp = rotate(col)+[Q(k, 7)]
                assert weight(original) == col and lift(inp) == original
                transformed.append(inp)
            excess.append(loss(transformed)-floors[task])
        costs[paid] = tuple(excess)

    for price in [0, Q(1, 3), Q(2, 3), 1, Q(4, 3), 2, 3]:
        support = min(x+price*y for x, y in costs.values())
        assert support == sum(min(a, price*b)*(c+s-1)
                              for a, b, (c, s) in zip(*scales, pairs))
    x, y = costs[1, 0, 0]
    assert (x, y) == (Q(2, 13)+Q(3, 25), Q(3, 17))
    assert x+Q(4, 3)*y == Q(2813, 5525)
    assert costs[1, 0, 1] == (x-Q(3, 25), y+Q(3, 25))
    print("ranks", *map(len, scales), "floors", *floors, "at price 4/3", x+Q(4, 3)*y)


row_tests()
rank_tests()
shared_weight(False)
shared_weight(True)
