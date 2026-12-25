"""Independent exact checks for the deterministic two-task allocation rule."""

from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

root = F(isqrt(2 * 10**20) + 1, 10**10)
lam, cap = F(139, 100), F(121, 1000)
e, k = F(74, 100) * cap, F(3, 5) / cap


def bounds(x):
    # Sine and cosine Taylor polynomials of degree 17 with Lagrange remainders.
    assert 0 <= x <= 1
    t = [(-1)**(j // 2) * x**j / factorial(j) for j in range(18)]
    s, c, err = sum(t[1::2]), sum(t[::2]), x**18 / factorial(18)
    return s - err, s + err, c - err, c + err


def collision_bounds():
    # q = c*a/s^2. Enclose the rational expression directly on q intervals.
    boxes = depth = 0
    min_phi = min_bracket = F(1)
    assert F(1414, 1000)**2 < 2 < root**2
    for j in range(96):
        x, y = F(j, 200), F(j + 1, 200)
        b = F(60 if j < 80 else 63 if j < 86 else 64, 100)
        s, _, cx, C = bounds(x)
        sy, S, c, _ = bounds(y)
        tan2 = (S / c)**2
        gap = root - s - cx
        r = min(cap, gap / F(84, 100))
        for low, high in [(0, r / 2), (r / 2, r)]:
            ratio = min(F(295, 1000), high / s) if s else F(295, 1000)
            factor = (1 + 2*low)/C**2 - 2*b
            bracket = (1 - b - tan2 + min(factor*low, factor*high)
                       - F(512, 1000)*ratio)
            assert bracket > 0
            min_bracket = min(min_bracket, bracket)
        cut = F(2, 5)
        majorant = y if y <= cut else cut + (bounds(cut)[3]**2 - c*c)/bounds(2*cut)[0]
        const = b - (majorant + 1 - sy - c)/sy**2
        linear = (1 - S/c)/C - b - e*tan2/c
        square = (lam + F(11, 25)/C**2 + e/C)*(s/C)**2
        loss = (2*lam*C + root/c)**2 * tan2 / 4
        left = max(F(0), 1 - gap/(b*s*s)) if s else F(0)
        assert 0 <= left < 1
        todo = [(left, F(1), 0)]
        while todo:
            a, z, level = todo.pop()
            v = const + min(linear*a, linear*z) + square*a*a
            v -= loss*z*z*(1-a)/(lam*c*c*(1-a) + k*a/C)
            if v > F(1, 1000):
                boxes += 1
                depth = max(depth, level)
                min_phi = min(min_phi, v)
            else:
                assert level < 12
                mid = (a + z) / 2
                todo.extend([(a, mid, level+1), (mid, z, level+1)])
    print("96 angle intervals, 192 remainder intervals,", boxes, "q intervals, depth", depth)
    print("lower bounds in millionths, bracket and Phi/s^2", int(min_bracket*10**6),
          int(min_phi*10**6))


def cut_patterns():
    # Enumerate all maximal nonadjacent marks, both parities and every odd-cycle cut.
    total = odd = six = 0
    for cyclic in (False, True):
        for n in (range(4, 13, 2) if cyclic else range(1, 13)):
            edges = set(range(n))
            adj = [{(i-1) % n, (i+1) % n} if cyclic else {i-1, i+1} & edges
                   for i in range(n)]
            for mask in range(1 << n):
                marks = {i for i in edges if mask >> i & 1}
                if any(bool(adj[i] & marks) == (i in marks) for i in edges):
                    continue
                free = sorted(edges - marks)
                c = len(free)
                special = cyclic and c % 2
                for omit in (free if special else [None]):
                    rest = [i for i in free if i != omit]
                    for parity in (0, 1):
                        total += 1
                        keep = set(rest[parity::2])
                        if special:
                            odd += 1
                            assert c >= n//2 and c - len(keep) == (c+1)//2 <= n//2
                            if c == 3:
                                six += 1
                                assert n == 6 and len(keep) == 1
                                assert len({j for i in free for j in adj[i] & marks}) >= 2
                        for i in keep:
                            assert adj[i] & marks and not adj[i] & keep
                        for i in marks:
                            assert len(adj[i] & keep) <= 1
    print(total, "cut patterns,", odd, "odd unmarked counts,", six, "special six-cycle cases")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[dot(x, y) for y in transpose(b)] for x in a]


def shared_secondary():
    # Two Givens rotations into a redundant column give nonzero gamma and beta.
    c, s, h, t = F(12, 13), F(5, 13), F(399, 401), F(40, 401)
    u, v = [c, -s*t, s*h], [0, h, t]
    assert dot(u, u) == dot(v, v) == 1 and dot(u, v) == 0
    p, a, q, b = F(2499, 2501), F(100, 2501), F(9999, 10001), F(200, 10001)
    assert p*p+a*a == q*q+b*b == 1
    x = [p*j for j in u]
    y = [q*l - a*b*j for j, l in zip(u, v)]
    z = [b*l + a*q*j for j, l in zip(u, v)]
    assert mul(transpose([x, y, z]), [x, y, z]) == mul(transpose([u, v]), [u, v])
    assert sum(map(abs, z))**2 >= 2*dot(z, z)**2
    assert x[1] < 0 and y[0] < 0 and dot(x, y) < 0
    charges = []
    tau2 = []
    for j, col in enumerate([x, y]):
        norm2, one = dot(col, col), sum(map(abs, col))
        assert norm2 < 1 and one**2 < 2*norm2**2
        assert col[j] > col[2] > abs(col[1-j])
        upper = one - 1 + root*(1-norm2)
        assert upper**2 * norm2 < norm2 - col[j]**2
        charges.append(one - 1 + F(1414, 1000)*(1-norm2))
        tau2.append((2*norm2 - col[j]**2 - 1 - 2*col[1-j]**2)/norm2)
    assert tau2[0] > tau2[1] > 0
    w = [j - x[1]*l/y[1] for j, l in zip(x, y)]
    assert w[1] == 0 and w[0]*s == w[2]*c*h
    assert c+s/h-1+t/h < sum(charges)
    print("nonorthogonal collision, positive gammas, adjusted cost bound", c+s/h-1+t/h)


def rotation(n, i, j, c=1, s=0):
    z = [[int(a == b) for a in range(n)] for b in range(n)]
    z[i][i] = z[j][j] = c
    z[i][j], z[j][i] = -s, s
    return z


def shared_gauge():
    eye = rotation(6, 0, 1)
    left = rotation(6, 0, 5, F(3, 5), F(4, 5))
    base, g0, inverse = [rotation(6, 0, 1) for _ in range(3)]
    base[5][5] = 0
    for i in [0, 2]:
        base[i][5] = inverse[i][5] = 1
        g0[i][5] = -1
    scale = rotation(6, 0, 1)
    scale[5][5], inverse[5][5] = 70, F(1, 70)
    weight, g = mul(transpose(left), base), mul(g0, scale)
    u = mul(mul(left, weight), g)
    assert mul(inverse, g) == mul(transpose(left), left) == eye
    assert u == eye[:5] + [[0]*6]
    right = [rotation(2, 0, 1, F(3, 5), F(4, 5)), rotation(3, 0, 2, F(5, 13), F(12, 13))]
    targets = [[[F(10, 17), 0], [F(16, 51), 0], [0, F(2, 3)], [0, 0], [0, 0], [0, 0]],
               [[F(252, 425), 0, 0], [F(-39, 425), 0, 0], [0, F(27, 205), 0],
                [0, F(24, 41), 0], [0]*3, [0]*3]]
    scales = [F(2, 3), F(3, 5)]
    cross = mul(transpose(targets[0]), targets[1])
    assert cross == [[F(4, 5)*scales[0]*scales[1], 0, 0], [0, F(9, 41)*scales[0]*scales[1], 0]]
    inputs = []
    for target, r, raw, s in zip(targets, right, [[11, -20], [-35, 21, 70]], scales):
        assert mul(transpose(r), r) == rotation(len(r), 0, 1)
        gram = mul(transpose(target), target)
        assert gram == [[s*s if i == j < 2 else 0 for i in range(len(r))] for j in range(len(r))]
        b = mul(mul(g0, target[:5] + [raw]), r)
        y = mul(mul(inverse, b), transpose(r))
        assert mul(mul(mul(left, weight), b), transpose(r)) == mul(u, y) == target
        inputs.append(y)
    cuts = sorted({F(0), F(1)} | {abs(t) for y in inputs for row in y for t in row})
    assert cuts[-1] == 1
    losses = []
    for y, target in zip(inputs, targets):
        means, loss = [[F(0)]*len(y[0]) for row in y], F(0)
        for lo, hi in zip(cuts, cuts[1:]):
            decoded = [[int(t >= hi) - int(t <= -hi) for t in row] for row in y]
            for row, sample in zip(means, decoded):
                for j, val in enumerate(sample):
                    row[j] += (hi-lo)*val
            loss += (hi-lo)*sum((a-b)**2 for row, ref in zip(mul(u, decoded), target)
                                for a, b in zip(row, ref))
        assert means == y and mul(u, means) == target
        losses.append(loss)
    assert losses == [F(104, 153), F(2376, 3485)]
    assert [l/s - 2*(1-s) for l, s in zip(losses, scales)] == [F(6, 17), F(1172, 3485)]
    print("rank-five common gauge,", len(cuts)-1, "uniform intervals, losses", *losses)


if __name__ == "__main__":
    collision_bounds()
    cut_patterns()
    shared_secondary()
    shared_gauge()
