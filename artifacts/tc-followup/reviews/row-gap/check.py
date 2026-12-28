"""Independent exact checks for a one-row change at each possible center."""

from fractions import Fraction as F
from math import comb


def scores(t):
    pairs = [v for j in range(1, 16) for v in (2*t - 4*j + 2, 2*j - t)]
    tail = [t - 31 + F(s, 32)*(t - 32) - F(s*(s + 1), 64) for s in range(32)]
    return [0, *pairs, *tail, -1024]


def public():
    # Drop fixed zero coordinates of queries and factor epsilon out of the candidates.
    queries = [[int(i % 3 == j) for i in range(6)] for j in range(3)]
    heads, dots, prefix, paid = [], [], [], []
    for x, y in zip(scores(0), scores(260), strict=True):
        x, y = F(x, 4096), F(y, 4096)
        head, correction = [x, y, x], [0, x - y, y - x]
        heads.append(head)
        dots.append([sum(a*b for a, b in zip(head + correction, q)) for q in queries])
        prefix.append(sum(t*t for t in head))
        paid.append(1 + sum(t*t for t in correction))
    assert max(prefix) == F(3, 16) and max(paid) == F(135297, 131072)
    assert all(v[0] == v[2] for v in heads) and all(v[0] == v[1] for v in dots)
    knots = [*range(32), *range(33, 64), 260]
    masks = []
    for a, b in zip(knots, knots[1:]):
        t = a + F(1, 2)
        assert 0 < t < b and 2*t < 260
        target = scores(t)
        for vectors, axis in ((heads, 1), (dots, 2)):
            assert [4096*(v[0] + t/260*(v[axis] - v[0])) for v in vectors] == target
        order = sorted(range(64), key=target.__getitem__, reverse=True)
        for v in (a, t, b):
            s = scores(v)
            inside = min(s[i] for i in order[:16])
            outside = max(s[i] for i in order[16:])
            if v in knots[1:-1]:
                assert inside == outside and s.count(inside) == 2
            else:
                assert inside > outside
        masks.append(tuple(sorted(order[:16])))
    assert len(set(masks)) == len(masks) == 63
    assert all(63 not in m for m in masks)
    print("63 masks including cutoff ties, 3969 interior pairs, max fixed norm^2 / eps^2", max(paid))
    return [[3 if i in m else -1 for m in masks] for i in range(64)]


def inverse(c):
    # Solve for 64A using the full augmented matrix with c = 4V.
    system = [[F(x) for x in row] + [F(256*(j == i)) for j in range(63)]
              for i, row in enumerate([*zip(*c), [1]*64])]
    for j in range(64):
        k = next(k for k in range(j, 64) if system[k][j])
        system[j], system[k] = system[k], system[j]
        scale = system[j][j]
        system[j] = [x / scale for x in system[j]]
        for i, row in enumerate(system):
            if i != j and row[j]:
                system[i] = [x - row[j]*y for x, y in zip(row, system[j], strict=True)]
    h = [row[64:] for row in system]
    assert all(x.denominator == 1 for row in h for x in row)
    return [[int(x) for x in row] for row in h]


def check_arrays(c, h):
    # Work backwards from U scaled by 15360. The initial diagonal
    # is 960 at the center and 15360 elsewhere.
    assert 320*3060 == 255*3840 and 3840**2 == 960*15360
    assert 320*12240 == 255*15360
    columns = list(zip(*c))
    edges = set()
    for u, row in enumerate(c):
        proj = [sum(x*y for x, y in zip(r, row)) for r in h]
        assert proj == [256*(i == u) - 4 for i in range(64)]
        for a, label in enumerate(row):
            # S' - S = e_a z^T + z e_a^T with z = -12 c[u] / label.
            hz = [-12*x // label for x in proj]
            assert len(set(hz[:u] + hz[u+1:])) == 1
            # Unit-diagonal restoration scales this row difference by 64^2.
            w = [(h[u][a] - h[i][a])*(hz[i] - hz[u]) for i in range(64)]
            assert w[u] == 0 and any(w)
            dots = [sum(x*y for x, y in zip(w, col)) for col in columns]
            assert sum(bool(x) for x in dots) == 1
            step, rem = divmod(dots[a], 16*64**2)
            assert rem == 0 and 960 + 2*label*step == 936
            for j, x in enumerate(row):
                if j != a:
                    entry = 3060 + x*step
                    assert entry > 0 and (320*entry)**2 > 257**2 * 936 * 15360
                    edges.add(entry)
    assert edges == {3048, 3064, 3096}
    print("4032 restored row changes, 249984 high comparisons, entries / 15360", sorted(edges))


def schur(h):
    b = F(max(sum(map(abs, r)) for r in h), 64)
    assert b == F(1923, 16)
    gamma, p = F(1, 2**50), F(2, 2**108)
    y = gamma*b*b
    assert 62*3**2 < 24**2
    lower = (1 - F(255, 320) - F(1, 40) - F(24, 320))/16
    assert lower == F(33, 5120)
    ratio = (1 - y - p)*(gamma*lower - 64*p*63*12)/(63*(6*y)**2)
    assert 1 - y - p > 0 and 15 < ratio < 16
    print("inverse row bound", b, "Schur ratio between 15 and 16 after subtracting 64p I")


def game():
    for cap in range(65):
        miss = F(comb(63, cap), comb(64, cap))
        risk = F(64 - cap, 128 - cap)
        # Prior mass risk on the baseline, uniform over the alternatives.
        for seen in range(cap + 1):
            assert min(risk, (1 - risk)*(64 - seen)/64) == risk
        assert miss*(1 - risk) == risk and miss == F(64 - cap, 64)
        assert (miss == 0) == (cap == 64)
        assert (risk <= F(1, 20)) == (cap >= 61)
    print("65 hard caps, minimax and one-sided limits, first 5% cap 61")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    c = public()
    h = inverse(c)
    check_arrays(c, h)
    schur(h)
    game()
