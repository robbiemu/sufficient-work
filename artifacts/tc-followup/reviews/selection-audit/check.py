"""Exact checks for the selection note, independent of the source proof scripts."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb

RISK, TARGET = F(1, 20), F(4, 5)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rank(rows, q):
    def key(v):
        t = dot(q, v)
        return F(t*abs(t), dot(v, v))
    return sorted(range(len(rows)), key=lambda i: -key(rows[i]))


def centered(rows, order):
    weights = [F(i in order[:16])-F(1, 4) for i in range(64)]
    return [dot(weights, col) for col in zip(*rows, strict=True)]


def inversion():
    ys = [*range(1, 15), -105, 256, 512]
    for j in range(1, 24):
        ys.extend((-(791+j), 768+j))
    ys.append(1553)
    q = [2, 0, 1, 0, 0]
    for sign in (1, -1):
        # Scale all five coordinates by 1024.
        rows = [[1024, y, 64, 0, 0] for y in ys]
        rows[15][2:] = [sign*128, 128, 128]
        head = rank([g[:2] for g in rows], q[:2])
        full = rank(rows, q)
        assert head[:17] == list(range(17))
        x, y = centered(rows, head), centered(rows, full)
        flips = [(i, j) for i, j in combinations(head, 2) if full.index(i) > full.index(j)]
        assert flips == ([] if sign == 1 else [(15, 16)])
        assert x[3] and x == (y if sign == 1 else [-3*s for s in y])
    assert 1-F(2, comb(64, 2)) == F(1007, 1008)
    print("Exchange 15/16, fourth coordinates in units of 1/1024", x[3], y[3])


def splits(b, r):
    for s in range(max(0, b-48), min(16, b)+1):
        yield s, F(comb(16-s, r), comb(16, r)), F(comb(48-b+s, r), comb(48, r))


def counts():
    # A numerical first reply determines the second stratum. Both ordinary
    # stacks end exactly at their last item on the path avoiding both marks.
    outcomes = Counter()
    for i, o in product(permutations([2, 4]), permutations([1, 3])):
        pair = (i[0], o[0] if i[0] == 4 else i[1])
        outcomes[(i[0] == 4, pair == (4, 1))] += 1
    assert outcomes == {(False, False): 2, (True, False): 1, (True, True): 1}
    print("Toy 1+1 split, avoid both given split 1/2, unconditional 1/4")
    for b, r, length, s0, q0 in [(30, 5, 100, 9, F(1683, 39104)), (61, 1, 6, 16, F(1, 24))]:
        a = min(x+y for _, x, y in splits(b, r))
        charge = max(max(x, y)*max(0, a-max(x, y)) for _, x, y in splits(b, r))
        lower = (1-F(1, length))*a-charge
        q, s = min((x+y-x*y, s) for s, x, y in splits(b+1, r))
        assert lower > RISK >= q and (s, q) == (s0, q0)
        if r == 5:
            assert a == F(1127, 21996) and (1-F(1, length))*a-a*a/4 > RISK
        else:
            assert lower == F(5, 96)
        print("Cap", b, "lower", lower, "next split", s, b+1-s, "risk", q)
    for b, r, p in [(30, 5, F(32994, 33485)), (32, 1, F(3, 40))]:
        q = min(x+y-x*y for _, x, y in splits(b, r))
        assert RISK/q == p
        if r == 5:
            f = F(27163, 29375)
            assert 2*(1-RISK)*f**3270 < F(2, 10**110)*q*(1+f)
        else:
            assert p/48 < F(8, 10**303)*(F(48, 47)**32735-1)
    assert F(12*13, 3072) > RISK > F(11*12, 3072)
    assert (F(3, 48)+F(3, 16)-F(2, 768))/(1+F(16, 48)+F(48, 16)) == F(95, 1664)
    assert RISK+min(47*RISK/96, (1-RISK)/64) == F(83, 1280)
    print("Real coverage and finite excess bounds, spare levels and cap 63 checked")


def decoder():
    delta, ell, radius = F(1, 128), F(1, 64), F(1, 2**22)
    a = [(i <= 16)*delta+i*F(1, 2**21) for i in range(1, 65)]
    assert len(set(a)) == 64 and min(a[:16]) > max(a[16:]) > 0
    assert sum(a[:16])-sum(a)/4 > F(9, 100)
    for h in a:
        t2 = 1-5*h*h/4-2*delta**2-2*ell**2-radius**2
        assert (1-F(1, 2000))**2 < t2 < 1 and 1-t2 < F(1, 1000)
        assert h*h+delta**2 + (h*h/4+radius**2+t2+ell**2+delta**2) + ell**2 == 1
    axis, remaining = F(24, 2000), F(7, 5)
    assert (remaining+axis)**2 < 2
    assert (TARGET-axis/F(9, 100))**2 > F(24**2, 1000)/remaining**2
    print("Unit gradient decoder and one-swap separation for both coefficient conventions")


def benign_levels():
    # A deliberately different local decoder tests the quantifier on families.
    e = F(1, 4096)
    change = (F(1, 4)+e)*e + (F(3, 16)+2*e)*2*e
    assert change < e and F(423, 1024)-change > F(1, 4)
    assert e**2+(2*e)**2+change**2 < (4*e)**2
    diameter = F(5, 16)+8*e
    assert 1-diameter**2/2 > TARGET  # Every pair of unit rows passes.
    relative = 24*4*e / ((12-4)*F(5, 16))
    assert (1-2*relative-relative**2)/(1+relative)**2 > TARGET
    print("Alternate decoder, raw always passes and centered passes through four swaps")


def simplex():
    t = F(1, 1000)
    p = 6-48*t
    rows = [[t, t, t, 0, 0]]*15 + [[p, t, 0, 1, 0], [p, 0, t, 0, 1]]
    rows += [[-t, 0, 0, 0, 0]]*47
    head = rank([v[:2] for v in rows], [1, 1])
    full = rank(rows, [1, 1, 2, 0, 0])
    assert head[:16] == list(range(16)) and full[:16] == [*range(15), 16]
    x, y = centered(rows, head), centered(rows, full)
    assert dot(x, x) == dot(y, y) and x[3]*x[4] == y[3]*y[4]
    # Start with an orthogonal pair, then vary the last two axes' inner product.
    base = dot(x, y)-TARGET*dot(x, x)
    slope = x[3]*y[4]+x[4]*y[3]-2*TARGET*x[3]*x[4]
    a = base/slope
    assert (slope, a) == (F(37, 40), F(4619261, 4625000))
    risk = 1/(1+64*a*a)
    predict = dot(x, y)/dot(x, x)
    adverse = TARGET+(base-slope)/(dot(x, x)-2*x[3]*x[4])
    assert adverse < TARGET < predict and F(1, 65) < risk
    print("Simplex cosines and bound", f"{float(predict):.6f}", f"{float(adverse):.6f}", f"{float(risk):.7f}")
    assert F(553, 219)**2+260*F(22, 219)**2 == 9
    kinds = Counter()
    for edges in product(combinations(range(4), 2), repeat=4):
        degrees = Counter(i for pair in edges for i in pair)
        if 1 not in degrees.values():
            kinds[tuple(sorted(Counter(edges).values()))] += 1
    assert kinds == {(4,): 6, (2, 2): 90, (1, 1, 2): 144, (1, 1, 1, 1): 72}
    print("Ordered fourth-power terms on K4", dict(kinds))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    inversion()
    counts()
    decoder()
    benign_levels()
    simplex()
