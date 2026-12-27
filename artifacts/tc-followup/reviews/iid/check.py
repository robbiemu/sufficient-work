"""Independent rational checks of the iid bound and its two-contender application."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def upper(d, cap, a):
    assert d*a*a > 1 and 0 < a < 1
    return (cap-1) / ((1+a)*((d*a*a-1)**2 + cap-1))


def heptagon():
    a = F(9, 10)
    # The three distinct off-diagonal cosines solve this cubic.
    def cubic(x):
        return 8*x**3 + 4*x**2 - 4*x - 1

    assert cubic(-1) < 0 < cubic(-a) and cubic(0) < 0 < cubic(1)
    # In the expansion of cos(theta)^m only multiples of 7 survive averaging.
    def moment(m):
        return F(sum(comb(m, i) for i in range(m+1) if (m-2*i) % 7 == 0), 2**m)

    assert (moment(1), moment(2), moment(4)) == (0, F(1, 2), F(3, 8))
    cap = 4*moment(4)
    iid = upper(2, cap, a)
    half = iid*(1+a)/2
    assert half == F(625, 2211) < F(2, 7) < iid == F(12500, 42009)
    print("Heptagon, halved bound, risk, iid bound", half, F(2, 7), iid)


def law():
    # Twice the vectors of three signed orthonormal bases in R^4.
    atoms = list(product((-1, 1), repeat=4))
    atoms.extend(tuple(2*s*int(i == j) for i in range(4)) for j, s in product(range(4), (-1, 1)))
    assert all(dot(x, x) == 4 for x in atoms)
    columns = list(zip(*atoms, strict=True))
    assert all(sum(x) == 0 for x in columns)
    for i, j in product(range(4), repeat=2):
        assert dot(columns[i], columns[j]) == len(atoms)*int(i == j)
    # Filter iid pairs by accepting this many values of an independent eight-sided die.
    keep = {-4: 8, -2: 3, 0: 4, 2: 5, 4: 0}
    assert all(sum(keep[dot(x, y)] for y in atoms) == 4*len(atoms) for x in atoms)
    counts = Counter(dot(x, y) for x, y in product(atoms, repeat=2))
    laws = [{F(k, 4): F(n*w(k), 576*den) for k, n in counts.items()}
            for w, den in ((lambda k: 1, 1), (keep.get, 4))]
    for j, probs in enumerate(laws):
        moments = [sum(p*s**m for s, p in probs.items()) for m in range(5)]
        assert moments == [1, 0, F(1, 4), -F(j, 16), F(1, 8)]
    a = F(-9, 10)
    risk = sum(p for s, p in laws[0].items() if s < -a)
    bound = 1/(4*a*a-1)**2
    assert risk == F(23, 24) > bound == F(625, 3136)
    print("Negative threshold in (15), risk, invalid bound", risk, bound)
    return atoms, laws


def panel(atoms, laws, eps=None):
    if eps is None:
        t = F(1, 1000)
        p = 6-48*t
        shifts = [0]*62
    else:
        t, p = F(22, 219), F(94, 219)-2*eps
        shifts = [i*t/1000 for i in range(1, 16)] + [15*j*t/47000 for j in range(1, 48)]
    raw = [(t, t+y, t) for y in shifts[:15]] + [(-t, y, 0) for y in shifts[15:]]
    raw.extend([(p, t, 0), (p, 0, t)])
    scale = lcm(2, *(x.denominator for row in raw for x in row))
    rows = [tuple(int(x*scale) for x in row) for row in raw]
    common = [row + (0,)*4 for row in rows[:62]]
    first, second = [[row + tuple(x*(scale//2) for x in u) for u in atoms] for row in rows[62:]]
    orders = []
    for query in ((1, 1), (1, 1, 2, 0, 0, 0, 0)):
        def key(row):
            x = row[:len(query)]
            z = dot(query, x)
            return F(z*abs(z), dot(x, x)*dot(query, query))

        assert all(len(set(map(key, group))) == 1 for group in (first, second))
        scores = list(map(key, common + [first[0], second[0]]))
        order = sorted(range(64), key=lambda i: (-scores[i], i))
        assert scores[order[15]] > scores[order[16]]
        assert eps is None or len(set(scores)) == 64
        orders.append(order)
    assert [set(o[:16]) for o in orders] == [set(range(15)) | {i} for i in (62, 63)]
    assert sum(orders[1].index(i) > orders[1].index(j) for i, j in combinations(orders[0], 2)) == 1
    baseline = [3*sum(col[:15])-sum(col[15:]) for col in zip(*common, strict=True)]
    a = (8*((p+46*t)/2)**2 + 2080*t*t - 35)/37
    cosines = {}
    for g, h in product(first, second):
        s = F(dot(g[3:], h[3:]), scale**2)
        # Sum selected rows minus one quarter of the pool, scaled by 4*scale.
        x = [b+3*i-j for b, i, j in zip(baseline, g, h, strict=True)]
        y = [b+3*j-i for b, i, j in zip(baseline, g, h, strict=True)]
        assert dot(x, x) == dot(y, y) > 0
        assert F(5*dot(x, y)-4*dot(x, x), 5*(4*scale)**2) == F(37, 40)*(s+a)
        c = F(dot(x, y), dot(x, x))
        assert cosines.setdefault(s, c) == c and (c < F(4, 5)) == (s < -a)
    risks = [sum(prob for s, prob in probs.items() if cosines[s] < F(4, 5)) for probs in laws]
    if eps == 0:
        assert a == 1 and cosines[-1] == F(4, 5) and risks == [0, 0]
    else:
        assert risks[0] == F(1, 24) < upper(4, 2, a) < risks[1] == F(1, 12)
    print("Panel", "original" if eps is None else eps, "a, iid and filtered risks", a, *risks)
    if eps is None:
        print("Original predictor, antipodal cosine, iid bound at d=4",
              *(f"{float(x):.12f}" for x in (cosines[0], cosines[-1], upper(4, 2, a))))
    return a


def dimension64(a):
    weights = [1] + [2]*13 + [3]*19
    assert len(weights) == 33 and sum(weights) == 84
    eta = F(dot(weights, weights), sum(weights)**2)
    assert eta == F(2, 63)
    # Signed pair dots grouped by equal vector line, orthogonal, or different bases.
    probs = {-1: eta/128, 1: eta/128, 0: 63*eta/64,
             F(-1, 8): (1-eta)/2, F(1, 8): (1-eta)/2}
    assert [sum(p*s**m for s, p in probs.items()) for m in range(5)] == [1, 0, F(1, 64), 0, F(3, 4096)]
    risk = sum(p for s, p in probs.items() if s < -a)
    endpoint = F(1, 3971)
    assert risk == F(1, 4032) < endpoint < upper(64, 3, a)
    print("d=64, risk, limiting bound, panel bound", risk, endpoint, f"{float(upper(64, 3, a)):.12f}")


if __name__ == "__main__":
    assert __debug__
    heptagon()
    directions, distributions = law()
    threshold = panel(directions, distributions)
    panel(directions, distributions, F(1, 1000))
    panel(directions, distributions, F(0))
    dimension64(threshold)
