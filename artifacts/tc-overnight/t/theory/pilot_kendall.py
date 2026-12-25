"""Finite population bound for Kendall tau from a stratified pilot."""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def hinge_table(n, edges, u, radius):
    """Return integer upper bounds on the sums of (r - induced edge count)_+.

    Only states reachable from the requested sample count u and edge count
    are needed. The two alternatives remove an isolated or universal vertex.
    """
    assert 0 <= edges <= comb(n, 2) and 0 <= u <= n and radius >= 0
    zero = (0,)*(radius+1)
    prev = {}
    for i in range(n+1):
        cur = {}
        lo_edges = max(0, edges - comb(n, 2) + comb(i, 2))
        for j in range(max(0, u-n+i), min(i, u)+1):
            for m in range(lo_edges, min(edges, comb(i, 2))+1):
                if j < 2 or m == 0:
                    how_many = comb(i, j)
                    v = tuple(how_many*r for r in range(radius+1))
                elif j == i:
                    v = tuple(max(0, r-m) for r in range(radius+1))
                else:
                    isolated = universal = zero
                    if m <= comb(i-1, 2):
                        x, y = prev[m, j], prev[m, j-1]
                        isolated = tuple(a+b for a, b in zip(x, y))
                    if m >= i-1:
                        x, y = prev[m-i+1, j], prev[m-i+1, j-1]
                        universal = tuple(a+b for a, b in zip(x, (0,)*(j-1)+y))
                    v = tuple(map(max, isolated, universal))
                cur[m, j] = v
        prev = cur
    return prev[edges, u]


def weights(n, k, s, t, u):
    """Population subset count that fits, then inclusion weights for the three pair types."""
    assert 2 <= s <= k and 2 <= t <= n-k and 2 <= u <= s+t
    w = xx = yy = xy = 0
    for h in range(max(0, u-t), min(s, u)+1):
        count = comb(k, h)*comb(n-k, u-h)
        w += count
        xx += count*comb(h, 2)
        yy += count*comb(u-h, 2)
        xy += count*h*(u-h)
    return w, (F(xx, w*comb(s, 2)), F(yy, w*comb(t, 2)), F(xy, w*s*t))


def sample_counts(full_keys, k):
    """IDs 0 through k-1 are insiders. All IDs here are indexed by head rank."""
    xx = yy = xy = 0
    for i, j in combinations(sorted(full_keys), 2):
        if full_keys[i] < full_keys[j]:
            if j < k:
                xx += 1
            elif i >= k:
                yy += 1
            else:
                xy += 1
    return xx, yy, xy


def weighted_test(xx, yy, xy):
    return 646*xx + 905*yy + 764*xy <= 26000


def exhaustive_graphs(n=5, radius=6):
    """Check each hinge bound against every simple graph on n labels and every subset."""
    edges = list(combinations(range(n), 2))
    masks = {j: [sum(1 << e for e, (a, b) in enumerate(edges) if a in z and b in z)
                 for z in combinations(range(n), j)] for j in range(n+1)}
    bounds = {(m, j): hinge_table(n, m, j, radius)
              for m in range(len(edges)+1) for j in range(n+1)}
    for g in range(1 << len(edges)):
        m = g.bit_count()
        for j in range(n+1):
            z = [(g & mask).bit_count() for mask in masks[j]]
            for r, upper in enumerate(bounds[m, j]):
                assert sum(max(0, r-b) for b in z) <= upper
    print("simple graphs", 1 << len(edges), "subsets per graph", 1 << n,
          "hinge radii", radius+1)


def audit_64():
    n, k, s, t, u = 64, 16, 10, 22, 29
    m, r = comb(n, 2)//4+1, 40
    assert m == 505
    upper = hinge_table(n, m, u, r)[r]
    w, coeff = weights(n, k, s, t, u)
    assert upper == 613282303474048184
    assert w == 884359469524090560
    assert coeff == (F(28516, 44205), F(56002, 61887), F(11248, 14735))
    assert all(x <= F(y, 1000) for x, y in zip(coeff, (646, 905, 764)))
    risk = F(upper, w*(r-26))
    assert risk < F(1, 20)
    print("N=64 threshold", m, "hinge radius", r, "upper sum", upper)
    print("fit count", w, "weights", *(str(x) for x in coeff))
    print("risk <=", risk, f"({float(risk):.10f})")
    for xx, yy, xy in ((40, 0, 0), (0, 28, 0), (0, 0, 34)):
        assert weighted_test(xx, yy, xy)
        assert not weighted_test(xx + bool(xx), yy + bool(yy), xy + bool(xy))

    # A bad full order that can pass. Its first eight winners reverse every
    # comparison against lower IDs, and row 55 beats rows 26 through 54.
    order = [*range(63, 55, -1), *range(26), 55, *range(26, 55)]
    assert sorted(order) == list(range(n))
    keys = {i: -rank for rank, i in enumerate(order)}
    assert sum(sample_counts(keys, k)) == m
    clean = [*range(10), *range(26, 47), 55]
    spiked = clean[:-1] + [63]
    assert sample_counts({i: keys[i] for i in clean}, k) == (0, 21, 0)
    assert sample_counts({i: keys[i] for i in spiked}, k) == (0, 21, 10)
    assert weighted_test(0, 21, 0) and not weighted_test(0, 21, 10)
    p = F(comb(40, 22), comb(48, 22))
    assert p <= risk
    print("bad order example pass rate", p, f"({float(p):.10f})")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions enabled")
    exhaustive_graphs()
    audit_64()
