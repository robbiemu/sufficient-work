"""Run python3 -B artifacts/hs-safe/repair.py with assertions enabled.

Finite examples for repair.md and scatter.md. All orders here trigger the
theorem's scan. To exercise one stage at order 512, change tau and use the
actual group count and Parseval energy for the rectangle bounds. Check that
the lists suffice on these inputs alone. Sign products and trimming are
exact. Replay the exponential weights at two Decimal precisions.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import ceil


def walsh(i, j):
    return (-1)**bin(i & j).count("1")


def apply(rows, word):
    return [sum(a*b for a, b in zip(row, word)) for row in rows]


def replies(A, x, e):
    d = len(A)
    y = [sum(row)-x.get(i, 0) for i, row in enumerate(A)]
    assert max(map(abs, y)) <= d
    v = [z-e.get(j, 0) for j, z in enumerate(apply(zip(*A), y))]
    clean = [sum(a*A[i][j] for i, a in x.items()) for j in range(d)]
    assert [d-z for z in v] == [a+e.get(j, 0) for j, a in enumerate(clean)]
    return y, v


def trimmed(g, k):
    return Fraction(sum(sorted(z*z for z in g)[:-k]), len(g))


def small():
    A = [[walsh(i, j) for j in range(16)] for i in range(16)]
    for error in ({}, {0: 298}):
        _, v = replies(A, {5: 2}, error)
        g = [16-z for z in v]
        assert g[0] == (300 if error else 2) and trimmed(g, 1) == Fraction(15, 4)
    # At k = 4 the subspace transform can be canceled completely.
    y, v = replies(A, dict.fromkeys(range(4), 1), dict.fromkeys(range(0, 16, 4), -4))
    assert v == [16]*16 and y != list(map(sum, A))
    print("order 16, trimmed square 15/4, ambiguous at k=4")


def rectangle(read, J, k, tau, w, diff):
    d = len(w)
    groups = []
    u = tau
    cutoff = Decimal(1)/(16*d)  # beta/(8d) at beta = 1/2
    while u > cutoff:
        rows = [i for i in range(d) if max(u/2, cutoff) < w[i] <= u]
        if rows:
            groups.append(rows)
        u /= 2
    limit = Decimal(1)/(8*len(groups))  # beta/(4 * number of nonempty groups)
    bounds = [ceil(d*sum(diff[i]**2 for i in rows)/limit**2) for rows in groups]
    width = k+sum(bounds)
    assert width <= len(J)
    cols = J[:width]
    dropped = []
    for rows, bound in zip(groups, bounds):
        keep = []
        for j in cols:
            bias = sum(diff[i]*read(i, j) for i in rows)
            (keep if abs(bias) <= limit else dropped).append(j)
        width -= bound
        assert len(keep) >= width
        cols = keep[:width]
    assert len(cols) == k
    return cols, dropped


def stage(read, y, v, k, tau):
    """Both fixtures use just beta = 1/2 and finish at the first heavy batch."""
    d = len(y)
    L = (16*d-1).bit_length()
    assert d < 2**26*k*k*L**6
    g = [d-z for z in v]
    a2 = 4*k*trimmed(g, k)
    assert a2 > 0
    J = [j for j, z in enumerate(g) if a2 <= 4*z*z < 4*a2]  # (2), beta = 1/2
    assert len(J)*32*k*L >= d
    scores = [0]*d
    trace = []
    while True:
        # Log weights are +/- score/(8k). The dummy always weighs one.
        logs = [Decimal(s)/(8*k) for s in scores]
        pairs = [(z.exp(), (-z).exp()) for z in logs]
        total = 1+sum(p+m for p, m in pairs)
        w = [(p+m)/total for p, m in pairs]
        diff = [(p-m)/total for p, m in pairs]
        heavy = [i for i in range(d) if w[i] > tau]
        if heavy:
            result = y[:]
            for i in heavy:
                row = [read(i, j) for j in range(d)]
                result[i] = sum(row)
                g = [z-(result[i]-y[i])*a for z, a in zip(g, row)]
            assert trimmed(g, k) == 0
            return result, g, trace, heavy
        cols, dropped = rectangle(read, J, k, tau, w, diff)
        trace.append((cols, dropped))
        for j in cols:
            J.remove(j)
            col = [read(i, j) for i in range(d)]
            assert abs(sum(a*b for a, b in zip(diff, col))) <= Decimal(1)/4  # (3)
            for i, a in enumerate(col):
                scores[i] += a*(1 if g[j] > 0 else -1)


def replay(x, e, factor, expected):
    d, k = 512, len(x)
    assert len(e) <= k
    order = list(range(d))
    if k == 8:
        order.sort(key=lambda j: bin(j).count("1"))
    A = [[walsh(i, j)*walsh(j, j >> 1) for j in order] for i in range(d)]
    y, v = replies(A, x, e)

    def read(i, j):
        nonlocal reads
        reads += 1
        return A[i][j]

    runs = []
    for precision in (28, 56):
        reads = 0
        with localcontext() as ctx:
            ctx.prec = precision
            result, residual, trace, heavy = stage(read, y, v, k, Decimal(factor)/d)
        assert result == list(map(sum, A)) and set(x) <= set(heavy)
        assert residual == [e.get(j, 0) for j in range(d)]
        assert reads < d*d  # Includes repeated reads, excludes setup and checks.
        runs.append((trace, heavy, reads))
    assert runs[0] == runs[1]
    if k == 1:
        assert trace[0][0] == [0] and d-v[0] == -2  # Reversed response.
        assert heavy == list(range(5, d, 32))
    else:
        # The first seven labels test all six high bits relative to label 1.
        assert [order[j] for j in trace[0][0]] == [1, 9, 17, 33, 65, 129, 257, 25]
        assert heavy == list(range(8, 16))
    counts = len(trace), sum(len(bad) for _, bad in trace), len(heavy), reads
    assert counts == expected, counts
    print("order 512, k", k, "updates, rejections, heavy rows, reads", counts)


def scatter():
    # In each b=0 block put the constant Walsh row at the chosen label.
    # Its sign is an independent coin. Test sums and all common half words.
    bits = (0, 1)
    signs = (-1, 1)
    for crossed, y0, y1 in product(bits, repeat=3):
        def entry(a, w, i, b, j, coins):
            y, c = divmod(w, 2)
            if crossed and i:
                y, c = c, y
            if b == 0:
                y ^= (y0, y1)[i]
            flip = coins[i] if b == 0 and y == 0 else 1
            return walsh(a, i)*walsh(c, b)*walsh(y, j)*flip

        tables = []
        for coins in product(signs, repeat=2):
            A = [[entry(a, w, i, b, j, coins) for i, b, j in product(bits, repeat=3)]
                 for a, w in product(bits, range(4))]
            assert all(sum(x*y for x, y in zip(r, s)) == 0 for r, s in combinations(A, 2))
            tables.append(A)
        words = [[z for s in word for z in (s, 0)] for word in product(signs, repeat=4)]
        for word in words + [[1]*8]:
            outputs = [apply(A, word) for A in tables]
            hits = sum(max(Counter(col).values()) for col in zip(*outputs))
            assert Fraction(hits, 32) == Fraction(5 if crossed else 4+2*(y0 == y1), 8)
    print("order 8, best mean exact hits, crossed 5/8, aligned 1/2 or 3/4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    small()
    replay({5: 2}, {0: -4}, "2", (14, 11, 16, 108864))
    replay({i: 2*(-1)**i for i in range(8, 16)}, {0: 300}, "1.005", (1, 0, 8, 12288))
    scatter()
