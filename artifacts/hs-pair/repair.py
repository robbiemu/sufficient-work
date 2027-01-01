"""Run python3 -B artifacts/hs-pair/repair.py (Python 3.10+).

Finite checks for repair.md. Supply predictions directly, use dense linear
maps and Python CRT setup/decoding, and take short prefixes of the panel
schedule. No asymptotic sample size, cost, discovery or signing claim.
"""

from itertools import combinations, product
from math import prod


def W(y, j):
    return (-1)**(y & j).bit_count()


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def match(P, c):
    """P is a list of columns. Inspect an entire Gram row only on detection."""
    n = len(P)
    I = list(range(n))
    powers = []
    while I:
        for k in range(c):
            v = [(j+1)**k for j in I]
            u = [dot(row, v) for row in zip(*(P[j] for j in I))]
            hits = [j for j, a in zip(I, v) if dot(P[j], u) != n*a]
            if hits:
                i = hits[0]
                j = next(j for j in I if j != i and dot(P[i], P[j]))
                I.remove(i)
                I.remove(j)
                powers.append(k)
                break
        else:
            break
    assert len(powers) <= c
    assert all(dot(P[i], P[j]) == 0 for i, j in combinations(I, 2))
    return I, powers


def corruptions():
    J = range(4)
    A = [[W(y, j) for y in J] for j in J]
    count = cancellations = survivors = 0
    for h in range(3):
        for holes in combinations(J, h):
            for masks in product(range(1, 16), repeat=h):
                P = A.copy()
                for j, mask in zip(holes, masks):
                    P[j] = [a*W(1 << y, mask) for y, a in enumerate(A[j])]
                I, powers = match(P, 2)
                assert len(powers) <= len(set(holes)-set(I))
                count += 1
                cancellations += 1 in powers
                survivors += bool(set(holes).intersection(I))
    assert (count, cancellations, survivors) == (1411, 24, 482)
    # Swap columns 0 and 1 at row 1 only. Every off-diagonal row sum vanishes.
    P = [a.copy() for a in A]
    P[0][1], P[1][1] = P[1][1], P[0][1]
    assert match(P, 2) == ([], [1, 0])
    print("cases", count, "need first power", cancellations, "with false survivors", survivors)


def crt(width, bound):
    q = []
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)[:width]:
        a = p
        while a <= 2*bound:
            a *= p
        q.append(a)
    assert len(q) == width
    Q = prod(q)
    units = [(Q//a)*pow(Q//a, -1, a) for a in q]

    def decode(value):
        return [(value+a//2) % a-a//2 for a in q]

    return units, decode


def extend(B):
    n = len(B)
    return [row+[n*(y == z)-dot(row, other) for z, other in enumerate(B)]
            for y, row in enumerate(B)]


def dense(L, Y, X, rn):
    """Sum singleton products from scratch, including the proposed next row."""
    n = len(L)

    def contribution(a, b):
        mean_sum = dot(a, b)
        diffs = [n*x*y-mean_sum for x, y in zip(a, b)]
        return sum(prod(rn+s*diffs[y] for y in Y+[z]) for z in X for s in (-1, 1))
    return [sum(contribution(a, b) for b in zip(*L)) for a in zip(*L)]


def cleared(G, part, previous, size, n, rn):
    return sum(prod(rn+s*(n*f-G) for f in previous)*(rn*size+s*(n*part-size*G))
               for s in (-1, 1))


def columns(L, units, decode):
    """One CRT residue per i. Apply L and its transpose by dense arithmetic."""
    n = len(L)
    packed = [dot(row, units) for row in L]

    def score(Ys, Xs, rn):
        Y, X = Ys[0], Xs[0]
        value = sum(cleared(dot(packed, col), sum(packed[y]*col[y] for y in X),
                            [packed[y]*col[y] for y in Y], len(X), n, rn)
                    for col in zip(*L))
        actual = decode(value)
        assert actual == dense(L, Y, X, rn)
        return [sum(actual)]
    return score


def slopes(rows, codes, kept, units, decode):
    """One CRT residue per slope. Keep products unreduced until the final sum."""
    n = len(rows[0])

    def pack(values):
        return dot(units, values)

    def bits(labels):
        return [[pack(v >> k & 1 for v in group) for k in range((n-1).bit_length())]
                for group in zip(*labels)]

    keep = [pack(j in I for I in kept) for j in range(n)]
    packed_codes = bits(codes)
    B = [[h*prod(1-2*a*b for a, b in zip(x, c)) for c, h in zip(packed_codes, keep)]
         for x in bits(rows)]
    L = extend(B)

    def masks(sets):
        return [pack(y in X for X in sets) for y in range(n)]

    def score(Ys, Xs, rn):
        X = masks(Xs)
        previous = [masks([[z] for z in step]) for step in zip(*Ys)]
        total = 0
        for a, b in product(zip(*L), repeat=2):
            f = [u*v for u, v in zip(a, b)]
            total += cleared(sum(f), dot(X, f), [dot(m, f) for m in previous],
                             len(Xs[0]), n, rn)
        return decode(total)
    return score


def bisect(n, large, steps):
    c = 2
    R = 8*(2*c)**4*32*c*c
    bound = 8*n**3*(2*R*n)**(steps+1)
    K = range(1 if large else n*n)
    J = range(n)
    rows = [[y ^ (k % n) for y in J] for k in K]
    codes = [list(J) for k in K]
    # A duplicate can leave a false survivor. A swap passes all Gram tests.
    for k, code in enumerate(codes):
        if k % 3 == 0:
            code[:2] = [1, 2]
        elif k % 3 == 1:
            code[0] = 1
        else:
            code[-2], code[-1] = code[-1], code[-2]
        assert sum(code[j] != j for j in J) <= c
    tables, kept, panels = [], [], [[] for k in K]
    for x, code in zip(rows, codes):
        P = [[W(y, j) for y in x] for j in code]
        I, _ = match(P, c)
        kept.append(I)
        tables.append(extend([[P[j][y]*(j in I) for j in J] for y in J]))
        E = [row[n:] for row in tables[-1]]
        assert all(E[y][y] == n-len(I) for y in J)
        assert all(dot(E[y], E[z]) == n*E[y][z] for y in J for z in J)
    if large:
        score = columns(tables[0], *crt(2*n, bound))
    else:
        score = slopes(rows, codes, kept, *crt(len(K), bound))
    potential = [8*n*n for k in K]
    for _ in range(steps):
        Xs = [J for k in K]
        while len(Xs[0]) > 1:
            h = len(Xs[0])//2
            parts = [[X[:h] for X in Xs], [X[h:] for X in Xs]]
            scores = []
            for sets in parts:
                actual = score(panels, sets, R*n)
                expected = [sum(dense(L, Y, X, R*n)) for L, Y, X in zip(tables, panels, sets)]
                assert actual == expected and all(0 < v <= bound for v in actual)
                scores.append(actual)
            if 2*h == n:
                assert all(a+b == R*n*n*v for a, b, v in zip(*scores, potential))
            Xs = [parts[scores[1][k] < scores[0][k]][k] for k in K]
        potential = list(map(min, *scores))
        for Y, X in zip(panels, Xs):
            Y.append(X[0])
    for x, code, I, Y in zip(rows, codes, kept, panels):
        faulty = {j for j in I if any(W(x[y], j) != W(x[y], code[j]) for y in Y)}
        assert faulty == {j for j in I if code[j] != j}
        assert len(faulty)+n-len(I) <= 3*c
    paths = sorted(set(map(tuple, panels)))
    assert large or len(paths) > 1
    print("N", n, "slopes", len(K), "panel prefixes", paths)


def switched():
    D = range(64)
    holes = {32, 34, 36, 38}

    def raw(x, j):
        return W(x, j)*(-1 if j in holes and x & 6 == 6 else 1)

    A = [[raw(x, j)*raw(1, j)*raw(x, 1)*raw(1, 1) for x in D] for j in D]
    assert all(dot(a, b) == 0 for a, b in combinations(A, 2))

    def frequency(col, y):
        return next(mu for mu in range(4)
                    if all(col[4*y+a] == W(a, mu)*col[4*y] for a in range(4)))

    slopes = [[frequency(col, y) for y in range(16)] for col in A]
    assert {j for j in D if len(set(slopes[j])) > 1} == holes
    assert [slopes[j][0] for j in sorted(holes)] == [1, 3, 1, 3]
    for j in holes:
        mu = slopes[j][0]
        assert slopes[j] == [mu ^ (2*(y % 2)) for y in range(16)]
        g4 = [sum(W(a, mu)*A[j][4*y+a] for a in range(4)) for y in range(16)]
        assert all(v % 4 == 0 for v in g4)
        residual = [a-W(x, mu)*g4[x//4]//4 for x, a in enumerate(A[j])]
        assert residual == [a*(x//4 % 2) for x, a in enumerate(A[j])]
        regular = [A[i] for i in D if i not in holes and slopes[i][0] == mu ^ 2]
        assert len(regular) == 14 and all(dot(residual, u) == 0 for u in regular)
        assert dot(residual, residual) == 32
        assert 64*max(map(abs, residual))**2 == (16-len(regular))*dot(residual, residual)
    print("d 64 switched", sorted(holes), "two per slope, residual squared 32")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    corruptions()
    bisect(8, True, 4)
    bisect(4, False, 4)
    switched()
