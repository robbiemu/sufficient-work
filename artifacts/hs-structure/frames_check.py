"""Run python3 -B artifacts/hs-structure/frames_check.py (Python 3.10+).

Finite identities in frames.md with both partitions given. Use exhaustive
panel shifts, dense references and Python integer division. This skips the
sampler and signing walk and does not measure the charged operation count.
"""

from math import prod
from random import Random


T = range(16)
D = range(256)


def label(row, columns):
    return sum(1 << j for j in columns if row(j) != row(0))


def shifts(labels):
    return [u ^ labels[0] for u in labels
            if all(x ^ u ^ labels[0] in labels for x in labels)]


def strengthen(full, panel):
    # Rows are already separated. A nonconstant difference gives a witness.
    while True:
        labels = [x & panel for x in full]
        index = {x: i for i, x in enumerate(labels)}
        assert len(index) == len(T)
        for shift in shifts(labels):
            diffs = [x ^ full[index[u ^ shift]] for x, u in zip(full, labels)]
            bad = next((x ^ diffs[0] for x in diffs if x != diffs[0]), 0)
            if bad:
                panel |= bad & -bad
                break
        else:
            return panel, labels


def learn(groups, read):
    # Dephase the reference at column zero. For these small tables, score
    # columns directly on pairs rather than maintaining class counts.
    F = [[read(p, j) * read(p, 0) for j in T] for p in groups[0]]
    full = [label(row.__getitem__, T) for row in F]
    pairs = [x ^ y for i, x in enumerate(full) for y in full[:i]]
    panel = 1
    while pairs:
        j = max(T, key=lambda j: sum((x >> j) & 1 for x in pairs))
        panel |= 1 << j
        pairs = [x for x in pairs if not x & panel]
    panel, labels = strengthen(full, panel)
    columns = [j for j in T if panel >> j & 1]
    index = {x: i for i, x in enumerate(labels)}
    lookup = {tuple(sorted(x ^ u for x in labels)): u for u in labels}
    rows, signs = {}, []
    for g, group in enumerate(groups):
        seen = [label(lambda j: read(p, j), columns) for p in group]
        shift = seen[0] ^ lookup[tuple(sorted(x ^ seen[0] for x in seen))]
        for p, x in zip(group, seen, strict=True):
            rows[p] = g, index[x ^ shift], read(p, 0)
        p = group[0]
        _, i, a = rows[p]
        signs.append([a * read(p, j) * F[i][j] for j in T])
    return F, rows, signs


def recover(A, rows, cols):
    F, left, f = learn(rows, lambda p, b: A[p][cols[b][0]])
    G, right, g = learn(cols, lambda c, y: A[rows[y][0]][c])
    M = [[A[rows[y][0]][cols[b][0]] * f[y][b] * g[b][y] for b in T] for y in T]
    return F, left, M, right, G


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def codes(F, left, M, right, G):
    # Prime powers exceed twice a bound for all outputs, including cubics.
    q, primes = [], []
    p = 2
    while len(q) < len(D):
        if all(p % r for r in primes):
            primes.append(p)
            power = p
            while power <= 2 * len(D) * (6 * len(D))**3:
                power *= p
            q.append(power)
        p += 1
    Q = prod(q)
    L, N, alpha = [0]*16, [0]*16, 0
    for p, modulus in enumerate(q):
        base = Q // modulus
        E = base * pow(base, -1, modulus)
        y, i, a = left[p]
        L[i] += E
        N[y] += E
        alpha += a * E
    f = [dot(col, L) for col in zip(*F)]
    m = [dot(col, N) for col in zip(*M)]
    g = [dot(row, N) for row in G]
    C = [beta * alpha * f[b] * m[b] * g[v] for b, v, beta in (right[c] for c in D)]

    def decode(value):
        value %= Q
        return [(value + r//2) % r - r//2 for r in q]

    return C, decode


def check(A, factors):
    C, decode = codes(*factors)
    assert [decode(c) for c in C] == [list(col) for col in zip(*A)]

    def multiply(x):
        result = decode(dot(C, x))
        assert result == [dot(row, x) for row in A]
        return result

    multiply([1]*len(D))
    z = [j % 7 - 3 for j in D]
    multiply(z)

    def query(row):
        total = 0
        for b in (0, 2, 3, 6):
            x = sum((-1)**j * (j % 5 - 2 + z[j]*row[j]) for j in range(b, 256, 7))
            total += x**3 - 2*x**2 + 1
        return total

    assert decode(query(C)) == [query(row) for row in A]

    # discount.md (2), multiplied by 16 for h=1/4 and grid point s/4.
    def energy(x):
        v = [z[j]*x[j] for j in D]
        diag = dot(v, v)
        return sum((p % 5 - 2)*(a*a - diag) for p, a in enumerate(multiply(v)))

    s = [j % 9 - 4 for j in D]
    xi = [(-1)**j if abs(s[j]) < 4 else 0 for j in D]
    both = sum(energy([s[j] + b*xi[j] for j in D]) for b in (-1, 1))
    assert both == 2*(energy(s) + energy(xi))


def main():
    rng = Random(37)
    V = [[(-1)**(a & b).bit_count() for b in T] for a in T]
    U = [[V[a][b] * (-1 if a & 12 == 12 and b & 3 == 3 else 1) for b in T] for a in T]
    assert all(dot(row, prev) == 0 for i, row in enumerate(U) for prev in U[:i])
    full = [label(row.__getitem__, T) for row in U]
    panel = sum(1 << j for j in (0, 1, 2, 4, 8))
    initial = [x & panel for x in full]
    assert len(shifts(initial)) == 16
    assert all(initial[a ^ 4] == initial[a] ^ (1 << 4) for a in T)
    assert {U[a][3]*U[a ^ 4][3] for a in T} == {-1, 1}
    refined, labels = strengthen(full, panel)
    assert refined == panel | (1 << 3) and len(shifts(labels)) == 4

    def axis():
        order = rng.sample(D, len(D))
        groups = [[p for p in D if order[p]//16 == i] for i in rng.sample(T, 16)]
        return groups, [(*divmod(k, 16), rng.choice((-1, 1))) for k in order]

    rows, left = axis()
    cols, right = axis()
    eps = [[rng.choice((-1, 1)) for b in T] for y in T]
    A = [[r*c*U[a][b]*eps[y][b]*V[y][j] for b, j, c in right] for y, a, r in left]
    F, u, M, v, G = recover(A, rows, cols)
    check(A, (F, u, M, v, G))
    check(list(zip(*A)), (G, v, list(zip(*M)), u, F))
    print("t=16 panel shifts 16 -> 4; d=256 entries, products, cubic sums and (2) passed both ways")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
