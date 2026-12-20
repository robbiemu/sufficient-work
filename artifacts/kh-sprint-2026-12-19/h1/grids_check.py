"""Small bitstream checks for the hidden grids. Python standard library."""

from collections import Counter
from itertools import combinations
from random import Random

L = 8
rng = Random(8803)
stats = Counter()


def h(s):
    assert 1 << (s.bit_length() - 1) == s
    return s.bit_length() - 1


def field(i, w):
    assert 0 <= i < 1 << w
    return format(i, "0%db" % w)


def mul(x, y):
    return tuple(a * b for a, b in zip(x, y))


def proj(x):
    return tuple(x[0] * a for a in x)


def dist(x, y):
    return sum(a != b for a, b in zip(x, y))


def errors(B, Z):
    return [(i, j) for i, x in enumerate(B) for j, a in enumerate(x) if a != Z[i][j]]


def orthogonal(B):
    return all(dist(x, y) * 2 == len(B) for x, y in combinations(B, 2))


def nearest(Z):
    n = len(Z)

    def search(rows, budget):
        i = len(rows)
        if i == n:
            return rows
        for t in range(budget + 1):
            for J in combinations(range(n), t):
                x = tuple(-b if j in J else b for j, b in enumerate(Z[i]))
                if all(2 * dist(x, y) == n for y in rows):
                    B = search(rows + (x,), budget - t)
                    if B is not None:
                        return B

    B = search((), (n - 1) // 2)
    assert B is not None
    return B


def binary(B):
    S = {proj(x) for x in B}
    return any(all(proj(mul(x, mul(B[0], y))) in S for x in B) for y in B[1:])


def partition(s, w):
    perm = rng.sample(range(s), s)
    return sorted(sorted(perm[i : i + w]) for i in range(0, s, w))


def assemble(P, Q, children):
    R, C = len(P), len(Q)
    B = [[0] * (R * C) for _ in range(R * C)]
    F, G = children[:R], children[R:]
    for a, row_ids in enumerate(P):
        for c, J in enumerate(Q):
            for b, i in enumerate(row_ids):
                for j, y in enumerate(J):
                    B[i][y] = F[a][b][c] * G[c][a][j]
    return tuple(map(tuple, B))


def generate(s, shape=None):
    if s <= L:
        row_ids, J = rng.sample(range(s), s), rng.sample(range(s), s)
        u, v = rng.choices((-1, 1), k=s), rng.choices((-1, 1), k=s)
        return tuple(
            tuple(u[i] * v[j] * (-1) ** ((i & j).bit_count() % 2) for j in J) for i in row_ids
        ), None
    R, C = shape or (4, 4)
    assert R * C == s
    P, Q = partition(s, C), partition(s, R)
    mats, wits = zip(*(generate(t) for t in [C] * R + [R] * C))
    return assemble(P, Q, mats), (P, Q, wits)


def extract(M, P, Q, u, v):
    F = [
        tuple(tuple(M[i][J[v]] * M[row_ids[u]][J[v]] for J in Q) for i in row_ids) for row_ids in P
    ]
    G = [tuple(tuple(M[row_ids[u]][j] for j in J) for row_ids in P) for J in Q]
    return F + G


def columns(sample):
    groups = {}
    for j, x in enumerate(zip(*sample)):
        groups.setdefault(proj(x), []).append(j)
    return sorted(groups.values())


def encode(B, Z, witness):
    s = len(B)
    D = len(errors(B, Z))
    H = h(s)
    if 2 * D < s:
        return ""
    if s <= L:
        return "".join("1" + field(i, H) + field(j, H) for i, j in errors(B, Z)) + "0"
    P, Q, wits = witness
    R, C = len(P), len(Q)
    g, k = h(R), h(C)
    message = field(R - 1, H)
    t = 2 * k + 4
    for trial in range(100):
        T = rng.choices(rng.choice(P), k=t)
        sample = [B[i] for i in T]
        edits = errors(sample, [Z[i] for i in T])
        if columns(sample) == Q and len(edits) * s <= 4 * t * D:
            break
    else:
        raise AssertionError("no separating sample")
    message += "".join(field(i, H) for i in T)
    message += "".join("1" + field(i, t.bit_length()) + field(j, H) for i, j in edits) + "0"
    J = min(Q, key=lambda J: sum(B[i][j] != Z[i][j] for j in J for i in range(s)))
    message += field(Q.index(J), k)
    bad = {i for i in range(s) if 8 * sum(B[i][j] != Z[i][j] for j in J) >= R}
    assert len(bad) * s <= 8 * D
    stats["marked_rows"] += len(bad)
    stats["unmarked_rows"] += s - len(bad)
    for row_ids in P:
        leader = min(set(row_ids) - bad, default=min(row_ids))
        for i in sorted(bad.intersection(row_ids)):
            message += "1" + field(i, H) + field(leader, H)
    message += "0"
    # Test the expected radii and select one shared pair of anchors.
    first = second = 0
    best = None
    for u in range(C):
        for v in range(R):
            targets, centers = (extract(M, P, Q, u, v) for M in (B, Z))
            e = [len(errors(X, Y)) for X, Y in zip(targets, centers)]
            f = sum(e[:R]) * R
            gsum = sum(e[R:]) * C
            first += gsum
            second += f
            score = (k * k + 2 * (H + 1)) * f + (g * g + 2 * (H + 1)) * gsum
            if best is None or score < best[0]:
                best = (score, u, v, targets, centers)
    assert first == s * D and second <= 2 * s * D
    assert H * H - g * g - 2 * k * k >= H * k / 2
    _, u, v, targets, centers = best
    assert assemble(P, Q, targets) == B
    message += field(u, k) + field(v, g)
    for idx, (X, Y, wit) in enumerate(zip(targets, centers, wits)):
        child = encode(X, Y, wit)
        if child:
            message += "1" + field(idx, H) + child
    return message + "0"


def decode(Z, bits):
    s = len(Z)
    H = h(s)

    def bit():
        return int(next(bits))

    def read(w):
        return int("".join(next(bits) for _ in range(w)), 2)

    if s <= L:
        B = list(map(list, Z))
        while bit():
            i, j = read(H), read(H)
            B[i][j] *= -1
        B = tuple(map(tuple, B))
        assert orthogonal(B)
        return B
    R = read(H) + 1
    C = s // R
    g, k = h(R), h(C)
    t = 2 * k + 4
    sample = [list(Z[read(H)]) for _ in range(t)]
    while bit():
        i, j = read(t.bit_length()), read(H)
        sample[i][j] *= -1
    Q = columns(sample)
    assert len(Q) == C and all(len(J) == R for J in Q)
    J = Q[read(k)]
    bad = {}
    while bit():
        i, idx = read(H), read(H)
        bad[i] = idx
    groups = {}
    for i in range(s):
        if i in bad:
            continue
        for lead in groups:
            m = sum(Z[i][j] != Z[lead][j] for j in J)
            if 4 * min(m, R - m) < R:
                groups[lead].append(i)
                break
        else:
            groups[i] = [i]
    for i, idx in bad.items():
        groups.setdefault(idx, []).append(i)
    P = sorted(sorted(row_ids) for row_ids in groups.values())
    assert len(P) == R and all(len(row_ids) == C for row_ids in P)
    u, v = read(k), read(g)
    children = extract(Z, P, Q, u, v)
    waiting = set(range(R + C))
    while bit():
        i = read(H)
        waiting.remove(i)
        children[i] = decode(children[i], bits)
    for i in waiting:
        children[i] = nearest(children[i])
    stats["inactive_children"] += len(waiting)
    stats["grids"] += 1
    return assemble(P, Q, children)


def check(B, witness, rate):
    Z = tuple(tuple(-x if rng.random() < rate else x for x in row) for row in B)
    assert orthogonal(B)
    message = encode(B, Z, witness)
    bits = iter(message)
    out = decode(Z, bits) if message else nearest(Z)
    assert out == B and next(bits, None) is None
    stats["cases"] += 1


if __name__ == "__main__":
    B, wit = generate(64, (8, 8))
    assert not binary(B) and not binary(tuple(zip(*B)))
    print("first 8 x 8 grid: no common binary product on either axis")
    check(B, wit, 0.06)
    for shape, count, rates in [
        ((8, 8), 10, (0.02, 0.08, 0.35)),
        ((8, 2), 12, (0.10, 0.16, 0.44)),
        ((16, 2), 5, (0.29, 0.42)),
        ((16, 8), 2, (0.21, 0.35)),
    ]:
        for t in range(count):
            B, wit = generate(shape[0] * shape[1], shape)
            check(B, wit, rates[t % len(rates)])
    print(dict(sorted(stats.items())))
