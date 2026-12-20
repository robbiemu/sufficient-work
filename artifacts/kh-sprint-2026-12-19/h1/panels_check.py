"""Small exact checks of paired loads and a two-panel completion."""

from math import log, sqrt


def character(x, y):
    return 1 - 2 * (bin(x & y).count("1") % 2)


def walsh(n):
    return [[character(x, y) for y in range(n)] for x in range(n)]


def twice_potential(mask):
    # Use base 2 with repeat coefficient 1/2. The split estimate
    # 1-2^(-z) <= z/2 also holds with this rational choice.
    m = sum(bool(mask & (0x1111 << y)) for y in range(4))
    return (2 + bin(mask).count("1") - m) << m


def check_loads():
    cells = range(1 << 16)
    psi = [twice_potential(m) for m in cells]
    meta = []
    for u in range(1, 4):
        for b in range(2):
            rows = sum(15 << (4 * x) for x in range(4) if character(u, x) == (-1) ** b)
            left = rows & (0x1111 | (0x1111 << u))
            right = rows ^ left
            next_step = [
                rows & (15 << (4 * x)) for x in range(4) if rows & (15 << (4 * x))
            ]
            meta.append((left, right, *next_step))
    checked = 0
    for m in cells:
        # X is the bin mean of psi/2, minus 1. For bin number n,
        # the scaled value A = 2*n*X equals sum(psi) - 2*n.
        a = sum(psi[m & (0x1111 << y)] for y in range(4)) - 8
        total = 0
        for left, right, row0, row1 in meta:
            b = psi[m & left] + psi[m & right] - 4
            total += b
            c = psi[m & row0] + psi[m & row1] - 4
            # c/4 <= b/4 + (b/4)^2 / 2
            assert 8 * c <= 8 * b + b * b
            checked += 1
        # total/24 <= a/8 + (a/8)^2 / 2
        assert 16 * total <= 48 * a + 3 * a * a
        checked += 1
    print("exact conditional inequalities", checked)


D = 256
T = 128


def bent(x):
    return character(x & 3, x >> 2)


def column_probe(x):
    return x ^ ((x & 3) << 4)


def lift(C):
    n = len(C)
    assert n in (16, 32, 64)
    A = walsh(D)
    for v in range(n):
        for y in range(D):
            A[T + v][y] = character(T, y) * C[v][y % n]
    return A


def check_table(A, fixed, supplied):
    assert all(x == 1 for x in A[0]) and all(row[0] == 1 for row in A)
    codes = [sum((x < 0) << i for i, x in enumerate(row)) for row in A]
    assert all(
        bin(a ^ b).count("1") == D // 2 for i, a in enumerate(codes) for b in codes[:i]
    )
    assert all(A[x] == row for x, row in fixed.items())
    wrong = [
        x for x in range(D) if A[x][column_probe(x)] != character(x, column_probe(x))
    ]
    assert not set(wrong).intersection(supplied)
    return len(wrong)


def grow(C, committed, h=2):
    n = len(C)
    tags = [set() for _ in range(n)]
    tags[0].add(0)
    for v in range(n):
        y = column_probe(T + v)
        tags[y % n].add((y // n) % h)
    assert all(len(t) <= h // 2 for t in tags)
    G = []
    for tag in tags:
        # Order two, prescribed marks are all in the plus part of row 1.
        b = next(iter(tag), 0)
        G.append([[1, 1], [(-1) ** b, -((-1) ** b)]])
    out = [[0] * (n * h) for _ in range(n * h)]
    for b in range(h):
        B = C if b == 0 else walsh(n)
        for v in range(n):
            for c in range(n):
                for j in range(h):
                    out[b * n + v][j * n + c] = B[v][c] * G[c][b][j]
    for v in range(n):
        if T + v not in committed:
            out[v], out[n + v] = out[n + v], out[v]
    return out


def replay():
    s = [character(T, y) * bent(y % 16) * bent(y // 16) for y in range(D)]
    baseline = max(abs(sum(u * v for u, v in zip(row, s))) for row in walsh(D))
    C = [[character(v, c) * bent(c) for c in range(16)] for v in range(16)]
    initial = lift(C)
    w = initial[T]
    score = sum(x * y for x, y in zip(w, s))
    cutoff = sqrt(2 * D * log(4 * D))
    assert baseline == 16 and score == 64 and baseline < cutoff < score
    print("Walsh peak, cutoff and fixed target", baseline, round(cutoff, 3), score)
    fixed = {T: w}
    errors = [check_table(initial, fixed, fixed)]
    for i in range(2):
        panel = (
            (T + 1, T + 15, 64)
            if i == 0
            else (T + 16 + (fixed[T + 15][13] < 0), T + 31, 96)
        )
        n = len(C)
        C = grow(C, fixed)
        B = lift(C)
        supplied = set(fixed) | set(panel) | set(range(T, T + n))
        errors.append(check_table(B, fixed, supplied))
        fixed.update((x, B[x]) for x in supplied)
        print("panel", panel, "committed", len(fixed))
    print("omitted disagreements", errors)


if __name__ == "__main__":
    check_loads()
    replay()
