"""Exact finite checks. Run python3 -B artifacts/hs-pair/scramble.py."""

from collections import Counter
from itertools import product


def W(i, j):
    return 1 - 2*((i & j).bit_count() & 1)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def pack(word):
    return sum((s < 0) << i for i, s in enumerate(word))


def table(F, layout):
    """layout[g][p] gives (y, u, sigma). Row order is (p, a)."""
    G, H, n = len(F), len(F[0]), len(F[0][0])
    for group in layout:
        assert sorted((y, u) for y, u, _ in group) == list(product(range(n), range(H)))
    M = []
    for p, a in product(range(n*H), range(G)):
        row = []
        for g in range(G):
            y, u, sigma = layout[g][p]
            for h in range(H):
                row.extend(W(a, g)*sigma*W(u, h)*v for v in F[g][h][y])
        assert len(row) == G*H*n and set(row) <= {-1, 1}
        assert all(dot(row, r) == 0 for r in M)
        M.append(row)
    return list(map(pack, M))


def group_word(factors, positions, signs):
    """Keep x and w scaled by n so the outer sum gives raw M s."""
    H, n = len(factors), len(factors[0])
    x = [[dot(row, signs[h*n:(h+1)*n]) for row in F]
         for h, F in enumerate(factors)]
    assert all(dot(v, v) == n*n for v in x)
    copies = sum(n in map(abs, v) for v in x)
    w = [sigma*sum(W(u, h)*x[h][y] for h in range(H))
         for y, u, sigma in positions]
    for y in range(n):
        energy = sum(z*z for z, (r, _, _) in zip(w, positions) if r == y)
        assert energy == H*sum(v[y]**2 for v in x)
        if copies == H:
            assert energy == H*n*n*sum(bool(v[y]) for v in x)
    return pack(signs), w, copies


def check(M, groups):
    G, d = len(groups), len(M)
    signs = sum(bits << (g*(d//G)) for g, (bits, _, _) in enumerate(groups))
    raw = [d - 2*(row ^ signs).bit_count() for row in M]
    loads = []
    for p, v in enumerate(zip(*(w for _, w, _ in groups))):
        out = raw[G*p:G*(p+1)]
        assert out == [sum(W(a, g)*z for g, z in enumerate(v)) for a in range(G)]
        loads.append(dot(v, v))
        assert dot(out, out) == G*loads[-1]
    # Divide the raw peak by sqrt(d) and the loads by d to normalize.
    assert sum(loads) == d*d//G and max(loads) <= max(map(abs, raw))**2
    return max(map(abs, raw)), loads


def exhaust(shift):
    # G=H=2, n=B=4, L=1. The second partition is shifted by one for the cycle.
    F = tuple(tuple(W(y, j) for j in range(4)) for y in range(4))
    layout = [[(*divmod((p + g*shift) % 8, 2), 1) for p in range(8)]
              for g in range(2)]
    M = table([[F, F]]*2, layout)
    words = [[group_word([F, F], group, s) for s in product((1, -1), repeat=8)]
             for group in layout]
    peaks, copy_peaks, flat = Counter(), Counter(), Counter()
    for left, right in product(*words):
        peak, loads = check(M, (left, right))
        peaks[peak] += 1
        if peak == 4:
            flat[left[2], right[2]] += 1
        if left[2] == right[2] == 2:
            copy_peaks[peak] += 1
            assert max(loads) >= (2 if shift else 1)*16
    assert sum(peaks.values()) == 65536 and sum(copy_peaks.values()) == 4096
    assert min(peaks) == 4 and min(copy_peaks) == (8 if shift else 4)
    if shift:
        assert flat == {(2, 0): 128, (0, 2): 128, (0, 0): 128}
        # A signed sum of four rows divided by two is itself a sign word.
        bent = (1, 1, 1, -1)
        assert [dot(bent, col) for col in zip(*F)] == [2*s for s in bent]
        groups = [group_word([F, F], group, bent*2) for group in layout]
        assert check(M, groups) == (4, [16]*8)
    else:
        assert flat == {(2, 2): 384, (0, 0): 512}
    print("shift", shift, "minimum normalized peak, copies", min(copy_peaks)//4,
          "all", min(peaks)//4, "flat masks by copies per group", dict(flat))


def weighted_tail():
    # L=2. Mix copies and four-row sums on column-signed private tables.
    G, H, n = 4, 2, 4
    F = [[[[W(y, j)*W(g ^ h, j) for j in range(n)] for y in range(n)]
          for h in range(H)] for g in range(G)]
    layout = [[(*divmod(((2*g+1)*p+g) % 8, H), W(g, p)) for p in range(8)]
              for g in range(G)]
    M = table(F, layout)
    choices = ((0, 0), (0, 1), (1, None), (None, None))
    masks = []
    for factors, labels in zip(F, choices):
        s = []
        for A, y in zip(factors, labels):
            if y is None:
                s.extend(dot(col, (1, 1, 1, -1))//2 for col in zip(*A))
            else:
                s.extend(A[y])
        assert set(s) <= {-1, 1}
        masks.append(s)
    groups = [group_word(*args) for args in zip(F, layout, masks)]
    _, loads = check(M, groups)
    assert loads == [116, 20, 4, 36, 4, 36, 20, 20]

    # Count exceedances and their squared mass over all group signs.
    # For each fixed p, multiplying by any Walsh row permutes those signs.
    signs = list(product((1, -1), repeat=G))
    hits = mass = 0
    for v, load in zip(zip(*(w for _, w, _ in groups)), loads):
        tail = [dot(v, s) for s in signs if abs(dot(v, s)) > 8]
        hits += len(tail)
        mass += dot(tail, tail)
        assert dot(tail, tail) >= len(signs)*max(0, load - 8**2)
    direct = []
    for s in signs:
        bits = pack([a*z for a, mask in zip(s, masks) for z in mask])
        out = [len(M) - 2*(r ^ bits).bit_count() for r in M]
        direct.extend(z for z in out if abs(z) > 8)
    assert (len(direct), dot(direct, direct)) == (G*hits, G*mass) == (64, 9984)
    print("16 group signings, raw magnitude > 8, count", G*hits, "squared mass", G*mass)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exhaust(0)
    exhaust(1)
    weighted_tail()
