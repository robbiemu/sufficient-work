"""Run python3 -B artifacts/hs-pair/cover.py (Python 3.10+).

Finite replay of cover.md on binary labels, with spaces stored explicitly.
Try every choice of 2s coordinates, split in increasing order. Every rank-2s
basis matrix has 2s independent columns. This family suffices here but lacks
the asymptotic size guarantee of the disperser.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations


def walsh(a):
    step = 1
    while step < len(a):
        for i in range(0, len(a), 2*step):
            for j in range(i, i+step):
                a[j], a[j+step] = a[j]+a[j+step], a[j]-a[j+step]
        step *= 2
    return a


def coordinates(V):
    """Enumerate a binary basis in subset order, for both Walsh uses."""
    points = [0]
    basis = []
    for x in V:
        if x not in points:
            basis.append(x)
            points += [x ^ y for y in points]
    assert sorted(points) == list(V)
    return points, basis


@cache
def add(V, W):
    return tuple(sorted({x ^ y for x in V for y in W}))


def cosets(S, V, minimum):
    left = set(S)
    while left:
        z = min(left)
        group = left.intersection(z ^ v for v in V)
        left -= group
        if len(group) >= minimum:
            yield z, group


def fiber(S, bits):
    bins = {0: []}
    for bit in bits:
        bins.update({k | bit: [] for k in bins})
    mask = sum(bits)
    for x in S:
        bins[x & mask].append(x)
    return tuple(min(bins.values(), key=len))


def exponent(x):
    h = 0
    while 1 << h < x:
        h += 1
    return h


def restore(S, V, m, r):
    reps = [z for z, _ in cosets(S, V, m/(4*r))]
    assert len(reps) <= 4*r*r
    diffs = {a ^ b for a, b in combinations(reps, 2)}
    # Deduplicate tuple prefixes producing the same extended space.
    layer = {V}
    yield V
    for _ in range(exponent(4*r)):
        layer = {add(W, (0, d)) for W in layer for d in diffs if d not in W}
        if not layer:
            return
        yield from layer


def shrink(S, W, m, u):
    h = exponent(Fraction(len(W), 2*u))
    if not h:
        yield W
        return
    points, _ = coordinates(W)
    for z, group in cosets(S, W, m):
        a = walsh([int(z ^ v in group) for v in points])
        heavy = [i for i, c in enumerate(a) if 2*abs(c) >= m]
        assert len(heavy)*m*m <= 4*u*len(W)
        for freq in combinations(heavy, h):
            kernel = tuple(sorted(v for i, v in enumerate(points)
                                  if all((i & f).bit_count() % 2 == 0 for f in freq)))
            if len(kernel) << h == len(W):  # independent constraints
                yield kernel


def discover(S, L, m, n, targets):
    """Use targets only for assertions and statistics."""
    r = Fraction(n, m)
    losses = set()
    shrunk = set()

    @cache
    def child(P, t, approximate):
        if len(P) < t:
            return ()
        if t == 1:
            return ((0,),)
        if t == 2:
            return tuple({(0, x ^ y) for x, y in combinations(P, 2)})

        u = r*t
        assert len(P) <= u
        picked = set()
        covered = set()
        candidates = sums(P, t, False)
        for V in sorted(candidates, key=lambda V: (len(V), V)):
            assert len(V) <= 8*r*u
            for _, group in cosets(P, V, t):
                if len(group-covered) >= t//2:
                    covered |= group
                    picked.add(V)
        assert len(picked) <= 2*r

        directions = []
        for index, T in enumerate(targets):
            part = T.intersection(P)
            if len(part) == t:
                U = {x ^ min(part) for x in part}
                directions.append(U)
                assert any(U.issubset(V) for V in candidates)
                assert any(len(U.intersection(V))*4*r >= t for V in picked)
                if not any(U.issubset(V) for V in picked):
                    losses.add((t, index, P))
        if approximate:
            return tuple(picked)

        exact = set()
        for W in {W for V in picked for W in restore(P, V, t, r)}:
            assert len(W) <= 64*r*r*u
            kernels = set(shrink(P, W, t, u))
            for U in directions:
                if U.issubset(W):
                    assert any(U.issubset(V) for V in kernels)
            for V in kernels:
                assert len(V) <= 2*u
                if len(V) < len(W):
                    shrunk.add((len(W), len(V)))
                exact.add(V)
        assert all(any(U.issubset(V) for V in exact) for U in directions)
        return tuple(exact)

    def sums(P, t, root):
        s = (t.bit_length()-1)//2

        @cache
        def side(H):
            return child(fiber(P, H), t >> s, root)

        result = set()
        for bits in combinations([1 << j for j in range(L)], 2*s):
            A, B = side(bits[:s]), side(bits[s:])
            result.update(add(V, W) for V in A for W in B)
        return result

    if m <= 2:
        return [(x, (0,), {x}) for x in sorted(S)], losses, shrunk
    cover = []
    for V in sorted(sums(tuple(sorted(S)), m, True), key=lambda V: (len(V), V)):
        assert len(V) <= 128*r**3*n
        for z, group in cosets(S, V, m/(4*r)**2):
            cover.append((z, V, group))
    return cover, losses, shrunk


def circuit(rows, cols, cover):
    left = set(cols)
    blocks = []
    for z, V, group in cover:
        assigned = left.intersection(group)
        if not assigned:
            continue
        left -= assigned
        points, basis = coordinates(V)
        slots = [z ^ v if z ^ v in assigned else None for v in points]
        indices = [sum(((x & b).bit_count() % 2) << i for i, b in enumerate(basis))
                   for x in rows]
        blocks.append((z, slots, indices))

    def apply(values):
        merged = dict.fromkeys(cols, 0)
        for col, value in zip(cols, values, strict=True):
            merged[col] += value
        out = [sum((-1)**(x & c).bit_count()*merged[c] for c in left) for x in rows]
        for z, slots, indices in blocks:
            a = walsh([merged.get(c, 0) for c in slots])
            for i, x in enumerate(rows):
                out[i] += (-1)**(x & z).bit_count()*a[indices[i]]
        return out

    return apply, len(blocks), len(left)


def boundary():
    plane = (4, 5, 6, 7)
    A, B = (fiber(plane, (bit,)) for bit in (1, 2))
    U, V = (0, A[0] ^ A[1]), (0, B[0] ^ B[1])
    assert add(U, V) == (0, 1, 2, 3) and add(U, U) == U
    assert len(fiber(plane[:-1], (1,))) == 1
    # With h=2 the seven nonzero characters vanishing on the direction
    # give seven distinct codimension-two kernels, all containing it.
    kernels = set(shrink(plane, tuple(range(32)), 4, 4))
    assert len(kernels) == 7
    assert all(len(K) == 8 and set(range(4)).issubset(K) for K in kernels)
    print("plane sum sizes", len(add(U, V)), len(add(U, U)), "two-frequency kernels", len(kernels))


def replay():
    # Three planes on the low four bits times five free bits, translated.
    targets = [{1024 ^ x for x in range(512) if not x & mask} for mask in (3, 6, 9)]
    plant = set.union(*targets)
    noise = {1536 ^ (x << 4) ^ (x*x % 15) for x in range(32)} | {13}
    cols = sorted(plant | noise) + sorted(plant)[:7]
    n = len(cols)
    # The initial unit rows already give the compact column coordinates.
    rows = [1 << i for i in range(11)] + [73*i % 2048 for i in range(n-11)]
    cover, losses, shrunk = discover(set(cols), 11, 128, n, targets)
    by_direction = {}
    for _, V, group in cover:
        by_direction.setdefault(V, set()).update(group)
    assert all(any(T <= group for group in by_direction.values()) for T in targets)
    # Follow the second half of each projection, paired with (4,8,16)
    # and then (4,8). Both combined maps have full rank on target 0.
    P = fiber(sorted(set(cols)), (32, 128, 256))
    Q = fiber(P, (16, 64))
    assert {(16, 0, P), (4, 0, Q)} <= losses
    assert (32, 16) in shrunk
    print("planted", len(plant), "noise", len(noise), "nested losses 16, 4",
          "shrunk", sorted(shrunk), "cover", len(cover))
    apply, blocks, direct = circuit(rows, cols, cover)
    assert blocks > 1 and direct == 1
    for j, col in enumerate(cols):
        assert apply([int(j == k) for k in range(n)]) == [
            (-1)**(x & col).bit_count() for x in rows]
    values = [i*i-113 for i in range(n)]
    assert apply(values) == [sum((-1)**(x & c).bit_count()*v for c, v in zip(cols, values))
                             for x in rows]
    print("order", n, "blocks", blocks, "direct", direct)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    boundary()
    replay()
