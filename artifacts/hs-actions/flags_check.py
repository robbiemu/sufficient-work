"""Run python3 -B artifacts/hs-actions/flags_check.py (Python 3.10+).

Exact finite checks of shifts, relative signs and affine refinement. Generate
only the inspected flags of each fixed hidden vector. No compiler or solver.
"""

from fractions import Fraction as F
from functools import cache


K, Q = 11, 64
N = 1 << K
T, D = 2, 64
TAU = F(1, D)
GRID = tuple(F(j, D) for j in range(D+1))
AFFINE = tuple(F(j, D) for j in range(-T*D, T*D+1))


def multiply(x, y):
    """GF(64) modulo X^6 + X + 1."""
    v = 0
    while y:
        if y & 1:
            v ^= x
        y >>= 1
        x <<= 1
        if x & Q:
            x ^= Q+3
    return v


def shifts():
    counts = [0]*N
    for a in range(Q):
        row = [multiply(a, b) for b in range(Q)]
        assert not a or sorted(row) == list(range(Q))
        for b in range(Q):
            s = 0
            for j in range(K):
                s |= (b & 1) << j
                b = row[b]
            counts[s] += 1
    moves = [s for s, count in enumerate(counts) if count]
    # Walsh transform the multiset before discarding multiplicities.
    for j in range(K):
        bit = 1 << j
        for i in range(N):
            if not i & bit:
                x, y = counts[i], counts[i+bit]
                counts[i], counts[i+bit] = x+y, x-y
    bias = F(max(map(abs, counts[1:])), Q*Q)
    assert counts[0] == Q*Q and bias <= F(K-1, Q)
    print('n shifts distinct max_bias', N, Q*Q, len(moves), bias)
    return moves


def flag(x, gray):
    return abs(x) > TAU if gray else abs(x) >= 2*TAU


@cache
def pair_flags(x, y, gray):
    return tuple(tuple(flag((a-s*lam*b)/2, gray)
                       for a, b in ((x, y), (y, x)) for lam in GRID)
                 for s in (1, -1))


def relations(bits):
    return [s for s, row in zip((1, -1), bits, strict=True) if not all(row)]


def recover(active, moves, read):
    unseen = {i for i, bit in enumerate(active) if bit}
    parts = []
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        signs = {root: 1}
        queue = [root]
        for i in queue:
            for shift in moves:
                j = i ^ shift
                if j in unseen:
                    unseen.remove(j)
                    relative, = relations(read(i, j))
                    signs[j] = signs[i]*relative
                    queue.append(j)
        parts.append(signs)
    largest = max(parts, key=len)
    return [largest.get(i, 0) for i in range(N)], sorted(map(len, parts))


def in_kernel(v):
    # Even rows and initial N columns of W_(2N) act on adjacent pair sums
    # by two copies of W_(N/2). Normalization leaves the kernel unchanged.
    return all(a == -b for a, b in zip(v[::2], v[1::2], strict=True))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def check_support(pairs, moves):
    x = []
    for j in range(N//2):
        a = F((4, -6, 7, -13, 16, -16)[j % 6], 16) if j in pairs else F(0)
        x.extend((a, -a))
    assert in_kernel(x) and all(F(1, 4) <= abs(a) <= 1 for a in x if a)
    active = [flag(a/8, False) for a in x]
    assert active == [flag(a/8, True) for a in x] == list(map(bool, x))

    def read(i, j):
        # The two extreme gray answers sandwich all sets of clear slots.
        lo, hi = (pair_flags(x[i], x[j], gray) for gray in (False, True))
        assert relations(lo) == relations(hi) == [1 if x[i]*x[j] > 0 else -1]
        return lo if i & 1 else hi

    z, sizes = recover(active, moves, read)
    size = sum(active)
    assert size >= N//2 and 2*sizes[-1] > size
    assert abs(dot(z, x)) == sum(abs(a) for a, s in zip(x, z) if s) >= F(sizes[-1], 4)
    print('active components', size, sizes)
    return z, sizes


def clears(bits):
    return [lam for lam, bit in zip(AFFINE, bits, strict=True) if not bit]


@cache
def estimates(u, t):
    values = [(u-lam*t)/(2*T) for lam in AFFINE]
    possible, forced = (clears(flag(a, gray) for a in values) for gray in (False, True))
    assert forced and all(abs(lam-u/t) < 4*T*T*TAU for lam in possible)
    return possible[0], forced[-1]


def refine(z):
    m = F(dot(z, z), 4)
    # Perturb two active pairs in opposite directions along their signs.
    w = [0]*N
    i, j = [i for i in range(0, N, 2) if z[i]][:2]
    w[i], w[i+1], w[j], w[j+1] = z[i], -z[i], -z[j], z[j]
    assert in_kernel(z) and in_kernel(w) and dot(z, w) == 0
    prev = [F(s, 4) for s in z]
    assert in_kernel(prev) and dot(z, prev) == m > 0
    p, r = [F(0)]*N, F(1, 2)
    for step, t in enumerate(map(F, ('-1/2', '1/2', '-1', '1', '-3/4', '3/4'))):
        assert max(abs(a-b) for a, b in zip(p, prev)) <= r
        c = F(3, 4) if not step else F(1, 2) + (-1)**step*r/6
        v = [F(s, 4)+c*b for s, b in zip(z, w)]
        assert v != prev and in_kernel(v) and dot(z, v) == m > 0
        u = [(a-b)*t/r for a, b in zip(v, p)]
        assert F(1, T) <= abs(t) <= 1 and max(map(abs, u)) <= 1
        if not step:
            assert min(u) == -1 and max(u) == 1  # Both grid endpoints.
        p = [b+r*estimates(a, t)[step % 2] for a, b in zip(u, p)]
        r /= 2
        prev = v
        err = max(abs(a-b) for a, b in zip(p, v))
        assert err <= r
        print('t radius error', t, r, err)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for gray in (False, True):
        assert not flag(-TAU, gray) and flag(2*TAU, gray)
        assert flag(3*TAU/2, gray) == gray
        assert relations(pair_flags(4*TAU, -4*TAU, gray)) == [-1]
    # Below the separation condition both signs can have clear slots at zero.
    assert relations(pair_flags(3*TAU, 3*TAU, False)) == [1, -1]
    moves = shifts()
    pairs = set(range(N//2))
    for odd in (3, 17, 97, 451):
        check_support({odd*i % (N//2) for i in range(N//4)}, moves)
    # Keep pair zero but remove all its external neighbors.
    z, sizes = check_support((pairs - {s >> 1 for s in moves}) | {0}, moves)
    assert sizes == [2, 1068] and not z[0] and not z[1]
    refine(z)
