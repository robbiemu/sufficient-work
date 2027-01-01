"""Run python3 -B artifacts/hs-flags/lift_check.py with Python 3.10+.

Exact component checks with small constants. The graphs are finite examples.
No asymptotic expander, compiler, energy padding or raw flag solver is run.
"""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def peak(v):
    return max(map(abs, v))


def check_slice(v, z, target):
    # First n rows of Walsh(2n), columns [0,n/2) and [n,3n/2).
    n = len(v)
    cols = [*range(n//2), *range(n, n+n//2)]
    terms = [(c, a) for c, a in zip(cols, v, strict=True) if a]
    for r in range(n):
        assert sum((-a if (r & c).bit_count() % 2 else a) for c, a in terms) == 0
    assert dot(z, v) == target


def packed_seed(matrix):
    n = len(matrix)
    p = 4*(n.bit_length()-1)
    degree = max(sum(map(abs, row)) for row in matrix)
    base = 1 << (8*n*degree**(2*p)).bit_length()
    unit = base**(n-1)

    def power(v, steps):
        for _ in range(steps):
            v = [dot(row, v) for row in matrix]
        return v

    def floor_ratio(a, b):
        lo, hi = -base**n, base**n
        assert lo*b <= a < hi*b
        while hi-lo > 1:
            mid = (lo+hi)//2
            if mid*b <= a:
                lo = mid
            else:
                hi = mid
        return lo

    packed = power([base**i for i in range(n)], 2*p)
    # Independent reference for every partial trace, by column norms.
    columns = [power([int(i == j) for j in range(n)], p) for i in range(n)]
    norms = [dot(v, v) for v in columns]
    indices = range(n)
    wrong = 0
    while len(indices) > 1:
        half = len(indices)//2
        halves = indices[:half], indices[half:]
        traces = []
        for block in halves:
            total = sum(packed[i]*base**(n-1-i) for i in block)
            rounded = floor_ratio(2*total+unit, 2*unit)
            trace = rounded-base*floor_ratio(rounded, base)
            assert trace == sum(norms[i] for i in block)
            wrong += total//unit % base != trace  # Negative lower digits.
            traces.append(trace)
        indices = halves[traces[1] > traces[0]]
    i, = indices
    assert n*norms[i] >= sum(norms)
    return [1 if a >= 0 else -1 for a in columns[i]], wrong


def check_subtotal():
    n = 16
    x = [(-1)**i.bit_count() for i in range(n)]
    # All magnitudes are one. At lambda=1 a clear difference reports +1.
    # On opposite signs, corrupting that one forced set creates a conflict.
    # Prefer +1 in conflicts, then mirror the selected unordered reading.
    cut = [(i, j) for i, j in combinations(range(n), 2) if x[i] != x[j]]
    star = [edge for edge in cut if edge[0] == 0]
    assert len(star) == 8 and len(cut) == 64
    for k in range(9):
        matrix = [[a*b for b in x] for a in x]
        for i, j in star[:k]:
            matrix[i][j] = matrix[j][i] = 1
        z, wrong = packed_seed(matrix)
        subtotal = dot(z, x)
        assert abs(subtotal) == (16 if k < 8 else 14)
        target = F(n, 4)  # a=1/2 and all n positions active.
        v = [a*target/subtotal for a in x]
        assert peak(v) <= 1
        check_slice(v, z, target)
    assert wrong == 5
    print("star flips, absolute subtotal, wrong traces with floor", k, abs(subtotal), wrong)
    # Flipping the entire cut erases the correlation.
    z, _ = packed_seed([[1]*n for _ in x])
    assert dot(z, x) == 0


def average(rows, v):
    return [sum((v[j] for j in row), F(0))/len(row) for row in rows]


def check_dual():
    # Nine nonvertical lines and one vertical line over F3.
    rows = [tuple(3*x+(a*x+b) % 3 for x in range(3))
            for a, b in product(range(3), repeat=2)] + [(0, 1, 2)]
    assert min(len(set(r+s)) for r, s in combinations(rows, 2)) == 5
    # h=1, D=3, loss=1/6. Check primal certificates on all signed axes.
    for i, sign in product(range(10), (-1, 1)):
        w = [sign if j in rows[i] else 0 for j in range(9)]
        image = average(rows, w)
        assert peak([sign*(i == j)-a for j, a in enumerate(image)]) == F(1, 3)

    cols = [[i for i, row in enumerate(rows) if j in row] for j in range(9)]
    nulls = 0
    for y in product((-1, 0, 1), repeat=10):
        mass = sum(map(abs, y))
        moved = sum(abs(sum(y[i] for i in col)) for col in cols)
        # Clear the denominator in ||B^T y||_1 >= peak(y) - 4 loss ||y||_1.
        assert moved >= 3*peak(y)-2*mass
        if mass and not moved:
            assert mass == 6
            nulls += 1
    # This dual vector rules out exact transport of the first axis.
    y = (1, 1, 1, -1, -1, -1, 0, 0, 0, 0)
    assert all(sum(y[i] for i in col) == 0 for col in cols)
    assert nulls == 6
    print("ternary dual vectors, nonzero cancellations", 3**10, nulls)


def graph(m, q, modulus):
    def multiply(a, b):
        v = 0
        while b:
            if b & 1:
                v ^= a
            b >>= 1
            a <<= 1
            if a & q:
                a ^= modulus
        return v

    field = range(q)
    assert all(sorted(multiply(a, x) for x in field) == list(field) for a in range(1, q))
    rows = []
    for i in range(m):
        a, b, c = i//(q*q), (i//q) % q, i % q
        rows.append([q*x + (multiply(multiply(a, x) ^ b, x) ^ c) for x in field])
    masks = [sum(1 << j for j in row) for row in rows]
    assert max((r & s).bit_count() for r, s in combinations(masks, 2)) == 2
    return rows


def check_weighted_dual(rows):
    # h=2, D=16. Pair overlap <=2 costs at most j(j-1) repeats for
    # j<=4, so loss=3/16 works. Count before division by the degree.
    head = [(0, 128), (272, -64)]
    tail = [(288, -3), (304, -2), (320, -1)]
    support = set(rows[0]) | set(rows[272])
    repeated = 64*(32-len(support))
    assert repeated == 128 <= 3*(128+64)
    entering = 0
    for block in (tail[:2], tail[2:]):
        hits = [len(support.intersection(rows[i])) for i, _ in block]
        assert sum(hits) <= 12
        entering += dot(hits, [abs(a) for _, a in block])
    moved = [sum(a for i, a in head+tail if j in rows[i]) for j in range(256)]
    inside = sum(abs(moved[j]) for j in support)
    assert inside == 16*192-2*repeated-entering == 2804
    assert sum(map(abs, moved)) == 2888 >= 16*192-12*198


L = 16
TAU = F(1, 32)
GRID = tuple(i*TAU for i in range(-32, 33))


def psi(graphs, levels):
    v = levels[-1]
    for rows, u in zip(reversed(graphs), reversed(levels[:-1]), strict=True):
        v = [a+L*b for a, b in zip(u, average(rows, v), strict=True)]
    return v


@cache
def read_grid(u, t, repeats, flips):
    # T=1. Set all gray bits. Flip only at lambda=-1.
    bits = []
    for lam in GRID:
        value = abs(u-lam*t)/2
        assert value <= 1
        votes = [value > TAU]*repeats
        if lam == -1 and flips:
            assert value >= 2*TAU and flips <= repeats
            votes[:flips] = [False]*flips
        bits.append(2*sum(votes) > repeats)  # Ties clear.
    return tuple(bits)


def decode(bits):
    # Use only the replies. Choose the middle of the first clear run.
    if all(bits):
        return F(0)
    start = bits.index(False)
    stop = (bits+(True,)).index(True, start)
    return GRID[(start+stop-1)//2]


def estimates(levels, t, errors):
    n = len(levels[0])
    return [[decode(read_grid(u, t, n//len(row), errors.get((j, i), 0)))
             for i, u in enumerate(row)] for j, row in enumerate(levels)]


def check_update():
    sizes = 512, 256, 64
    graphs = graph(512, 16, 0b10011), graph(256, 8, 0b1011)
    check_weighted_dual(graphs[0])
    z = [0]*512
    z[1], z[257] = 1, -1
    target = F(1, 2)
    t = F(-1)
    levels = [[F(0)]*m for m in sizes]
    levels[0] = [t*a/4 for a in z]
    y = psi(graphs, levels)
    check_slice(y, z, t*target)
    v = [a/t for a in y]
    # b=0, r=1. Two wrong bits can spoil both longer levels.
    assert [512//m for m in sizes] == [1, 2, 8]
    guesses = estimates(levels, t, {(0, 0): 1, (1, 0): 1})
    center = psi(graphs, guesses)
    residual = [a-b for a, b in zip(v, center, strict=True)]
    assert peak(residual) == 2
    # Walsh forces every kernel pair to sum to zero. No kernel point
    # can even lie within ordinary peak distance < 3/2 of this center.
    assert center[0]+center[256] == -3

    # Certify the next promise. The decoder never receives these corrections.
    corrected = []
    carry = [F(0)]*512
    for j, m in enumerate(sizes):
        error = [a/t-b for a, b in zip(levels[j], guesses[j], strict=True)]
        if j < len(graphs):
            assert error == [1]+[0]*(m-1)
            w = [F(i in graphs[j][0]) for i in range(sizes[j+1])]
            moved = average(graphs[j], w)
            error = [a-b for a, b in zip(error, moved, strict=True)]
        else:
            assert not any(error)
            w = []
        corrected.append([a+b/L for a, b in zip(error, carry, strict=True)])
        carry = w
    peaks = list(map(peak, corrected))
    assert peaks == [F(1, 8), F(1, 4), F(1, 16)]
    assert psi(graphs, corrected) == residual
    print("ordinary peak, coefficient peaks", peak(residual), *peaks)

    # At r=1/2 choose a different witness with t=1 on the same slice.
    next_levels = [[2*a for a in row] for row in corrected]
    next_levels[0][2] += F(1, 8)
    next_levels[0][258] -= F(1, 8)
    assert max(map(peak, next_levels)) <= 1
    step = psi(graphs, next_levels)
    shifted = [a+b/2 for a, b in zip(center, step, strict=True)]
    assert shifted != v
    check_slice(shifted, z, target)
    assert estimates(next_levels, F(1), {}) == next_levels
    # The shortest level is safe strictly below four corruptions.
    assert decode(read_grid(F(0), t, 8, 3)) == 0
    assert decode(read_grid(F(0), t, 8, 4)) == -1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_subtotal()
    check_dual()
    check_update()
