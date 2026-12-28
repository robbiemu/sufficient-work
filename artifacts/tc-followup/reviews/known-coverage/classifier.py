"""Check the finite ranking orbit, fixed ambient coordinates and binary32 reductions."""

from itertools import combinations, permutations
from math import isqrt
from struct import pack, unpack


D = 1 << 22
DEN = 1 << 34
R = DEN // D
ELL = DEN // 64
DELTA = DEN // 128
RANKS = tuple(range(1, 65))


def f32(x):
    return unpack(">f", pack(">f", x))[0]


def squares(n, width):
    # Each bit has designated coordinates shared by all rows and levels.
    assert 0 <= n < 1 << width
    out = tuple(((n >> i) & 1) << (i//2) for i in range(width) for _ in range(1+i%2))
    assert sum(v*v for v in out) == n
    return out


def variable(k):
    first = 3*8*k
    return (first, *squares(R**2-first**2, 25))


def fixed_parts(i):
    a = 2*i + (D//128 if i <= 16 else 0)
    remaining = D**2 - a**2 - (a//2)**2 - 2*(D//128)**2 - 2*(D//64)**2 - 1
    h = isqrt(remaining)
    axes = [0, 0]
    axes[int(i > 16)] = (-1)**i*h
    private = [0]*64
    private[i-1] = D//64
    tail = (*axes, *squares(remaining-h*h, 23), *private, D//128)
    return a*R, (-a//2)*R, tuple(v*R for v in tail)


def slots(marked):
    assert len(marked) <= 14
    low = iter(range(1, 17))
    high = iter(range(81, 97))
    return [81-r if r not in marked else next(low if r <= 32 else high) for r in RANKS]


def check_classifier():
    variable_rows = {k: variable(k) for k in range(1, 97)}
    rows = {i: fixed_parts(i) for i in RANKS}
    head_order = sorted(RANKS, key=lambda i: -rows[i][0])
    assert head_order == [*range(16, 0, -1), *range(64, 16, -1)]
    for i, j in zip(head_order, head_order[1:]):
        a, b = rows[i][0], rows[j][0]
        assert a*a*(b*b+DELTA**2) > b*b*(a*a+DELTA**2)

    # At a signed input the multiplier 2 and the zero-logit loss derivative
    # cancel the input sign. The gradient blocks are H_i, A_i and e_i theta^T.
    for sign in (-1, 1):
        label = (1-sign)//2
        assert sign*2*(0.5-label) == 1
    assert (DEN//2)**2 + 2*DEN**2 == (3*DEN//2)**2
    binary_checks = 0
    for i, (a, first, tail) in rows.items():
        assert tail[-65:-1] == tuple(ELL if j == i else 0 for j in RANKS)
        for k, v in variable_rows.items():
            A = (first, *v, *tail)
            # The only nonzero theta coordinate and A gradient are at the star.
            assert A[-1]*ELL == DELTA*ELL
            assert ((a*a+DELTA**2) + sum(x*x for x in A) + ELL**2) == DEN**2
            assert all(f32(x/DEN) == x/DEN for x in (a, DELTA, ELL, *A))
            terms = (f32(a/(2*DEN)), f32(A[0]/DEN), f32(A[1]/DEN))
            level = k/(1 << 30)
            for p, q, r in permutations(terms):
                dot = f32(f32(p+q)+r)
                assert dot == f32(p+f32(q+r)) == 3*level/2
                assert f32(dot/1.5) == level
                binary_checks += 1
    print("Finite classifier rows and slots", len(rows), len(variable_rows), "binary32 term permutations", binary_checks)

    # Without the stride, a small residual can disappear before cancellation.
    half = rows[1][0]/(2*DEN)
    assert f32(f32(half+3/DEN)-half) == 0 and 3/DEN > 0
    print("Unit-stride control at ID 1 and level 1 loses the positive dot in one reduction order")

    for r, s in combinations(RANKS, 2):
        for marks in (set(), {r}, {s}, {r, s}):
            others = [u for u in RANKS if u not in (r, s)]
            for mark_set in (marks, marks | set(others[-(14-len(marks)) :])):
                assignment = slots(mark_set)
                assert len(set(assignment)) == 64
                flipped = assignment[r-1] < assignment[s-1]
                assert flipped == ((r <= 32 and r in marks) or (s > 32 and s in marks))
    examples = (
        (53, 508, {3, 4, 8, 12, 16, 41, 49, 53, 57, 61}),
        (46, 506, {4, 8, 12, 16, 20, 24, 33, 37, 53, 57, 61}),
        (40, 508, {4, 8, 12, 16, 20, 32, 33, 37, 41, 45, 49, 53}),
        (33, 507, {4, 8, 16, 20, 24, 28, 32, 33, 34, 37, 41, 45, 49}),
        (27, 510, {8, 16, 20, 24, 28, 31, 32, 33, 34, 37, 38, 41, 45, 49}),
    )
    baseline = slots(set())
    for bin_sum, distance, marks in examples:
        levels = slots(marks)
        ws = [max(r-1, 64-r) for r in marks]
        assert sum((w-32)//4 for w in ws) == bin_sum
        a = sum(r <= 32 for r in marks)
        assert sum(ws)-a*(len(marks)-a) == distance == sum(p < q for p, q in combinations(levels, 2))
        assert {r for r in RANKS if levels[r-1] != baseline[r-1]} == marks
        # Right multiplication adds ell times a chosen private row of S.
        # Variable coordinates are absent from theta and from the row support of S.
        norm_squared = 0
        for r, i in enumerate(head_order):
            _, first, tail = rows[i]
            old = (first, *variable_rows[baseline[r]], *tail)
            new = (first, *variable_rows[levels[r]], *tail)
            diff = [y-x for x, y in zip(old, new)]
            private = set(range(len(old)-65, len(old)-1))
            active = {j for j, d in enumerate(diff) if d}
            assert active <= set(range(1, 1+len(variable_rows[1])))
            assert private.isdisjoint(active | {0, 1}) and len(old)-1 not in active
            assert old[len(old)-65+i-1] == ELL
            assert (old != new) == (r+1 in marks)
            norm_squared += sum(d*d for d in diff)
        assert norm_squared * (1 << 24) <= ELL**2
    for x, y in combinations(variable_rows.values(), 2):
        assert sum((a-b)**2 for a, b in zip(x, y)) <= 4*R**2
    assert 64*4*R**2*(1 << 24) == ELL**2
    print("Every pair checked with all four marked statuses and extremal padding. Five class witnesses reproduce 508 506 508 507 510 inversions.")
    print("Fixed forward observations, changed marked replies and direct shear bound 2^-12 checked")
