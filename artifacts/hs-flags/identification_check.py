"""Small exact checks for identification.md. Run with python3 -B.

Check the selected outer equations with honest order-eight inner tables,
then the effect of duplicating the two-point output at a larger width.
The independent-block checks are separate. This avoids relying on any
asymptotic code or diagonal choices in small dimensions.
"""

from functools import cache
from itertools import combinations, product
from math import prod, sumprod

from comparison_check import check_table, rank_lower, skew, transposed, walsh


def outer(active):
    q = 8
    W = [[walsh(i, j) for j in range(q)] for i in range(q)]
    S = skew(q)
    slots = list(product(range(8), range(2), range(2)))
    mask = (range(4), range(2), range(2, 4), range(q))
    cols = [(r, c, b, j) for r, c, b in slots for j in mask[r % 4]]
    rows = []
    block_rows = 0

    def place(coefficients, indices=range(q)):
        nonlocal block_rows
        block_rows += 1
        for i in indices:
            row = []
            for r, c, b, j in cols:
                sign, H = coefficients.get((r, c), ((-1)**b, W))
                row.append(sign * H[i][j])
            rows.append(row)

    for k in range(-1, 16):
        # Baseline and single-pair reversals need opposite slot signs.
        block_rows += 1
        for i in range(q):
            rows.append([(-1)**(b + (2*r+c == k))*W[i][j] for r, c, b, j in cols])
    for r in range(8):
        place({(r, 0): (1, W), (r, 1): (-1, W)})
    for group in range(2):
        w, a, b, p = range(group*4, group*4+4)
        J = [0, 1, 4, 2] if group == active else [0, 1, 2, 6]
        J.extend(j for j in range(q) if j not in J)
        H = [[row[j] for j in J] for row in W]
        check_table(H)
        place({(w, 0): (1, H)}, range(4))
        place({(w, 0): (1, W), (a, 0): (-1, W), (b, 0): (-1, W)})
        place({(p, 0): (1, S), (p, 1): (1, transposed(S)),
               (a, 0): (-1, W), (a, 1): (-1, W)})
    assert block_rows == 31 and len(slots) == 32
    for group in range(2):
        w = [1, 0, -1, 0] if group == active else [0, 0, 1, -1]
        p = [sumprod(row[:2], w[:2]) for row in W]
        assert p == [int(group == active)]*q
        regs = [w, w[:2]+[0, 0], [0, 0]+w[2:], p]
        basis = [regs[r % 4][j]*(r//4 == group) for r, _, _, j in cols]
        assert not any(sumprod(row, basis) for row in rows)
    assert rank_lower(rows) == len(cols)-2
    return len(rows), len(cols)


def dilute():
    q, loss = 2048, 4
    errors = q // 16
    # Unscaled amplitude 1 gives a valid length witness on the active side.
    # For any pair of amplitudes at most one, both w,a,b triples contribute
    # at most 8*8. A signal at or below twice threshold cannot qualify.
    assert 8*q >= q and 64 + 8*q/16**2 < q/loss
    assert 8*q-errors > errors
    # Many signals can cancel on a coordinate, so do not rely on one bit.
    V = list(product((-1, 1), repeat=4))
    # A row sign change preserves (1). Nothing forces a positive entry.
    oriented = [tuple(-row[0]*x for x in row) for row in V]
    assert {sumprod(row, (1, 0, 0, 0)) for row in oriented} == {-1}
    worst = 16
    for v in product(range(-3, 4), repeat=4):
        norm = sumprod(v, v)
        if norm:
            image = [sumprod(s, v) for s in V]
            assert sumprod(image, image) == 16*norm
            worst = min(worst, sum(16*x*x >= norm for x in image))
    assert worst >= 8
    return worst


@cache
def depth(tables):
    if len(tables) == 1:
        return 0
    return 1 + min(max(depth(tuple(row for row in tables if row[i] == val))
                       for val in (-1, 1)) for i in range(4)
                   if len({row[i] for row in tables}) == 2)


def diagonal():
    H = tuple(row for row in product((-1, 1), repeat=4) if prod(row) == -1)
    assert depth(H) == 3
    # Each pair has probes to either copy. Any two survivors can replace
    # the diagonal pair without changing answers to either copy.
    prefixes = 0
    for length in range(9):
        for probes in combinations(range(8), length):
            for answers in {tuple(row[i % 4] for i in probes) for row in H}:
                left = tuple(row for row in H
                             if tuple(row[i % 4] for i in probes) == answers)
                assert depth(left) >= 3-length
                for a, b in product(left, repeat=2):
                    assert tuple((a+b)[i] for i in probes) == answers
                prefixes += 1
    return prefixes


if __name__ == "__main__":
    print("selected shapes", [outer(i) for i in range(2)])
    print("minimum public-code hits out of 16", dilute())
    print("diagonal probes and replies", diagonal())
