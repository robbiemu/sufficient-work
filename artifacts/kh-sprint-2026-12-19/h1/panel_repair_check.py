"""A full matching for the order-256 replay and a post-panel column test."""

from math import log, sqrt

from panels_check import (
    D,
    T,
    bent,
    character,
    column_probe,
    grow,
    lift,
    walsh,
    check_table,
)


def replay():
    C = [[character(v, c) * bent(c) for c in range(16)] for v in range(16)]
    fixed = {T: lift(C)[T]}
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
        fixed.update((x, B[x]) for x in supplied)
    A = walsh(D)
    assert len(fixed) == 34

    def fits(x, r):
        y = column_probe(x)
        return B[r][y] == A[x][y]

    bad = {x for x in range(D) if not fits(x, x)}
    assert len(bad) == 15 and bad.isdisjoint(fixed)
    for x in (162, 177):
        assert {r for r in bad if fits(x, r) and fits(r, x)} == {178}
    cycles = (
        (174, 177, 175),
        (162, 178),
        (163, 170),
        (166, 182),
        (167, 171),
        (176, 185),
        (183, 187),
    )
    moved = [x for cycle in cycles for x in cycle]
    assert set(moved) == bad and len(moved) == len(bad)
    out = B[:]
    for cycle in cycles:
        for x, r in zip(cycle, cycle[1:] + cycle[:1]):
            out[x] = B[r]
    assert check_table(out, fixed, range(D)) == 0
    assert column_probe(174) == 142 and B[174][142] == -1 and out[174][142] == 1
    s = [character(T, y) * bent(y % 16) * bent(y // 16) for y in range(D)]
    baseline = max(abs(sum(u * v for u, v in zip(row, s))) for row in A)
    score = sum(x * y for x, y in zip(out[T], s))
    assert (
        baseline == 16 and score == 64 and baseline < sqrt(2 * D * log(4 * D)) < score
    )
    print(
        "moved, swaps, errors, original peak, violating score",
        len(bad),
        8,
        0,
        baseline,
        score,
    )
    assert sum(A[x][32] for x in fixed) == 32
    assert sum(out[x][32] for x in fixed) == 0
    negative = {x for x in range(D) if x not in fixed and A[x][32] < 0}
    assert len(negative) == 127
    assert {x for x in negative if column_probe(x) == 32} == {32}
    assert sum(out[x][32] == 1 for x in negative) == 16
    left = len(negative) - 1 - 111
    assert -32 + 2 * left < 0
    print("column 32, remaining negative slots, maximum sum", left, -32 + 2 * left)


if __name__ == "__main__":
    replay()
