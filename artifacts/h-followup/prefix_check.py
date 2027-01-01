"""Check the width-1024 panel example with integer signs and packed Gram tests."""

from itertools import combinations, product

N_BITS = 10
D = 1 << N_BITS
FULL = D - 1
EVEN = 0b0101010101
ODD = FULL ^ EVEN


def sign(a, y):
    return (-1) ** ((a & y).bit_count() % 2)


def check():
    targets = [1 << i | 1 << j for i, j in product(range(0, 10, 2), range(1, 10, 2))]
    active = [y for y in range(D) if sign(EVEN, y) == sign(ODD, y) == 1]
    assert len(active) == 256 and len(targets) == 25
    for t in targets:
        assert len({y & ~t for y in active}) == len(active)

    # ln(2) is between 0.69 and 0.70, and ln(4d) = 12 ln(2).
    assert 65**2 * 100 < 512 * 12 * 69 < 512 * 12 * 70 < 66**2 * 100
    mask = {y: sign(y >> 2 & EVEN, y >> 3) for y in active}
    assert {abs(sum(sign(row, y) * mask[y] for y in active)) for row in range(D)} == {16}

    t = targets[0]
    groups = {v: [y for y in active if mask[y] * sign(t, y) == v] for v in (1, -1)}
    fixed = groups[1][:95] + groups[-1][:95]
    assert fixed[0] == 0
    # Probe inactive members of each fixed nonanchor fiber to test aliasing.
    probes = [(t, y ^ t) for y in fixed[1:]]
    probes += [(row, y) for row in targets if row != t for y in active[1:]]
    flipped = {y & ~t for y in groups[-1][95:]}

    def entry(row, y):
        return sign(row, y) * (-1 if row & t == t and y & ~t in flipped else 1)

    assert all(entry(row, y) == sign(row, y) for row, y in probes)
    assert sum(entry(t, y) * mask[y] for y in active) == 66
    assert sum(sign(t, y) * mask[y] for y in fixed) == 0
    for v in (1, -1):
        extra = fixed + [groups[v][95]]
        unavoidable = abs(sum(sign(t, y) * mask[y] for y in extra))
        assert unavoidable + len(active) - len(extra) == 66
    balanced = groups[1][:96] + groups[-1][:96]
    assert sum(sign(t, y) * mask[y] for y in balanced) == 0
    assert len(active) - len(balanced) == 64
    assert (len(balanced) - 1) * len(targets) == 4775
    assert len(active) - 1 + N_BITS == 265

    rows = [sum((entry(row, y) < 0) << y for y in range(D)) for row in range(D)]
    assert rows[0] == 0 and all(row & 1 == 0 for row in rows)
    assert all((a ^ b).bit_count() == D // 2 for a, b in combinations(rows, 2))
    negatives = [y for y in active[1:] if entry(FULL, y) != sign(FULL, y)]
    witness = negatives[0]
    recovered = sum(1 << j for j in range(N_BITS)
                    if entry(FULL ^ (1 << j), witness) == sign(FULL ^ (1 << j), witness))
    assert recovered == t and {y & ~recovered for y in negatives} == flipped
    print("Walsh peak 16, switched target 66, all 523776 row pairs orthogonal")
    print("Panel optimum on Walsh 4775, exterior recovery at most 265 probes")


if __name__ == "__main__":
    check()
