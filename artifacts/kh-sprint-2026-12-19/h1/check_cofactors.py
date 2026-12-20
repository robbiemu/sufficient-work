"""Exact small checks for cofactors.md. Run with python3 -B check_cofactors.py."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

D = 4
ALL = tuple(range(D))
CELLS = tuple(product(ALL, repeat=2))
WALSH = tuple(tuple((-1) ** ((i & j).bit_count()) for j in ALL) for i in ALL)
PERMS = {
    k: tuple(
        (p, (-1) ** sum(p[i] > p[j] for i in range(k) for j in range(i + 1, k)))
        for p in permutations(range(k))
    )
    for k in range(D + 1)
}


def det(table, rows=ALL, cols=ALL):
    """Leibniz determinant over integers."""
    value = 0
    for perm, sign in PERMS[len(rows)]:
        term = sign
        for k, i in enumerate(rows):
            term *= table[i][cols[perm[k]]]
        value += term
    return value


def cofactor(table, i, j):
    rows = tuple(t for t in ALL if t != i)
    cols = tuple(t for t in ALL if t != j)
    return (-1) ** (i + j) * det(table, rows, cols)


def moments(truth, flips, a, b):
    """Enumerate independent sample masks at p=a/b. Unsampled unchanged cells have no effect."""
    center = [list(row) for row in truth]
    for i, j in flips:
        center[i][j] *= -1
    # Compare det(C)/det(B) and d cof_ij(C)/det(B) with independent minor sums.
    det_truth = det(truth)
    assert abs(det_truth) == D ** (D // 2)
    expected = [1] + [truth[i][j] for i, j in CELLS]
    first = [0] * len(expected)
    second = [0] * len(expected)
    wrong = [0] * len(CELLS)
    for bits in product((0, 1), repeat=len(flips)):
        prob_num = a ** sum(bits) * (b - a) ** (len(bits) - sum(bits))
        scaled = [[v * a for v in row] for row in center]
        for bit, (i, j) in zip(bits, flips):
            if bit:
                scaled[i][j] -= 2 * b * center[i][j]
        # scaled = a C. Use the same denominator a^d det(B) everywhere.
        numerators = [det(scaled)] + [a * D * cofactor(scaled, i, j) for i, j in CELLS]
        for t, num in enumerate(numerators):
            first[t] += prob_num * num
            second[t] += prob_num * num**2
        for t, (i, j) in enumerate(CELLS):
            prediction = 1 if numerators[0] * numerators[t + 1] >= 0 else -1
            if prediction != truth[i][j]:
                wrong[t] += prob_num
    denom = a**D * det_truth
    prob_denom = b ** len(flips)
    assert first == [x * denom * prob_denom for x in expected]
    variances = [Fraction(v, denom**2 * prob_denom) - 1 for v in second]
    cell_var = Fraction(4 * (b - a), D**2 * a)
    for t, target in enumerate((None,) + CELLS):
        minor_sum = Fraction(0)
        for size in range(1, D + 1):
            for subset in combinations(flips, size):
                terms = subset if target is None else subset + (target,)
                rows = tuple(i for i, _ in terms)
                cols = tuple(j for _, j in terms)
                if len(set(rows)) == len(set(cols)) == len(terms):
                    minor_sum += cell_var**size * det(truth, rows, cols) ** 2
        assert variances[t] == minor_sum
    total_var = cell_var * len(flips)
    if total_var <= Fraction(4, 2**16):
        assert max(variances) <= 36 * total_var
        assert max(wrong) * 64 <= prob_denom
    return 2 ** len(flips)


def extend(partial, candidates):
    if len(partial) == D:
        yield partial
        return
    for row in candidates:
        orthogonal = tuple(x for x in candidates if sum(a * b for a, b in zip(row, x)) == 0)
        yield from extend(partial + (row,), orthogonal)


def greedy_height(family, erased):
    if len(family) <= 1:
        return 0
    choices = []
    for i, j in erased:
        yes = [x for x in family if x[i][j] == 1]
        no = [x for x in family if x[i][j] == -1]
        choices.append((min(len(yes), len(no)), (i, j), yes, no))
    minority, pivot, yes, no = max(choices)
    assert minority > 0
    rest = tuple(e for e in erased if e != pivot)
    return 1 + max(greedy_height(yes, rest), greedy_height(no, rest))


def main():
    masks = 0
    patterns = (
        ((0, 0),),
        tuple((0, i) for i in ALL),
        tuple((i, i) for i in ALL),
        tuple((i, j) for i, j in CELLS if (i + j) % 2 == 0),
        ((0, 0), (0, 1), (1, 0), (1, 2), (2, 3), (3, 3)),
    )
    for truth in (WALSH, tuple((-1,) * 4 if i == 0 else row for i, row in enumerate(WALSH))):
        for flips in patterns:
            for a, b in ((1, 4), (2, 3), (65535, 65536)):
                masks += moments(truth, flips, a, b)
    print(f"Exact determinant and 16 cofactor moments matched over {masks} weighted masks.")
    tables = tuple(extend((), tuple(product((-1, 1), repeat=D))))
    assert len(tables) == 768
    histogram = Counter(sum(t[i][j] != WALSH[i][j] for i, j in CELLS) for t in tables)
    assert min(k for k in histogram if k > 0) == D
    print("Distance histogram:", sorted(histogram.items()))
    for erased in patterns + (tuple((i, j) for i, j in CELLS if i < 2), CELLS):
        known = tuple(e for e in CELLS if e not in erased)
        family = tuple(t for t in tables if all(t[i][j] == WALSH[i][j] for i, j in known))
        height = greedy_height(family, erased)
        print(f"Erased {len(erased)} cells, {len(family)} completions, greedy depth {height}.")
        if erased == patterns[1]:
            assert (len(family), height) == (2, 1)


if __name__ == "__main__":
    main()
