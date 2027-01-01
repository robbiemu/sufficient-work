"""Replay the small Walsh circuit examples with Python 3.12+ and no packages."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod


def walsh(y, x):
    return (-1) ** (x & y).bit_count()


def check_construction():
    """Build by copying and flipping, then compare with the binary label rule."""
    table = [[1, 1], [1, -1]]
    while len(table) < 2048:
        top = [row + row for row in table]
        bottom = [row + [-sign for sign in row] for row in table]
        table = top + bottom
        if len(table) == 4:
            assert table == H
    assert len(table) == 2048
    for i, row in enumerate(table):
        assert len(row) == 2048
        assert all(sign == walsh(i, j) for j, sign in enumerate(row))

    # The first two columns are the same before and after adding the path's dots.
    assert [table[i][:2] for i in (0, 1, 1608)] == [[1, 1], [1, -1], [1, 1]]
    dots = path(indices, indices)
    assert dots[:2] == [{0}, {0, 1}]
    for x, z, expected in [(0, 1, [0]), (1, 0, [0, 1])]:
        assert [int(table[i][x] != table[i][z]) for i in sorted(dots[x])] == expected
    print("All 2048 × 2048 signs agree with the binary rule. The two dot lists give 0 and 0, 1.")


def signed_rows(label):
    """Keep any subset of the label's 1s. Subtract rows with an odd number of 1s."""
    return [(row, (-1) ** row.bit_count()) for row in range(label + 1)
            if row & label == row]


def check_label_rule():
    # Check what each individual column contributes in the three illustrated cases.
    for n, label, kept in [(4, 3, {3}), (8, 3, {3, 7}), (1609, 1608, {1608})]:
        rows = signed_rows(label)
        assert len(rows) == 1 << label.bit_count()
        for x in range(n):
            copies = sum(sign * walsh(row, x) for row, sign in rows)
            assert copies == (len(rows) if x in kept else 0)

    # Start with the actual leading Walsh cut. Recover from signed outputs alone.
    n = 1609
    assert f"{n-1:b}" == "11001001000"
    inputs = [(13 * x % 35) - 17 for x in range(n)]
    outputs = [sum(walsh(y, x) * amount for x, amount in enumerate(inputs)) for y in range(n)]
    found = [0] * n
    for k in reversed(range(n)):
        rows = signed_rows(k)
        assert len(rows) == 1 << k.bit_count()
        assert all(sign == walsh(row, k) for row, sign in rows)
        total, remainder = divmod(sum(sign * outputs[row] for row, sign in rows), len(rows))
        assert remainder == 0
        found[k] = total - sum(found[x] for x in range(k+1, n) if x & k == k)
    assert found == inputs
    print("Checked the signed row choices at 4, 8 and 1609 columns and recovered all 1609 amounts.")


def det(rows):
    """Integer cofactor expansion, including the empty minor."""
    if not rows:
        return 1
    return sum((-1) ** j * a * det([r[:j] + r[j + 1:] for r in rows[1:]])
               for j, a in enumerate(rows[0]))


def minor(labels):
    return det([[walsh(y, x) for x in labels] for y in labels])


def inclusion_example(inputs):
    """Sum each group, scale the sums, then read across to get the endpoint."""
    labels = range(len(inputs))
    z = [[int(u & x == u) for u in labels] for x in labels]
    first = tuple(sum(z[x][u] * inputs[x] for x in labels) for u in labels)
    second = tuple((-2) ** u.bit_count() * first[u] for u in labels)
    outputs = tuple(sum(z[y][u] * second[u] for u in labels) for y in labels)
    return z, (inputs, first, second, outputs)


def recover(z, outputs):
    """Undo the three steps using just the known table and the endpoint."""
    scaled = []
    for i, output in enumerate(outputs):
        scaled.append(output - sum(z[i][j] * scaled[j] for j in range(i)))
    totals = [Fraction(s, (-2) ** i.bit_count()) for i, s in enumerate(scaled)]
    inputs = [0] * len(outputs)
    for j in reversed(range(len(outputs))):
        inputs[j] = totals[j] - sum(z[i][j] * inputs[i] for i in range(j+1, len(outputs)))
    return tuple(inputs)


def check_output_pairs(inputs, outputs):
    """The same three pairs isolate amounts at size three and mix in L3 at four."""
    total, r1, r2 = outputs[:3]
    left, right = Fraction(total - r1, 2), Fraction(total - r2, 2)
    average = Fraction(r1 + r2, 2)
    l0, l1, l2 = inputs[:3]
    l3 = inputs[3] if len(inputs) == 4 else 0
    assert (left, right, average) == (l1 + l3, l2 + l3, l0 - l3)
    assert average == total - left - right
    assert total - sum(inputs[1:]) == l0
    if len(inputs) == 4:
        assert outputs[3] - (total - 2*left - 2*right) == 4*l3


def check_inclusion():
    examples = [
        ((4, 1, 2), (7, 1, 2), (7, -2, -4), (7, 5, 3)),
        ((4, 1, 2, 3), (10, 4, 5, 3), (10, -8, -10, 12), (10, 2, 0, 4)),
        ((8, -1, -2), (5, -1, -2), (5, 2, 4), (5, 7, 9)),
    ]
    for stages in examples:
        inputs, sums, scaled, outputs = stages
        z, computed = inclusion_example(inputs)
        assert computed == stages
        assert outputs == tuple(sum(walsh(y, x) * v for x, v in enumerate(inputs))
                                for y in range(len(inputs)))
        check_output_pairs(inputs, outputs)
        assert recover(z, outputs) == inputs
        t, b, c = outputs[:3]
        assert (t-b, t-c) == (2*sums[1], 2*sums[2])
        if len(inputs) == 4:
            assert t - (t-b) - (t-c) == -8
            assert outputs[3] - (-8) == 4 * inputs[3] == scaled[3]
    for n in (3, 4):
        for values in product((-1, Fraction(1, 2), 0, 2), repeat=n):
            z, stages = inclusion_example(values)
            check_output_pairs(values, stages[-1])
            assert recover(z, stages[-1]) == values
    print("Checked the output pairs and recovered three worked inputs and 320 signed or fractional examples.")

    # One step along L7. Each new shared bit adds a copy of the old terms times -2.
    step = (0, 0, 0, 0, 0, 0, 0, 1)
    z, (_, _, scaled, outputs) = inclusion_example(step)
    terms = (1,)
    for i in (0, 1, 3, 7):
        assert tuple(s for s, bit in zip(scaled, z[i]) if bit) == terms
        assert sum(terms) == outputs[i] == walsh(i, 7)
        terms += tuple(-2 * s for s in terms)
    assert recover(z, outputs) == step
    print("Checked the L7 illustration and recovered one step along L7.")

    # The weighted sum for a cell depends only on the bits shared by its two labels.
    for shared in range(1609):
        subset, total = shared, 0
        while True:
            assert subset <= shared
            total += (-2) ** subset.bit_count()
            if subset == 0:
                break
            subset = (subset - 1) & shared
        assert total == walsh(shared, shared)
    print("Checked all 1609 shared bit patterns.")


indices = range(4)
H = [[walsh(y, x) for x in indices] for y in indices]
L = [('L', x) for x in indices]
R = [('R', y) for y in indices]
columns = dict(zip(L, zip(*H)))
columns.update({R[y]: tuple(int(y == i) for i in indices) for y in indices})


def circuits(n=4):
    # Keep the first n coordinates of the first n arrows of each color.
    assert 1 <= n <= len(indices)
    # Real independence is equivalent to a nonzero full-column-size minor.
    independent = set()
    result = set()
    for k in range(2*n + 1):
        for labels in combinations(L[:n] + R[:n], k):
            s = frozenset(labels)
            if any(det([[columns[c][i] for c in labels] for i in rows])
                   for rows in combinations(range(n), k)):
                independent.add(s)
            elif all(s - {c} in independent for c in s):
                result.add(s)
    return result


def transform(f):
    return tuple(sum(a * b for a, b in zip(row, f)) for row in H)


# Choose the cells before the input. Coordinates here are (row, column).
WATCHED = frozenset((i, j) for i in indices for j in indices if i % 2 == j // 2)


def cell_changes(inputs):
    """The change in each entry of H when we add (Hf) fᵀ."""
    return tuple(tuple(y * x for x in inputs) for y in transform(inputs))


def check_watches():
    assert all(sum(pos[axis] == i for pos in WATCHED) == 2
               for i in indices for axis in (0, 1))
    for weight, expected_out, expected_counts in [
        (1, (2, 0, 2, 0), (4, 4)),
        (-1, (0, 2, 0, 2), (0, 4)),
        (2, (3, -1, 3, -1), (4, 8)),
    ]:
        inputs = (1, weight, 0, 0)
        assert transform(inputs) == expected_out
        changes = cell_changes(inputs)
        green = {(i, j) for i in indices for j in indices if changes[i][j]}
        assert (len(green & WATCHED), len(green)) == expected_counts
    assert cell_changes((1, 1, 0, 0))[0] == (2, 2, 0, 0)
    print("The same eight dots catch 4 of 4, 0 of 4 and 4 of 8 changes.")


def support(f):
    return frozenset(c for c, a in zip(L + R, f + transform(f)) if a)


def missed(graph, family):
    edges = [(L[x], R[y]) for x in indices for y in graph[x]]
    return {s for s in family if not any(l in s and r in s for l, r in edges)}


def path(left, right):
    # Interleave left[0], right[0], left[1], right[1], ... without closing.
    graph = [set() for x in indices]
    for i, x in enumerate(left):
        graph[x].add(right[i])
        if i:
            graph[x].add(right[i - 1])
    return graph


def check_binary_identity(graph):
    B, C, E = {}, {}, {}
    for x, z in product(indices, repeat=2):
        t = [((x ^ z) & y).bit_count() % 2 for y in graph[x]]
        B[x, z] = prod(1 ^ u for u in t)
        C[x, z] = prod(t)
        E[x, z] = B[x, z] ^ C[x, z]
        assert E[x, z] == (1 if len(t) == 1 else 1 ^ t[0] ^ t[1])
    for x, z in product(indices, repeat=2):
        assert B[x, z] * B[z, x] == int(x == z)
        assert C[x, z] * C[z, x] == 0
        assert (E[x, z] * B[z, x]) ^ (C[x, z] * E[z, x]) == int(x == z)


def rank_limit(bits):
    """Count the building blocks for E and for B or C at this label width."""
    linear = 1 + bits
    quadratic = linear + comb(bits, 2)
    return linear, quadratic, 2 * linear * quadratic


def check_rank_limits():
    limits = [rank_limit(bits)[2] for bits in range(1, 13)]
    assert limits == [8, 24, 56, 110, 192, 308, 464, 666, 920, 1232, 1608, 2054]
    assert [b for b, bound in enumerate(limits, 1) if 2**b > bound] == [11, 12]
    assert rank_limit(10) == (11, 56, 1232)
    assert rank_limit(11) == (12, 67, 1608)
    print("At 11 bits the full table first exceeds the bound. Cuts of 1609 and 1610 both exceed 1608.")


def main():
    check_watches()
    check_construction()
    check_inclusion()
    check_label_rule()
    for n, expected in [(2, -2), (3, 4), (4, 16)]:
        assert minor(range(n)) == prod((-2) ** x.bit_count() for x in range(n)) == expected
    assert minor([0, 3]) == 0
    print("Leading determinants for n = 2, 3, 4 are -2, 4, 16. Labels {0, 3} give 0.")

    small = circuits(3)
    assert Counter(map(len, small)) == {3: 3, 4: 6}
    assert not missed(path(range(3), range(3)), small)
    print("On the 3-by-3 cut, L0 R0 L1 R1 L2 R2 covers all 9 circuits among 64 subsets.")

    family = circuits()
    sizes = Counter(map(len, family))
    assert sizes == {4: 12, 5: 8}
    plus, minus = (1, 1, 0, 0), (1, -1, 0, 0)
    assert transform(plus) == (2, 0, 2, 0) and support(plus) in family
    assert transform(minus) == (0, 2, 0, 2) and support(minus) in family
    print("20 circuits among 256 subsets, 12 of size four and 8 of size five.")
    print("L0 + L1 = 2R0 + 2R2 and L0 - L1 = 2R1 + 2R3 are circuits.")

    assert missed(path(indices, (1, 3, 0, 2)), family) == {support(plus)}
    assert not missed(path(indices, indices), family)
    paths = [path(a, b) for a, b in product(permutations(indices), repeat=2)]
    covers = sum(not missed(g, family) for g in paths)
    assert (covers, len(paths)) == (384, 576)
    print(f"{covers} of {len(paths)} alternating paths starting on the left cover all circuits.")

    units = [columns[r] for r in R]
    tests = {support(f) for f in units}
    for x, z in combinations(indices, 2):
        for sign in (-1, 1):
            tests.add(support(tuple(a + sign * b for a, b in zip(units[x], units[z]))))
    assert len(tests) == 16 and tests <= family
    example = ({0}, {1}, {0, 2}, {1, 2})
    f = (1, -1, -1, 1)
    assert not missed(example, tests) and transform(f) == (0, 0, 0, 4)
    assert missed(example, family) == {support(f)}
    print("The example passes all 16 tests but misses L0 - L1 - L2 + L3 = 4R3.")

    choices = list(combinations(indices, 1)) + list(combinations(indices, 2))
    passed = covered = 0
    for graph in product(choices, repeat=4):
        if not missed(graph, tests):
            passed += 1
            check_binary_identity(graph)
        if not missed(graph, family):
            covered += 1
    assert (len(choices) ** 4, passed, covered) == (10000, 3172, 2716)
    print(f"Of 10000 graphs with left degrees 1 or 2, {passed} pass the tests and binary identities.")
    print(f"{covered} cover all circuits.")

    check_rank_limits()
    assert all(x < 2**11 and walsh(0, x) == walsh(2048, x) for x in range(1609))
    print("Rows 0 and 2048 agree on columns 0 through 1608.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    main()
