"""Small checks for fingerprint_seed.md. Run with python3 -B fingerprint_seed_check.py."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from random import Random

from fingerprint_check import canonical, dot, random_matrix, span


def cells(a, seed):
    diag = seed >> (2 * a)
    mask = (1 << (2 * a)) - 1
    offset = seed & mask
    return [offset ^ u for u in span([(diag >> (a - 1 - j)) & mask for j in range(a)])]


def check_pairwise():
    total = 0
    for a in (1, 2, 3):
        count = 1 << (5 * a - 1)
        s = 1 << a
        hist = {(x, y): Counter() for x, y in combinations(range(s), 2)}
        for seed in range(count):
            values = cells(a, seed)
            for (x, y), h in hist.items():
                h[values[x], values[y]] += 1
        for h in hist.values():
            assert len(h) == s**4 and set(h.values()) == {count // s**4}
            total += 1
    print(f"uniform distinct-input pair distributions={total}")


def extract(bits):
    return tuple(i for i, j in zip(bits[::2], bits[1::2]) if i != j)


def check_extract():
    seen = Counter()
    for order in permutations(range(8)):
        bits = tuple(i >= 4 for i in order)
        stable = tuple(sorted(order, key=lambda i: i >= 4))
        seen[stable, bits] += 1
    assert len(seen) == 24**2 * 70 and set(seen.values()) == {1}
    hist = defaultdict(Counter)
    for ones in combinations(range(12), 6):
        values = extract(tuple(i in ones for i in range(12)))
        hist[len(values)][values] += 1
    for n, counts in hist.items():
        assert len(counts) == 1 << n and len(set(counts.values())) == 1
    assert not extract((0,) * 4 + (1,) * 4)
    print("stable interleavings=40320 balanced inputs=924")


def certify(matrix, rng):
    k = len(matrix).bit_length() - 1
    w = 7 + 4 * k + 8
    # The same seeds are used for every size, orientation and shift.
    projections = [rng.getrandbits(k) for _ in range(w)]
    trials = [rng.getrandbits(5 * k) for _ in range(w)]
    sample = {}
    for a in range(1, k + 1):
        sample[a] = [
            divmod(q, 1 << a) for seed in trials for q in cells(a, seed >> (5 * k - (5 * a - 1)))
        ]
    stats = Counter()

    def visit(A):
        s = len(A)
        if s == 1:
            return
        a = s.bit_length() - 1
        for B in (A, list(zip(*A))):
            table = [[z ^ row[0] ^ B[0][j] ^ B[0][0] for j, z in enumerate(row)] for row in B]
            cols = [word >> (k - a) for word in projections]
            labels = [sum(row[j] << t for t, j in enumerate(cols)) for row in table]
            loc = {word: i for i, word in enumerate(labels)}
            assert len(loc) == s
            shifts = []
            for h in span(canonical(labels, w)[2]):
                if h == 0:
                    continue
                image = [loc[h ^ word] for word in labels]

                def fails(i, j):
                    return table[image[i]][j] != table[i][j] ^ table[image[0]][j]

                true_fail = any(fails(i, j) for i in range(s) for j in range(s))
                sample_fail = any(fails(i, j) for i, j in sample[a])
                assert true_fail == sample_fail
                if true_fail:
                    stats["false"] += 1
                else:
                    shifts.append(image)
                    stats["genuine"] += 1
            if shifts:
                break
        assert shifts
        stats["nodes"] += 1
        image = min(shifts, key=lambda values: values[0])
        reps = [i for i, j in enumerate(image) if i < j]
        for side in (0, 1):
            part = [j for j, bit in enumerate(table[image[0]]) if bit == side]
            assert len(part) == s // 2 == len(reps)
            visit([[B[i][j] for j in part] for i in reps])

    visit(matrix)
    assert stats["nodes"] == len(matrix) - 1
    return stats


def main():
    check_pairwise()
    check_extract()
    rng = Random(20261219)
    total = Counter()
    for s in (8, 16, 32, 64):
        for _ in range(2):
            total.update(certify(random_matrix(s, rng, True), rng))
    n = 128
    matrix = [[dot(i, j) ^ int(i & 7 == 7 and j & 120 == 120) for j in range(n)] for i in range(n)]
    seed = 0
    while True:
        pick = Random(seed)
        if all(pick.getrandbits(7) & 120 != 120 for _ in range(43)):
            break
        seed += 1
    total.update(certify(matrix, Random(seed)))
    assert total["false"] > 0
    print(f"all candidate checks, forced bad projection seed={seed}", dict(total))


if __name__ == "__main__":
    main()
