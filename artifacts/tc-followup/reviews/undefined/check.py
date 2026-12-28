"""Exact finite checks for the centered-direction review. No numerical packages."""

from fractions import Fraction as F
from itertools import combinations, permutations, product


def witnesses(k, n):
    """Unit-norm tied scores and fully strict unequal-norm scores."""
    size = k + n
    ids = range(size)
    rows = []
    for j in range(1, size // 2 + 1):
        t = F(j, 100) + (4 if 2 * j > k else 0)
        for sign in (1, -1):
            a = 1 + sign * t
            c = 1 - sign * t
            rad = 61 - 2 * t * t
            assert rad > 0 and 1 + a * a + c * c + rad == 64
            rows.append((a, c, sign, rad))
    head = sorted(ids, key=lambda i: rows[i][0] ** 2)
    tied = sorted(ids, key=lambda i: (0, i))
    strict_norm2 = [2 + row[0] ** 2 for row in rows]
    strict = sorted(ids, key=lambda i: strict_norm2[i])
    assert len(set(strict_norm2)) == size
    assert set(head[:k]) == set(tied[:k]) == set(strict[:k]) == set(range(k))
    for first, second in zip(rows[::2], rows[1::2]):
        assert first[0] + second[0] == first[1] + second[1] == 2
        assert first[2] == -second[2] and first[3] == second[3]
    for i, (_, _, sign, rad) in enumerate(rows):
        coefficient = int(i < k) - F(k, size)
        assert (-2 * coefficient * sign) ** 2 * rad > 0
    print(f"zero panels k={k} n={n}: strict heads, ID ties at unit norm,"
          f" strict full scores at unequal norms, {size} nonzero one-row alternatives each")


def gram_embedding():
    k, size = 16, 64
    tied_head, strict_scores = [], []
    for i in range(size):
        j = i // 2 + 1
        t = F(j, 100) + (4 if i >= k else 0)
        sign = 1 if i % 2 == 0 else -1
        a, c = 1 + sign * t, 1 - sign * t
        radius = 1 if i < k else 3
        rad = 61 - 2 * t * t - radius * radius
        assert rad > 0 and 1 + a * a + c * c + rad + radius * radius == 64
        assert abs(int(i < k) - F(k, size)) * radius == F(3, 4)
        tied_head.append(a * a)
        strict_scores.append(1 + a * a + radius * radius)
    assert len(set(tied_head)) == len(set(strict_scores)) == size
    for scores in (tied_head, strict_scores):
        assert set(sorted(range(size), key=scores.__getitem__)[:k]) == set(range(k))
    print("Gram embeddings: 64 unit norms and tied full scores, or 64 distinct"
          " known norms and strict full scores; identical weighted residual lengths")


def gram_checks(size):
    """Use units 1/[2(N-1)] for both the simplex and perturbation Grams."""
    index = range(size)
    scale = 2 * (size - 1)
    all_regular = 2
    exceptional = 3 - size
    for e in index:
        shift = [[0 if i == j else exceptional if e in (i, j) else all_regular
                  for j in index] for i in index]
        sums = list(map(sum, shift))
        assert sum(sums) == scale
        assert [j for j in index if 2 * sums[j] != scale] == [e]

        # The total sum on J omitting j equals total - 2 * row_sum[j].
        # Extending a size N-1 zero-diagonal restriction to zero row sums is
        # equivalent to this total being zero.
        for j in index:
            assert (sum(sums) - 2 * sums[j] == 0) == (j != e)

        # For two missing IDs, split each observed row's deficit equally.
        # The single edge between missing IDs clears both of their deficits.
        # By symmetry, one pair containing e and one pair missing e suffice.
        regular = [j for j in index if j != e]
        for a, b in ((e, regular[0]), (regular[0], regular[1])):
            known = [i for i in index if i not in (a, b)]
            complete = [row.copy() for row in shift]
            for i in known:
                half = F(-sum(shift[i][j] for j in known), 2)
                complete[i][a] = complete[a][i] = half
                complete[i][b] = complete[b][i] = half
            complete[a][b] = complete[b][a] = -sum(complete[a][i] for i in known)
            assert all(sum(row) == 0 for row in complete)
            assert all(complete[i][j] == shift[i][j] for i, j in product(known, repeat=2))

    # At one rational step, positive definiteness on regular differences and
    # on the remaining two-dimensional block can be checked without radicals.
    step = F(1, size ** 3)
    diagonal = scale
    same = -2 + step * all_regular
    cross = -2 + step * exceptional
    block11 = diagonal
    block12 = (size - 1) * cross
    block22 = (size - 1) * (diagonal + (size - 2) * same)
    assert diagonal - same > 0 and block11 > 0 and block11 * block22 > block12 ** 2
    print(f"N={size}: all {size} exceptional choices; translation extensions,"
          f" unique norm certificate and positive definite perturbed simplex at {step}")


def small_omission_rule():
    size, k = 4, 2
    ids = tuple(range(size))
    inside = set(range(k))
    cases = 0
    for order in permutations(ids):
        perfect = set(order[:k]) == inside
        clean = []
        for omit in ids:
            seen = [i in inside for i in order if i != omit]
            clean.append(seen == sorted(seen, reverse=True))
        assert sum(clean) <= 2 or perfect
        for weighted in product((-2, -1, 1, 2), repeat=size):
            total = sum(weighted)
            certified = [(total - v) ** 2 != v * v for v in weighted]
            assert any(certified) == bool(total)
            for alpha in (F(0), F(1, 20), F(1, 2), F(3, 4), F(1)):
                beta = min(F(1), size * alpha / 2)
                coverage = sum(ok * (beta if cert else alpha)
                               for ok, cert in zip(clean, certified)) / size
                if perfect and total:
                    assert coverage >= alpha + (beta - alpha) / size
                else:
                    assert coverage <= alpha
            cases += 1
    print(f"N=4: {cases} orders and scalar weighted-row panels, five risks each")


def exceptional_edit():
    """Uniform bound on the one-row rank edit, using unscaled gradients."""
    size = 64
    root_step = F(1, size ** 2)
    step = root_step ** 2
    lam = F(3, 4)
    d_norm = lam * root_step
    # G_e * 1 has coordinates step/2 or (3-N) * step/2.
    row_dot = lam * 3 * (size - 3) * step / 2
    change = 2 * step  # Fifth coordinate and radial contraction.
    d_min, d_max = d_norm - change, d_norm + change
    head_gap = 2  # Less than the smallest cross-stratum second-coordinate gap.
    differences = []
    for i in range(size):
        sign = 1 if i % 2 == 0 else -1
        j = i // 2 + 1
        differences.append(sign * (F(j, 100) + (4 if i >= 16 else 0)))
    assert min(abs(x - y) for x, y in product(differences[:16], differences[16:])) > head_gap
    cross_dot = 2 * row_dot + change * d_norm + change * 16
    cosine_bound = (d_max ** 2 + cross_dot) / (d_min * (head_gap - d_max))
    assert d_min > 0 and head_gap > d_max and cosine_bound < F(1, 10)
    print(f"N=64: every exceptional-row edit at step {step} has absolute"
          " centered cosine below 1/10 by a uniform rational bound")


def common_norm_branch():
    size, k = 5, 2
    ids = tuple(range(size))
    risks = (F(0), F(1, 100), F(1, 5), F(3, 10), F(2, 5))
    cases = 0
    for scores in product(range(3), repeat=size):
        order = sorted(ids, key=lambda i: (-scores[i], i))
        equal = [len({scores[i] for i in ids if i != j}) == 1 for j in ids]
        for inside_tuple in combinations(ids, k):
            inside = set(inside_tuple)
            default = inside == set(range(k))
            perfect = inside == set(order[:k])
            clean = []
            for j in ids:
                word = [i in inside for i in order if i != j]
                clean.append(word == sorted(word, reverse=True))
            for alpha in risks:
                beta = size * alpha / 2
                on_cert = min(F(1), size * alpha)
                target = (1 - F(1, size)) * alpha + min(alpha, F(1, size))
                # On a bad nonperfect panel the all-certified mask maximizes
                # risk. On a defined perfect panel some omission certifies.
                base = [alpha * default if tied else ok * beta for tied, ok in zip(equal, clean)]
                lift = [(on_cert - alpha) * default * tied for tied in equal]
                if perfect:
                    assert (sum(base) + min(lift)) / size >= target
                    if len(set(scores)) == 1:
                        assert sum(base) / size == alpha  # Undefined case.
                else:
                    assert (sum(base) + sum(lift)) / size <= alpha
            cases += 1
    print(f"N=5: {cases} score-table and tentative-set combinations, five"
          " risks on the common-norm branch with ID-priority ties")


def balanced_norms():
    cases = 0
    for lengths in product(range(1, 4), repeat=4):
        if sum(lengths[:2]) != sum(lengths[2:]):
            continue
        for scores in product((-1, 0, 1), repeat=4):
            if min(scores[:2]) < max(scores[2:]) or len(set(scores)) == 1:
                continue
            dots = [r * s for r, s in zip(lengths, scores)]
            assert sum(dots[:2]) > sum(dots[2:])
            cases += 1
    print(f"N=4: positive query projection on {cases} balanced-length,"
          " nonconstant-score perfect panels")


def prices():
    alpha, size = F(1, 20), 64
    assert 2 * F(1, size) <= alpha
    price = alpha + (1 - alpha) / size
    assert price == F(83, 1280)
    print(f"N=64 alpha={alpha}: b=0..62 coverage={alpha}, b=63 coverage={price},"
          " b=64 coverage=1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    witnesses(2, 2)
    witnesses(16, 48)
    gram_embedding()
    gram_checks(4)
    gram_checks(64)
    small_omission_rule()
    exceptional_edit()
    common_norm_branch()
    balanced_norms()
    prices()
