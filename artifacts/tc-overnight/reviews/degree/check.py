"""Independent exact checks for the two 32-probe Kendall pilot notes."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod
from operator import add


TOTAL = comb(64, 32)


def hinge_tables():
    """Propagate vectors indexed by edge count for just the radii reached."""
    radii = {j: set() for j in range(1, 33)}
    radii[32].add(61)
    radii[31].add(14)
    for j in range(32, 1, -1):
        radii[j - 1].update(radii[j], (r - j + 1 for r in radii[j] if r >= j))
    previous = {}
    need = {}
    for n in range(1, 65):
        width = min(505, comb(n, 2)) + 1
        table = {}
        for j in range(max(1, n - 32), min(n, 32) + 1):
            for r in radii[j]:
                if r >= comb(j, 2):
                    # Every induced count is in the linear part of the hinge.
                    a = r * comb(n, j)
                    b = comb(n - 2, j - 2) if j > 1 else 0
                    values = [a - b * m for m in range(width)]
                elif j == n:
                    values = [max(0, r - m) for m in range(width)]
                else:
                    omit = previous[j, r]
                    isolated = list(map(add, omit, previous[j - 1, r]))
                    isolated.extend([0] * (width - len(omit)))
                    included = previous.get((j - 1, r - j + 1), [0] * len(omit))
                    universal = [0] * (n - 1) + list(map(add, omit, included))
                    values = list(map(max, isolated, universal))
                assert len(values) == width
                table[j, r] = values
        if 31 <= n <= 63:
            need[n] = table[31, 14]
        previous = table
    old = previous[32, 61][505]
    assert old == 1185067062696872321 and 20 * old < 13 * TOTAL
    print("uniform 48 hinge", old, "risk upper", Fraction(old, 13 * TOTAL))
    return need


def degree_bound(hinges):
    """Use a closed linear bound for t=0, then bisection for the other cap."""
    previous = []
    for n in range(32, 65):
        total = comb(n, 32)
        c2, c3, c4 = (comb(n - i, 32 - i) for i in (2, 3, 4))
        low = [sum(comb(d, i) * comb(n - d - 1, 31 - i) for i in range(6))
               for d in range(n)]
        offset = total * n * max(comb(d, 5) * comb(n - d - 1, 26) for d in range(n))
        current = []
        for m in range(min(505, comb(n, 2)) + 1):
            mean_sum = m * c2
            excess = 2 * mean_sum - 160 * total
            slope = excess + 32 * total
            best = 0
            for d in range(min(n - 1, m), -1, -1):
                rest = m - d
                if n * d < 2 * m or rest > comb(n - 1, 2):
                    break
                absent = previous[rest] if previous else 0
                high = hinges[n - 1][rest] // 10
                cap = min(total, absent + low[d] + high)
                if cap <= best:
                    continue
                q, r = divmod(2 * m, d) if d else (0, 0)
                adjacent = q * d**2 + r**2 - 2 * m
                separate = m * (m - 1) - adjacent
                second = mean_sum + adjacent * c3 + separate * c4
                v = 4 * (total * second - mean_sum**2)
                assert v >= 0
                if excess > 0:
                    cap = min(cap, v * total // (v + excess**2))
                if cap <= best:
                    continue
                # The feasible integers are an initial segment, by concavity
                # of the square-root side minus the affine side.
                lo, hi = 0, cap
                while lo < hi:
                    p = (lo + hi + 1) // 2
                    gap = slope * p - offset
                    if gap <= 0 or gap**2 <= v * p * (total - p):
                        lo = p
                    else:
                        hi = p - 1
                best = max(best, lo)
            current.append(best)
        previous = current
    upper = previous[505]
    assert upper == 89928547421271608 and 20 * upper < TOTAL
    print("degree pilot", upper, "/", TOTAL, "risk upper", Fraction(upper, TOTAL))


def edges(head, full):
    n = len(head)
    assert sorted(head) == sorted(full) == list(range(n))
    rank_h = dict(zip(head, range(n)))
    rank_f = dict(zip(full, range(n)))
    return [(a, b) for a, b in combinations(range(n), 2)
            if (rank_h[a] - rank_h[b]) * (rank_f[a] - rank_f[b]) < 0]


def degrees(graph):
    counts = Counter(v for pair in graph for v in pair)
    return len(graph), max(counts.values(), default=0)


def block_occupancies(count, size):
    for z in combinations_with_replacement(range(size + 1), count):
        if sum(z) != 32:
            continue
        perm = factorial(count) // prod(factorial(k) for k in Counter(z).values())
        ways = perm * prod(comb(size, a) for a in z)
        yield sum(comb(a, 2) for a in z), max(z) - 1, ways


def degree_examples():
    f = [*reversed(range(6)), *reversed(range(6, 12))]
    f.extend(i + (j + 5) % 10 for i in (12, 22) for j in range(10))
    assert degrees(edges(range(32), f)) == (80, 5)
    for swaps in (4, 5):
        f = [31] + [i ^ 1 if i < 2 * swaps else i for i in range(31)]
        assert degrees(edges(range(32), f)) == (31 + swaps, 31)
    f = [8 * i + 7 - j for i in range(8) for j in range(8)]
    assert degrees(edges(range(64), f)) == (224, 7)
    spread = list(block_occupancies(8, 8))
    assert sum(w for x, d, w in spread) == TOTAL
    new = Fraction(sum(w for x, d, w in spread if d <= 5 or x - d <= 4), TOTAL)
    old = Fraction(sum(w for x, d, w in spread if x <= 48), TOTAL)
    assert new == Fraction(873954259239040, 1100014490361699)
    assert old == Fraction(5882450000000, 18700246336148883)
    print("reversed eights, degree and count", new, old)
    f = [*range(2, 26), 0, 1, *range(26, 64)]
    assert degrees(edges(range(64), f)) == (48, 24)
    passes = 0
    for a in range(3):
        for b in range(25):
            x = a * b
            d = max(a, b) if x else 0
            if d <= 5 or x - d <= 4:
                passes += comb(2, a) * comb(24, b) * comb(38, 32 - a - b)
    assert Fraction(passes, TOTAL) == Fraction(10512638123587, 13940439681294)
    print("two by 24, degree and count", Fraction(passes, TOTAL), 1)
    f = [63, 62, 61, 60] + [10 * i + 9 - j for i in range(6) for j in range(10)]
    assert degrees(edges(range(64), f)) == (516, 63)
    forced = sum(w for x, d, w in block_occupancies(6, 10) if d <= 7)
    assert Fraction(forced, TOTAL) == Fraction(565750599880365, 10717100239430354)
    assert 20 * forced > TOTAL
    print("degree seven, forced approval", Fraction(forced, TOTAL))


@cache
def pair_options(a, b):
    # Count the complementary lower tail, which uses at most one double.
    best = [-1, -1]
    for common in range(min(a, b) + 1):
        one = a + b - 2 * common
        zero = 55 - one - common
        for missing in (0, 1):
            fail = sum(comb(common, x) * comb(one, y) * comb(zero, 30 - x - y)
                       for x in (0, 1) for y in range(4 - missing - 2 * x))
            best[missing] = max(best[missing], comb(55, 30) - fail)
    return best


def partial_partitions(entries=()):
    yield (0,) * (9 - len(entries)) + entries
    if len(entries) < 9:
        for v in range(entries[-1] if entries else 1, 29 - sum(entries)):
            yield from partial_partitions(entries + (v,))


def cover_bounds():
    # Dynamic program over present/absent special edges for each profile.
    base = comb(55, 32) + 9 * comb(55, 31)
    profiles = Counter()
    maxima = {26: 0, 28: 0}
    winners = {}
    for profile in partial_partitions():
        used = sum(profile)
        best = [base]
        for a, b in combinations(profile, 2):
            present, absent = pair_options(a, b)
            result = [z + present for z in best]
            if len(best) <= 28 - used:
                result.append(-1)
            for u in range(1, len(result)):
                result[u] = max(result[u], best[u - 1] + absent)
            best = result
        for budget in maxima:
            if used > budget:
                continue
            profiles[budget] += 1
            u = budget - used
            if best[u] > maxima[budget]:
                maxima[budget] = best[u]
                winners[budget] = []
            if best[u] == maxima[budget]:
                winners[budget].append((u, profile))
    assert profiles == {26: 8424, 28: 12463}
    assert winners == {26: [(0, (2,) + (3,) * 8)], 28: [(0, (3,) * 8 + (4,))]}
    assert maxima == {26: 80945399641888747, 28: 88373924551862347}
    for k, value in maxima.items():
        assert 20 * value < TOTAL
        print("budget", k, "profiles", profiles[k], "u and profile", winners[k][0])
        print("57 upper", value, Fraction(value, TOTAL))
    return maxima[26]


def count_witness(head, full, cutoff):
    # Condition only on the chosen special subset. Convolve ordinary-row
    # contributions grouped by their individual counts of sampled neighbors.
    graph = set(edges(head, full))
    assert len(graph) == 505 and all(b >= 55 for a, b in graph)
    assert set(combinations(range(55, 64), 2)) <= graph
    passes = 0
    for k in range(10):
        for chosen in combinations(range(55, 64), k):
            induced = sum(pair in graph for pair in combinations(chosen, 2))
            weights = Counter(sum((i, j) in graph for j in chosen) for i in range(55))
            if induced + (32 - k) * min(weights) > cutoff:
                continue
            states = {(k, induced): 1}
            for weight, size in weights.items():
                row = Counter()
                for (n, x), multiplicity in states.items():
                    for t in range(min(size, 32 - n) + 1):
                        row[n + t, x + t * weight] += multiplicity * comb(size, t)
                states = row
            assert sum(v for (n, x), v in states.items() if n == 32) == comb(55, 32 - k)
            passes += sum(v for (n, x), v in states.items() if n == 32 and x <= cutoff)
    print("witness", cutoff, "inversions", len(graph), "passes", passes, Fraction(passes, TOTAL))
    return passes


def cover_examples(upper):
    ordinary = list(range(55))
    a = list(range(55, 63))
    h = ordinary[:3] + a + ordinary[3:-1] + [63, 54]
    f = [0, 63] + ordinary[1:] + a[::-1]
    assert count_witness(h, f, 57) == upper
    a, c = a[:4], a[4:]
    h = a + ordinary + c + [63]
    f = [0, 1, 63, 2] + c[::-1] + ordinary[3:52] + a[::-1] + ordinary[52:]
    lower = count_witness(h, f, 58)
    assert lower == 96614758329996907 and 20 * lower > TOTAL


def extension_examples():
    # Enumerate restrictions of all promised relative orders in a small model.
    def promises(order):
        x, d = degrees(edges(range(len(order)), order))
        return d <= 1 or x - d <= 1, x <= 2 and x == d

    extendible = [set(), set()]
    for full in permutations(range(6)):
        for flag, outcomes in zip(promises(full), extendible):
            if flag:
                for subset in combinations(range(6), 4):
                    outcomes.add(tuple(subset.index(v) for v in full if v in subset))
    for short in permutations(range(4)):
        assert tuple(short in e for e in extendible) == promises(short)

    # A deterministic adaptive policy sees both underlying positions.
    paired_ranks = (4, 0, 2, 5, 1, 3)
    discoveries = Counter()
    for relabeling in permutations(range(6)):
        unobserved = list(range(6))
        choice = 0
        path = []
        for _ in range(4):
            label = unobserved.pop(choice % len(unobserved))
            pos = relabeling[label]
            path.append(pos)
            choice += pos + 2 * paired_ranks[pos] + label
        discoveries[tuple(path)] += 1
    assert len(discoveries) == 360 and set(discoveries.values()) == {2}
    print("toy extensions out of 24", *map(len, extendible))
    print("toy adaptive paths", len(discoveries), "relabelings per path", 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this replay")
    degree_bound(hinge_tables())
    degree_examples()
    cover_examples(cover_bounds())
    extension_examples()
