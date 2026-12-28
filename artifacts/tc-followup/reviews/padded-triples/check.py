"""Independent exact checks for the three-wise padding construction."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor, prod
from pathlib import Path
import re


def falling(n, degree):
    return prod(n - j for j in range(degree))


def count_law(width, mean):
    """Solve the factorial-moment equations independently of interpolation."""
    support = (floor(mean / 2), floor(mean) - 1, ceil(mean) + 1, ceil(3 * mean / 2))
    probability = mean / width
    assert len(set(support)) == 4 and 0 <= min(support) <= max(support) <= width
    rows = [
        [F(falling(n, d)) for n in support] + [falling(width, d) * probability**d]
        for d in range(4)
    ]
    for i in range(4):
        pivot = next(j for j in range(i, 4) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(4):
            if j != i:
                multiple = rows[j][i]
                rows[j] = [x - multiple * y for x, y in zip(rows[j], rows[i])]
    weights = dict(zip(support, (row[-1] for row in rows)))
    assert min(weights.values()) > 0
    for d in range(4):
        assert sum(w * falling(n, d) for n, w in weights.items()) == (
            falling(width, d) * probability**d
        )
    return weights


def replay_example():
    source = Path(__file__).resolve().parents[2] / "axes/padded-triples/check.txt"
    rows = re.findall(r"^  excesses (\S+) (\S+) independent losses (\S+) (\S+)$",
                      source.read_text(), re.MULTILINE)
    scales = (32, 64, 128, 256, 512, 1024)
    assert len(rows) == len(scales)
    for s, record in zip(scales, rows):
        width = s * s
        law = count_law(width, F(s, 2))
        states = []
        for a, b, c in product(law, repeat=3):
            rare = F(a * b * c, width**2)
            first = F(a * b, width) - rare
            second = F(a * c, width)
            states.append((law[a] * law[b] * law[c], rare, first, second))
        first_gap = second_gap = F(0)
        for (p, r, x, y), (pp, rr, xx, yy) in product(states, repeat=2):
            ordinary = 1 - r - rr
            assert abs(x - xx) <= ordinary
            assert 0 <= y + yy - r - rr <= 2 * ordinary
            first_gap += p * pp * (abs(x - xx) + r + rr)
            second_gap += 2 * p * pp * max(0, y + yy - 1)
        fourwise = F(1, 2) * (1 - F(1, 4 * width))
        assert (first_gap, second_gap, fourwise, fourwise) == tuple(map(F, record))
        assert 2 * sum(p * r for p, r, _, _ in states) == F(1, 4 * s)
    extra = [(s * s, s * c) for s in (50, 83, 127, 256)
             for c in (F(1, 3), F(2, 5), F(7, 12), F(5, 4), F(73, 31))]
    extra.extend((10000, F(100) + delta) for delta in (F(-1, 1000), F(1, 1000)))
    for width, mean in extra:
        assert sum(abs(n - mean) * w for n, w in count_law(width, mean).items()) < 6
    print("source example verified at all", len(scales), "widths by separate exact formulas")
    print("four factorial moments and absolute deviation checked for", len(extra), "further laws")


COUNTS = ((3, 4, 6, 5), (4, 3, 5, 4), (5, 4, 3, 4))
SIGNS = ((1, -1, 1, 1), (-1, 1, 1, -1), (1, 1, -1, -1))
SLOTS = 47


def fill(counts, shared):
    hits = [set() for n in counts]
    slot = 0
    for group in shared:
        for i in group:
            hits[i].add(slot)
        slot += 1
    for i, n in enumerate(counts):
        remaining = n - len(hits[i])
        assert remaining >= 0
        hits[i].update(range(slot, slot + remaining))
        slot += remaining
    assert slot <= SLOTS and tuple(map(len, hits)) == counts
    return hits


def filling_law():
    """Materialize the physical hit sets in each event at three unequal groups."""
    triples = list(combinations(range(4), 3))
    pairs = list(combinations(range(4), 2))
    rare = {(g, triple): F(prod(counts[i] for i in triple), SLOTS**2)
            for g, counts in enumerate(COUNTS) for triple in triples}
    ordinary = 1 - sum(rare.values())
    assert 0 < ordinary < 1
    states = []
    for (g, triple), weight in rare.items():
        hits = [fill(counts, [triple] if j == g else []) for j, counts in enumerate(COUNTS)]
        states.append((weight, hits))

    # Use one mark even across different outputs and both same-operand pairs.
    # Conditional filling states in the different groups are deliberately coupled.
    prefixes = defaultdict(F)
    rules = {}
    breaks = {F(0), F(1)}
    for g, counts in enumerate(COUNTS):
        for i, j in pairs:
            triple_mass = sum(rare[g, t] for t in triples if i in t and j in t)
            pair_mean = (F(counts[i] * counts[j], SLOTS) - triple_mass) / ordinary
            assert pair_mean >= 0
            if i < 2 <= j:
                sign = SIGNS[g][i] * SIGNS[g][j]
                start = prefixes[i, j]
                end = start + sign * pair_mean
                prefixes[i, j] = end
            else:
                sign, start, end = 1, F(0), pair_mean
            rules[g, i, j] = sign, start, end
            breaks.update(((-start) % 1, (-end) % 1))
    ordered = sorted(breaks)
    for left, right in zip(ordered, ordered[1:]):
        mark = (left + right) / 2
        placements = [[] for counts in COUNTS]
        for (g, i, j), (sign, start, end) in rules.items():
            number = sign * (floor(mark + end) - floor(mark + start))
            assert number >= 0
            placements[g].extend([(i, j)] * number)
        hits = [fill(counts, items) for counts, items in zip(COUNTS, placements)]
        for (i, j), end in prefixes.items():
            output = sum(signs[i] * signs[j] * len(group[i] & group[j])
                         for signs, group in zip(SIGNS, hits))
            assert output == floor(mark + end)
        states.append((ordinary * (right - left), hits))
    assert sum(w for w, _ in states) == 1
    return states


def query_classes():
    # Three representative labels per group cover every coincidence pattern.
    fields = list(product(range(len(COUNTS)), range(4), range(3)))
    classes = set()
    for degree in (1, 2, 3):
        for fields_used in combinations(fields, degree):
            groups = defaultdict(lambda: defaultdict(list))
            for group, scalar, slot in fields_used:
                groups[group][slot].append(scalar)
            key = tuple((g, tuple(sorted(tuple(sorted(types)) for types in slots.values())))
                        for g, slots in sorted(groups.items()))
            classes.add(key)
    return classes


def physical_triples():
    states = filling_law()
    classes = query_classes()
    patterns = {part for query in classes for part in query}
    references = {}
    for g, blocks in patterns:
        type_uses = Counter(i for block in blocks for i in block)
        references[g, blocks] = prod(F(falling(COUNTS[g][i], uses), falling(SLOTS, uses))
                                      for i, uses in type_uses.items())
    # Count individual injective placements directly from the realized physical sets.
    conditional = []
    for weight, hits in states:
        local = {}
        for g, blocks in patterns:
            choices = [set.intersection(*(hits[g][i] for i in block)) for block in blocks]
            valid = sum(len(set(slots)) == len(slots) for slots in product(*choices))
            local[g, blocks] = F(valid, falling(SLOTS, len(blocks)))
        conditional.append((weight, local))
    for query in classes:
        measured = sum(w * prod(local[part] for part in query) for w, local in conditional)
        assert measured == prod(references[part] for part in query)
    assert any(len(query) == 3 for query in classes)
    print("conditional hit checks", len(classes), "physical letter classes across",
          len(COUNTS), "groups and", len(states), "joint filling states")


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*right))
                 for row in left)


def endpoint():
    weight = ((1, 0, 0, 0), (0, 1, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0))
    private = ((F(1, 4), F(-1, 4), F(-1, 2), 0), (F(1, 6), F(1, 3), 0, 0),
               (0, 0, 0, 0), (0, 0, 0, 1))
    shear = ((1, 3, 0, 0), (0, 1, 0, 0), (0, 0, 1, 2), (0, 0, 0, 1))
    inverse = ((1, -3, 0, 0), (0, 1, 0, 0), (0, 0, 1, -2), (0, 0, 0, 1))
    supplied_a, supplied_b = multiply(weight, shear), multiply(inverse, private)
    target = multiply(supplied_a, supplied_b)
    assert multiply(supplied_a, inverse) == weight and multiply(shear, supplied_b) == private
    assert multiply(weight, private) == target
    fields = [(i, j, x) for i, row in enumerate(private) for j, x in enumerate(row)
              if 0 < abs(x) < 1]
    mean = [[0] * 4 for row in target]
    losses = [0, 0]
    for bits in product((0, 1), repeat=len(fields)):
        draw = [list(row) for row in private]
        chance = 1
        for (i, j, x), bit in zip(fields, bits):
            chance *= abs(x) if bit else 1 - abs(x)
            draw[i][j] = bit if x > 0 else -bit
        for i, row in enumerate(multiply(weight, draw)):
            for j, y in enumerate(row):
                mean[i][j] += chance * y
                losses[j // 2] += chance * (y - target[i][j])**2
    assert tuple(map(tuple, mean)) == target
    assert losses == [F(79, 72), F(1, 4)]
    print("endpoint fixture with both space completions and", 2**len(fields),
          "draws has losses", *losses)


if __name__ == "__main__":
    assert __debug__
    physical_triples()
    replay_example()
    endpoint()
