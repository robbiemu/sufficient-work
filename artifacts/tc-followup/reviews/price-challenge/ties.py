"""Invert forced budget observations with arbitrary choices inside tied blocks."""

from itertools import product
import sys

from capacity import BF, G, PRICE, UNIT, bank, cells, construction, dot, encode, public_geometry, rectangle_bounds, rows
from lower import column_data

sys.path.insert(0, str(PRICE))
import replay


def ends_of_blocks(budgets, first):
    pairs = [(after - before, fa - fb)
             for before, after, fa, fb in zip(budgets, budgets[1:], first, first[1:])]
    return [(j, pair) for j, pair in enumerate(pairs, 1) if j == len(pairs) or pairs[j] != pair]


def decode(budgets, first, masks):
    g = len(budgets) - 1
    assert len(first) == len(masks) == g + 1 and masks[0] == 0
    known = 0
    pairs = [None] * g
    for j, pair in ends_of_blocks(budgets, first):
        current = masks[j]
        assert current.bit_count() == j and (known & current) == known
        for i in range(g):
            if (known ^ current) & (1 << i):
                pairs[i] = pair
        known = current
    assert known == (1 << g) - 1
    return tuple(pairs)


def observations(table):
    budgets, prices, choices = [], [], []
    for ceiling in range(max(b for b, _ in table) + 1):
        feasible = [(mask, f) for mask, (b, f) in enumerate(table) if b <= ceiling]
        if not feasible:
            continue
        f = min(value for _, value in feasible)
        opt = [mask for mask, value in feasible if value == f]
        counts = {m.bit_count() for m in opt}
        assert len(counts) == 1
        if counts.pop() == len(budgets):
            budgets.append(ceiling)
            prices.append(f)
            choices.append(opt)
    return budgets, prices, choices


def small_oracles():
    assignments = transcripts = nonnested = 0
    field = tuple(product((1, 2, 3), (5, 6)))
    for g in range(1, 5):
        for true in product(field, repeat=g):
            table = [(3 + sum(p for i, (p, _) in enumerate(true) if mask & (1 << i)),
                      100 - sum(a for i, (_, a) in enumerate(true) if mask & (1 << i)))
                     for mask in range(1 << g)]
            budgets, prices, choices = observations(table)
            assert (budgets[0], prices[0]) == table[0] and len(budgets) == g + 1
            for picks in product(*choices):
                assert decode(budgets, prices, picks) == true
                transcripts += 1
                nonnested += any(left & right != left for left, right in zip(picks, picks[1:]))
            assignments += 1
    assert decode((3, 4, 5, 6), (100, 95, 90, 85), (0, 1, 6, 7)) == ((1, 5),) * 3
    assert nonnested > 0
    print("Small assignments, forced transcripts, nonnested transcripts", assignments, transcripts, nonnested)


def direct_table(raw, task, tiles=G):
    allowed = {0, *BF, *(-x for x in BF)}
    assert all(v in allowed for col in raw for v in col.values())
    public = bank(task)
    assert [encode(col, 127) for col in raw] == public
    table = []
    for tile in range(tiles):
        a7 = a8 = 0
        for col, (sa, encoded) in zip(raw, public, strict=True):
            for n, w, (s7, w7), (s8, w8) in rows(tile):
                y = dot(w, col)
                q7, q8 = sa * s7 * dot(w7, encoded), sa * s8 * dot(w8, encoded)
                assert y % 16 == q8 % 8 == 0
                a7 += n * (y - q7) ** 2
                a8 += n * (y - q8) ** 2
        table.append((a7, a8))
    return table


def full_shape():
    fields = (0, 451, replay.EXTENDED - 1)
    table = []
    for task, sign in ((0, 1), (1, -1)):
        words = [fields[(i if task == 0 else i // len(fields)) % len(fields)] for i in range(G)]
        # The compensated stage has a signed prefix length of 511 at both extremes.
        raw = replay.make(words, task, sign * 194048, sign * 508, stage=-3 * sign,
                          tail=3072 * sign)
        changed = [j for j in range(28, 540) if raw[15][j] != 8 * UNIT]
        assert changed == list(range(28, 28 + 511))
        special = rows(0)[-1][1]
        assert sum(special[j] for j in changed) == 3 * UNIT
        measured = direct_table(raw, task)
        gains = [b - a for a, b in measured]
        old_raw = construction.activation_columns([0], task, [0]*4)
        old7, old8 = direct_table(old_raw, task, 1)[0]
        slopes = sum(sum(own) for _, own in column_data(task)[13:])
        intercept = old8 - old7 - (UNIT//16 - construction.XMAX) * slopes
        bias = sign * 85766148 * (1 << 88)
        assert abs(intercept - bias) < 640000 * (1 << 88)
        total_shift = sign * (194048 * 195 * (1 << 85) + 3072 * 184912 * (1 << 76))
        assert all(value == intercept + 32*word + total_shift
                   for value, word in zip(gains, words, strict=True))
        if task == 0:
            before = dict(raw[0])
            replay.low_root(raw[0], 1)
            assert encode(before, 127) == encode(raw[0], 127) and raw[0] != before
            # Determine the change on every compressed row and both W4 choices directly.
            for tile in range(G):
                for row, (_, w, _, _) in enumerate(rows(tile)):
                    y0, y1 = dot(w, before), dot(w, raw[0])
                    if tile == 0 and row == len(rows(tile)) - 1:
                        assert (y0, y1) == (0, 16)
                        sa, x = bank(task)[0]
                        assert all(sa * s * dot(v, x) == 0 for s, v in rows(tile)[row][2:])
                    else:
                        assert y0 == y1
        table.append(measured)
        assert all(s * max(map(abs, x.values()), default=0) < 16 * UNIT for s, x in bank(task))
    assert all(s * max(map(abs, codes.values()), default=0) < 2 * UNIT
               for _, _, w7, w8 in rows(0) for s, codes in (w7, w8))
    assert 2 * 896 * 2 * 16 < (1 << 16) and 64 * G * 32 < (1 << 18)
    first, second = table
    pairs = [(s7 - s8, f8 - f7) for (f7, f8), (s7, s8) in zip(first, second, strict=True)]
    assert min(p for p, _ in pairs) > 0
    a = [v for _, v in pairs]
    assert min(a) > 37 * (max(a) - min(a))
    order = sorted(range(G), key=lambda i: (pairs[i][0], -pairs[i][1]))
    budgets, prices = [sum(b for _, b in second)], [sum(b for _, b in first)]
    masks = [0]
    for j, index in enumerate(order, 1):
        p, a = pairs[index]
        budgets.append(budgets[-1] + p)
        prices.append(prices[-1] - a)
        earlier = [i for i in order if (pairs[i][0], -pairs[i][1]) < (p, -a)]
        tied = [i for i in order if pairs[i] == (p, a)]
        if j % 2:
            tied.reverse()
        masks.append(sum(1 << i for i in earlier + tied[:j - len(earlier)]))
    assert decode(budgets, prices, masks) == tuple(pairs)
    nonnested = sum(left & right != left for left, right in zip(masks, masks[1:]))
    assert nonnested > 0
    print("Full-shape tiles, distinct second prices, distinct pairs, nonnested transitions",
          G, len(set(p for p, _ in pairs)), len(set(pairs)), nonnested)
    print("511-entry residual weight sum and root-one first-loss increment in integer loss units", 3, 256)


def count_boundary():
    # Three switches with costs (3,1,2) and gains (2,1,1) reach equality in the spread test.
    costs, gains = (3, 1, 2), (2, 1, 1)
    choices = []
    for mask in range(8):
        price = sum(p for i, p in enumerate(costs) if mask & (1 << i))
        gain = sum(a for i, a in enumerate(gains) if mask & (1 << i))
        if price <= 3:
            choices.append((gain, mask))
    top = max(gain for gain, _ in choices)
    assert [mask for gain, mask in choices if gain == top] == [1, 6]
    print("Switch counts tied at equality in the three-tile boundary", 1, 2)


def endpoint_source(task, end):
    raw = []
    for sa, codes in bank(task):
        coefficient = {}
        for m, w, (s7, w7), (s8, w8) in rows(0):
            d = sa * (s7 * dot(w7, codes) - s8 * dot(w8, codes))
            for j, value in w.items():
                coefficient[j] = coefficient.get(j, 0) + 2 * m * d * value
        bounds = cells(sa)
        col = {}
        for j in range(896):
            key, choice = j, end
            if construction.PRIVATE <= j < construction.PRIVATE + 4*G:
                tile, digit = divmod(j - construction.PRIVATE, 4)
                key, choice = construction.PRIVATE + digit, tile % 2
            elif j >= construction.PRIVATE + 4*G:
                choice = j % 2
            if coefficient.get(key, 0) < 0:
                choice = 1 - choice
            col[j] = bounds[codes.get(j, 0)][choice]
        col[1] = bounds[127][1]
        raw.append(col)
    return raw


def full_fiber_endpoints():
    for task in (0, 1):
        fields, z0, z1, h0, h1, k, q8square = public_geometry(task)
        planes = []
        for a in range(9, 23):
            for b in range(11, 18):
                i, j = (a, b) if task == 0 else (32-a, 32-b)
                planes.append((i, j, *rectangle_bounds(fields, 32, i, j)))
        for end, z in enumerate((z0, z1)):
            table = direct_table(endpoint_source(task, end), task)
            gains = [b-a for a, b in table]
            base = sum(a for a, _ in table)
            assert gains == [k + z + (h1 if i % 2 else h0) for i in range(G)]
            assert (base + sum(gains) - q8square) % 256 == 0
            # At the last shift, alternating low and high private gains force a unique common shift.
            private_sum = (G//2) * (h0+h1)
            lo, hi = (G*h0, G*h1) if end == 0 else (private_sum, private_sum)
            for i, j, lower, upper in planes:
                private_terms = ((j-i)*lo, (j-i)*hi)
                assert lower - 32*(i*sum(gains) + max(private_terms)) <= 32**2 * base
                assert upper - 32*(i*sum(gains) + min(private_terms)) >= 32**2 * base
    print("Full-shape sources attaining both public forms at BF16 endpoints", 4)


if __name__ == "__main__":
    small_oracles()
    full_shape()
    count_boundary()
    full_fiber_endpoints()
