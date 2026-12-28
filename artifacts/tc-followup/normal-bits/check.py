"""Integer W4A8 replay, public packet round-trip, and optimal-oracle recovery."""

import struct
from fractions import Fraction as F
from math import ceil, comb, factorial
from random import Random

from construction import (
    ALPHABET, COUNT_BIAS, LANES, LEVELS, OFFSET, PRIVATE, RATES, SIZES, XMAX,
    activation_columns, common_constant, dyadic, encode, gain, nearest,
    power, read_gain, unpack_word, weight_rows,
)


LOSS = power(-88)
HIDDEN = power(-83)
FIXED_OFFSET = power(-16) + power(-6) + 256 + 12 * F(127, 4) ** 2


def dot(left, right):
    if len(left) > len(right):
        left, right = right, left
    return sum(value * right.get(i, 0) for i, value in left.items())


def capacity(span, tick):
    # At most floor(span/tick)+1 lattice sites in a closed interval.
    return int(span // tick) + 1


def widths(g, k):
    eps = power(-11)
    p = 32 * k
    r = p * (1 + eps) / 254
    v7 = p * (1 + eps) ** 2 / 14
    v8 = p * (1 + eps) / 8
    d = p * (1 + eps) * (F(1, 8) + eps)
    baseline_radius = 2048 * g * (2 * r * v7 + r * r)
    delta_radius = 2 * 2048 * r * d
    public = [capacity(2 * r0, HIDDEN) for r0 in (baseline_radius, delta_radius)]
    standalone = [
        capacity(2048 * g * (r + v7) ** 2, LOSS),
        capacity(2048 * ((r + v7) ** 2 + (r + v8) ** 2), LOSS),
    ]
    return (baseline_radius, delta_radius), public, standalone


def stored_scalar(z, center, radius, count):
    assert (z * LOSS / HIDDEN).denominator == 1
    left = ceil((center * LOSS - radius) / HIDDEN)
    word = int(z * LOSS / HIDDEN) - left
    assert 0 <= word < count
    return (word + left) * HIDDEN / LOSS


def measure(words, task, roots):
    groups = len(words)
    cols = activation_columns(words, task, roots)
    encodings = [encode(col, 127) for col in cols]
    decoded = [{i: code * scale for i, code in codes.items()} for scale, codes in encodings]
    for col, (scale, codes) in zip(cols, encodings, strict=True):
        assert max(map(abs, col.values())) <= 127 * scale
        assert not any(i >= PRIVATE or OFFSET <= i < OFFSET + 16 for i in codes)
        for i, x in col.items():
            if i >= PRIVATE or OFFSET <= i < OFFSET + 16:
                assert 2 * abs(x) < scale
    costs = []
    base_center = base_public = offset = 0
    delta_center, delta_public = [], []
    for i in range(groups):
        losses = [0, 0]
        dc = dp = 0
        for rid, (repeat, w) in enumerate(weight_rows(i)):
            w7, w8 = (encode(w, divisor) for divisor in (7, 8))
            assert max(map(abs, w.values()), default=0) <= 7 * w7[0]
            for c, (x, xhat) in enumerate(zip(cols, decoded, strict=True)):
                y = dot(w, x)
                yref = dot(w, xhat)
                q7, q8 = (scale * dot(codes, xhat) for scale, codes in (w7, w8))
                losses[0] += repeat * (y - q7) ** 2
                losses[1] += repeat * (y - q8) ** 2
                base_public += repeat * q7 ** 2
                base_center += repeat * ((yref - q7) ** 2 - q7 ** 2)
                dc += repeat * 2 * yref * (q7 - q8)
                dp += repeat * (q8 ** 2 - q7 ** 2)
                if i == 0 and rid == 13:
                    assert q7 == q8 == 0
                    if 16 <= c < 20:
                        assert y == roots[c - 16] << 4
                    offset += y ** 2
        assert (losses[1] - losses[0]) * LOSS == gain(words[i], task)
        costs.append(losses)
        delta_center.append(dc)
        delta_public.append(dp)
    assert offset * LOSS == FIXED_OFFSET + sum(r * r for r in roots) * power(-80)

    radii, counts, full_counts = widths(groups, PRIVATE + 4 * groups)
    baseline = sum(x for x, _ in costs)
    decoded_base = stored_scalar(baseline - base_public, base_center, radii[0], counts[0])
    assert decoded_base + base_public == baseline
    deltas = []
    for (x, y), center, public in zip(costs, delta_center, delta_public, strict=True):
        reconstructed = stored_scalar(y - x - public, center, radii[1], counts[1]) + public
        assert reconstructed == y - x
        deltas.append(reconstructed)
    for mask in range(1 << groups):
        assert decoded_base + base_public + sum(d for i, d in enumerate(deltas) if mask >> i & 1) == sum(
            choice[(mask >> i) & 1] for i, choice in enumerate(costs)
        )
    assert baseline < full_counts[0]
    return costs, encodings, offset


def check_oracle(words, roots, pins):
    g = len(words[0])
    first, second = [], []
    for task in (0, 1):
        costs, bank, offset = measure(words[task], task, roots[task])
        if (g, task) not in pins:
            pins[g, task] = bank
        assert bank == pins[g, task]
        (first if task == 0 else second).extend(costs)
    order = sorted(range(g), key=words[1].__getitem__, reverse=True)
    aligned = all(words[0][a] > words[0][b] for a, b in zip(order, order[1:]))
    pairs = []
    for switches in range(1 << g):
        row = [sum(choice[1 - ((switches >> i) & 1)] for i, choice in enumerate(table))
               for table in (first, second)]
        pairs.append((*row, switches))

    def answer(budget):
        feasible = [(f, mask) for f, s, mask in pairs if s <= budget]
        return min(feasible) if feasible else None

    prefixes = [0]
    for i in order:
        prefixes.append(prefixes[-1] | 1 << i)
    for b in {v for _, s, _ in pairs for v in (s, s - 1)}:
        feasible = [(f, mask) for f, s, mask in pairs if s <= b]
        winner = answer(b)
        if feasible:
            f, mask = winner
            assert mask.bit_count() == max(m.bit_count() for _, m in feasible)
            if aligned:
                assert sum(v == f for v, _ in feasible) == 1 and mask == prefixes[mask.bit_count()]

    recovered = [[None] * g for _ in range(2)]
    for j in range(g + 1):
        lo, hi = -1, max(s for _, s, _ in pairs)
        while lo + 1 < hi:
            b = (lo + hi) // 2
            observed = answer(b)
            if observed is not None and observed[1].bit_count() >= j:
                hi = b
            else:
                lo = b
        f, mask = answer(hi)
        assert mask == prefixes[j]
        assert sum(f == v and s <= hi for v, s, _ in pairs) == 1
        if j:
            i = (mask ^ previous_mask).bit_length() - 1
            recovered[0][i] = read_gain((previous_f - f) * LOSS, 0)
            recovered[1][i] = read_gain((previous_b - hi) * LOSS, 1)
        else:
            initial = [f, hi]
        previous_f, previous_b, previous_mask = f, hi, mask
    assert recovered == words
    for task, b in enumerate(initial):
        # The words reveal all non-offset rows. With the roots set to zero
        # the rest of the baseline can be computed from public rules.
        public_rows, _, _ = measure(recovered[task], task, [0] * 4)
        residual = (b - sum(y for x, y in public_rows)) * LOSS / power(-80)
        assert residual == sum(x * x for x in roots[task])
    return g + 1


def exhaustive_scalar_check():
    # Away from floating endpoint conventions, binary16 bits from the standard
    # library provide a second scale calculation for both /7 and /8 and /127.
    eps = power(-11)
    count = 0
    for m in range(128, 256):
        peak = dyadic(m, -7)
        scales = []
        for divisor in (7, 8, 127):
            scale, _ = encode({0: peak}, divisor)
            reference = struct.unpack(">e", struct.pack(">e", (m / 128) / divisor))[0]
            assert F(reference) == scale * power(-22)
            scales.append(scale)
        for e in range(-12, 1):
            for mantissa in range(128, 256):
                x = dyadic(mantissa, e - 7)
                if x > peak:
                    continue
                a, b = (min(7, nearest(x, s)) for s in scales[:2])
                assert b - a in (0, 1)
                assert abs(a * scales[0] - b * scales[1]) <= peak * (F(1, 8) + eps)
                count += 1
    return count


def cell_fibers():
    tested = 0
    zero = [0] * 4
    reference = activation_columns([0], 0, zero)
    for j in range(11):
        positions = [0, 1] if j == 0 else [2, 3] if j == 1 else [j + 2]
        for d in range(128):
            word = d << (7 * j)
            assert read_gain(gain(word, 0), 0) == word
            for c in positions:
                # Vary each digit in the actual activation rounding cell.
                scale = encode(reference[c], 127)[0]
                value = dyadic(128 + d, LANES[j].x_tick)
                assert 2 * abs(value) < scale and nearest(value, scale) == 0
            tested += 1
    assert all(nearest(v, dyadic(1, -3)) == 0 and 2 * abs(v) < dyadic(1, -3) for v in LEVELS)
    # Both sides of each cumulative interval boundary, the full endpoints
    # and interior deterministic samples must reassemble exactly.
    rng = Random(3921)
    boundary = {x for size in SIZES for x in (size - 1, size) if 0 <= x < ALPHABET}
    boundary.update(rng.randrange(ALPHABET) for _ in range(300))
    for z in sorted(boundary):
        lo, fields = unpack_word(z)
        assert z == lo + sum(r * (v + XMAX) for r, v in zip(RATES, fields, strict=True))
    print("Interval stages:", len(RATES), "reconstructions:", len(boundary),
          "BF16 levels per high field:", len(LEVELS))
    return tested


def main():
    assert abs(common_constant()) < 640000
    assert gain(0, 0) > 0 and gain(ALPHABET - 1, 1) < 0
    spread = gain(ALPHABET - 1, 0) - gain(0, 0)
    assert gain(0, 0) > 63 * spread
    print("Normal row-level checks:", exhaustive_scalar_check())
    print("Digit symbols in unchanged A8 cells:", cell_fibers())
    print("Finest variable gain:", gain(1, 0) - gain(0, 0))
    print("Contiguous gain alphabet:", ALPHABET)
    print("Known count bias:", COUNT_BIAS, "minimum first gain / full spread > 63")
    rng = Random(190531)
    pins = {}
    tests = thresholds = 0
    for g in (1, 2, 4):
        for mode in range(6):
            order = list(range(g))
            rng.shuffle(order)
            words = []
            for t in range(2):
                if mode == 0:
                    vals = list(range(g))
                elif mode == 1:
                    vals = list(range(ALPHABET - g, ALPHABET))
                elif mode == 2:
                    vals = [(1 << 77) - 1 + i for i in range(g)]
                else:
                    vals = sorted({rng.randrange(ALPHABET) for _ in range(g)})
                assert len(vals) == g
                if mode == 4 and t == 0:
                    vals.reverse()
                if mode == 5 and t == 0:
                    vals = [0] * g
                words.append([vals[i] for i in order])
            roots = ([([0] * 4), ([0, 1, 2, 3])] if mode == 0 else
                     [[(1 << 45) - 1, 1, 0, 0], [0, 0, (1 << 45) - 1, 0]] if mode == 1 else
                     [[rng.getrandbits(44) for _ in range(4)] for t in range(2)])
            thresholds += check_oracle(words, roots, pins)
            tests += 1
    print("Exact two-batch cases:", tests, "unique threshold recoveries:", thresholds)
    print("All public-packet round-trips and fixed-bank comparisons passed")

    # Counterexample to the prefix rule if the two gain orders disagree.
    first, bank1, _ = measure([0, 1], 0, [0] * 4)
    second, bank2, _ = measure([1, 0], 1, [0] * 4)
    assert bank1 == pins[2, 0] and bank2 == pins[2, 1]
    prices = [x - y for x, y in second]
    gains = [y - x for x, y in first]
    assert (prices[1] - prices[0]) * LOSS == (gains[1] - gains[0]) * LOSS == HIDDEN
    assert 0 < prices[0] < prices[1] < sum(prices)
    print("Inverted-order boundary: expensive singleton wins by one 2^-83 tick")
    print("Fixed-offset row outside the four selected columns:", FIXED_OFFSET)
    print("g k mask-aligned price-aligned price-full public-upper standalone-upper fixed-width public/standalone")
    for g, k in ((1, 896), (14, 896), (76, 896), (128, 1096)):
        subsets = comb(ALPHABET, g)
        orders = factorial(g)
        mask = ((orders * subsets << 90) - 1).bit_length()
        aligned = ((orders * subsets ** 2 << 180) - 1).bit_length()
        price = ((orders * subsets * ALPHABET ** g << 180) - 1).bit_length()
        _, public, full = widths(g, k)
        caps = [((a * b ** g) ** 2 - 1).bit_length() for a, b in (public, full)]
        fields = [2 * ((a - 1).bit_length() + g * (b - 1).bit_length()) for a, b in (public, full)]
        print(g, k, mask, aligned, price, *caps, *fields)


if __name__ == "__main__":
    main()
