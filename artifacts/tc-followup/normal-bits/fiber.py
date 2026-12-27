"""A packet for every bounded source with the construction's public A8 bank."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from random import Random

from check import dot
from construction import PRIVATE, activation_columns, dyadic, encode, nearest, weight_rows


POSITIVES = tuple(dyadic(m, e - 7) for e in range(-14, 4) for m in range(128, 256))


@lru_cache(None)
def cells(scale):
    # The known binary16 scale gives an interval for the BF16 column maximum.
    # A factor of four clears midpoints of the smaller neighboring binade.
    next_gap = 1 << (scale.bit_length() - 11)
    twice_prev = next_gap if scale & (scale - 1) == 0 else 2 * next_gap
    even = scale // next_gap % 2 == 0
    low, high = 127 * (4 * scale - twice_prev), 127 * (4 * scale + 2 * next_gap)
    maxima = [v for v in POSITIVES if low < 4 * v < high or (even and 4 * v in (low, high))]
    assert len(maxima) == 1
    m = maxima[0]
    values = [v for v in POSITIVES if v <= m]
    result = defaultdict(list)
    for v in [-x for x in reversed(values)] + [0] + values:
        result[max(-127, min(127, nearest(v, scale)))].append(v)
    return m, result


def interval(w, book, codes):
    lo = hi = 0
    for j, v in w.items():
        cell = book[codes.get(j, 0)]
        a, b = v * cell[0], v * cell[-1]
        lo += min(a, b)
        hi += max(a, b)
    return lo, hi


def terms(rows, scale, codes):
    """All quantities here are public. Per-output products use units 2^-44."""
    qx = {i: q * scale for i, q in codes.items()}
    book = cells(scale)[1]
    coefficients = defaultdict(int)
    baseline = [0, 0]
    for count, w in rows:
        q7, q8 = (s * dot(q, qx) for s, q in (encode(w, 7), encode(w, 8)))
        for j, v in w.items():
            coefficients[j] += count * 2 * (q7 - q8) * v
        lo, hi = interval(w, book, codes)
        baseline[0] += count * max(0, lo - q7, q7 - hi) ** 2
        baseline[1] += count * max(abs(lo - q7), abs(hi - q7)) ** 2
    return coefficients, baseline


def geometry(task):
    source = activation_columns([0], task, [0] * 4)
    bank = [encode(c, 127) for c in source]
    common = [0, 0]
    private = [0, 0]
    regular_base, offset_base = [0, 0], [0, 0]
    coefficients = []
    rows = weight_rows(0)
    for scale, codes in bank:
        all_coefficients, base = terms(rows[:-1], scale, codes)
        off_coefficients, off_base = terms(rows[-1:], scale, codes)
        assert not any(off_coefficients.values())
        public = {i: v for i, v in all_coefficients.items() if i < PRIVATE}
        hidden = {i: v for i, v in all_coefficients.items() if i >= PRIVATE}
        coefficients.append((public, hidden))
        book = cells(scale)[1]
        for acc, contribution in (
            (common, interval(public, book, codes)),
            (private, interval(hidden, book, codes)),
            (regular_base, base), (offset_base, off_base),
        ):
            for i in range(2):
                acc[i] += contribution[i]
    assert all(x % 32 == 0 for x in common + private)
    return bank, coefficients, [x // 32 for x in common], [x // 32 for x in private], regular_base, offset_base


def capacities(g, common, private, regular, offset):
    n = private[1] - private[0] + 1
    c = common[1] - common[0]
    cubes = n ** g + c * (n ** g - (n - 1) ** g)
    baseline = (g * (regular[1] - regular[0]) + offset[1] - offset[0]) // 32 + 1
    return baseline, cubes


def digits_rank(values, n):
    rank = 0
    for v in values:
        assert 0 <= v < n
        rank = rank * n + v
    return rank


def digits_unrank(rank, n, g):
    ans = [0] * g
    for i in reversed(range(g)):
        rank, ans[i] = divmod(rank, n)
    assert rank == 0
    return ans


def cubes_rank(values, n, c):
    """Enumerate the initial cube, then the new face of each diagonal shift."""
    g = len(values)
    shift = max(0, max(values) - n + 1)
    assert shift <= c
    if not shift:
        return digits_rank(values, n)
    v = [x - shift for x in values]
    assert min(v) >= 0
    p = v.index(n - 1)
    shell = n ** g - (n - 1) ** g
    before = n ** g - (n - 1) ** p * n ** (g - p)
    rank = before + digits_rank(v[:p], n - 1) * n ** (g - p - 1) + digits_rank(v[p + 1:], n)
    return n ** g + (shift - 1) * shell + rank


def cubes_unrank(rank, n, c, g):
    if rank < n ** g:
        return digits_unrank(rank, n, g)
    shift, rank = divmod(rank - n ** g, n ** g - (n - 1) ** g)
    shift += 1
    assert shift <= c
    for p in range(g):
        suffixes = n ** (g - p - 1)
        block = (n - 1) ** p * suffixes
        if rank < block:
            left, right = divmod(rank, suffixes)
            v = digits_unrank(left, n - 1, p) + [n - 1] + digits_unrank(right, n, g - p - 1)
            return [shift + x for x in v]
        rank -= block
    raise AssertionError("rank beyond terminal face")


def direct_check(rng, g, bank, coeffs, common, private, regular, offset):
    actual = []
    encoded = []
    for scale, codes in bank:
        maximum, book = cells(scale)
        values = {i: rng.choice(book[codes.get(i, 0)]) for i in range(PRIVATE + 4 * g)}
        values[1] = maximum
        assert encode(values, 127) == (scale, codes)
        actual.append(values)
        encoded.append({i: scale * q for i, q in codes.items()})
    z = sum(dot(a, x) for (a, _), x in zip(coeffs, actual, strict=True))
    assert z % 32 == 0 and common[0] <= z // 32 <= common[1]
    bcount, dcount = capacities(g, common, private, regular, offset)
    total = public_base = 0
    public_changes, z_values = [], []
    costs = []
    for i in range(g):
        local = sum(sum(w * x.get(j + 4 * i, 0) for j, w in a.items())
                    for (_, a), x in zip(coeffs, actual, strict=True))
        assert local % 32 == 0 and private[0] <= local // 32 <= private[1]
        z_values.append((z + local) // 32 - common[0] - private[0])
        public = 0
        pair = [0, 0]
        for count, w in weight_rows(i):
            for x, qx in zip(actual, encoded, strict=True):
                y = dot(w, x)
                q7, q8 = (s * dot(codes, qx) for s, codes in (encode(w, 7), encode(w, 8)))
                pair[0] += count * (y - q7) ** 2
                pair[1] += count * (y - q8) ** 2
                public += count * (q8 ** 2 - q7 ** 2)
                public_base += count * q7 ** 2
        assert z + local + public == pair[1] - pair[0]
        public_changes.append(public)
        costs.append(pair)
        total += pair[0]
    lo = -((public_base - g * regular[0] - offset[0]) // 32)
    assert (total - public_base) % 32 == 0
    code = (total - public_base) // 32 - lo
    n, c = private[1] - private[0] + 1, common[1] - common[0]
    dr = cubes_rank(z_values, n, c)
    assert 0 <= code < bcount and 0 <= dr < dcount
    packet = code * dcount + dr
    decoded_base, decoded_rank = divmod(packet, dcount)
    restored = public_base + 32 * (lo + decoded_base)
    changes = [32 * (v + common[0] + private[0]) + p for v, p in
               zip(cubes_unrank(decoded_rank, n, c, g), public_changes, strict=True)]
    for mask in range(1 << g):
        assert restored + sum(d for i, d in enumerate(changes) if mask >> i & 1) == sum(
            row[(mask >> i) & 1] for i, row in enumerate(costs)
        )


def main():
    rng = Random(77981)
    accounting = []
    for task in (0, 1):
        bank, coeffs, common, private, regular, offset = geometry(task)
        for g in (1, 2, 4):
            direct_check(rng, g, bank, coeffs, common, private, regular, offset)
        accounting.append((common, private, regular, offset))
    print("Off-family bounded sources from the same public bank: 6 all-mask round-trips")
    print("Source-private gain span, units 2^-83:", private[1] - private[0])
    print("Source-common gain span, units 2^-83:", common[1] - common[0])
    cases = 0
    for g in (1, 2, 3):
        for n in (2, 3, 4):
            for c in range(4):
                vectors = {tuple(s + x for x in value) for s in range(c + 1)
                           for value in product(range(n), repeat=g)}
                assert len(vectors) == n ** g + c * (n ** g - (n - 1) ** g)
                indices = [cubes_rank(v, n, c) for v in vectors]
                assert set(indices) == set(range(len(vectors)))
                assert all(tuple(cubes_unrank(r, n, c, g)) == v for v, r in zip(vectors, indices, strict=True))
                cases += 1
    print("Exhaustive diagonal-cube enumerations:", cases)
    print("g first-offset second-offset gain-vector both-tasks all-loss bits")
    for g in (1, 14, 76, 128):
        (n1, v1), (n2, v2) = (capacities(g, *row) for row in accounting)
        assert v1 == v2
        print(g, (n1 - 1).bit_length(), (n2 - 1).bit_length(), (v1 - 1).bit_length(),
              (n1 * v1 * n2 * v2 - 1).bit_length())


if __name__ == "__main__":
    main()
