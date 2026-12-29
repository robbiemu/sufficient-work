"""Run python3 -B artifacts/h-geometry/twobatch.py for finite checks only.

Columns pack negative signs as bits indexed by physical row. The first
sample and the Hamming balls are small-instance substitutes. This replay
does not test asymptotic probe or running time bounds.
"""

from functools import cache
from itertools import combinations
from random import Random


def dot(a, b):
    return (a & b).bit_count() & 1


def bits(indices):
    return sum(1 << i for i in indices)


def first_batch(n, r):
    # The first cut uses two row bits. After a character shift each
    # clean spectrum is that of four signs: half-integral, l1 at most 2.
    points = range(1 << n)
    characters = [bits(y for y in points if dot(y, a)) for a in points]
    # Keep rows with y_0 y_1 + y_2 y_3 + y_4 y_5 + y_6 y_7 = 0 mod 2.
    sample = bits(y for y in points if not dot(y & 0b01010101, y >> 1))
    m = sample.bit_count()
    bias = max(abs(m - 2 * (sample & c).bit_count()) for c in characters[1:])
    # Off-frequency leakage plus at most 2^r sign errors. Round to halves.
    assert 4 * (2 * bias + 2 * (1 << r)) < m

    @cache
    def decode(reply):
        spectrum = {}
        for a, c in enumerate(characters):
            score = m - 2 * (reply ^ (c & sample)).bit_count()
            twice = (4 * abs(score) + m) // (2 * m)
            if twice:
                spectrum[a] = twice if score > 0 else -twice
        assert 1 <= len(spectrum) <= 4 and sum(map(abs, spectrum.values())) <= 4
        values = [sum(w * (1 - 2 * dot(a, y)) for a, w in spectrum.items())
                  for y in points]
        assert all(abs(v) == 2 for v in values)
        return bits(y for y in points if values[y] < 0), tuple(spectrum)

    return sample, bias, decode


def second_batch(n, r, supports):
    points = range(1 << n)
    rows = bits(y for y in points if y.bit_count() <= n - r + 1)
    cols = [x for x, support in enumerate(supports) if any(a.bit_count() <= r for a in support)]
    return rows, cols


def complete(n, r, base, supports, rows, replies):
    differences = {x: col ^ (base[x] & rows) for x, col in replies.items()}
    flipped = {x for x, delta in differences.items() if delta}
    if not flipped:
        return base

    # Span the observed part of the affine coset, translated to zero.
    observed = differences[min(flipped)]
    assert all(differences[x] == observed for x in flipped)
    hits = [y for y in range(1 << n) if observed >> y & 1]
    u = hits[0]
    basis, space = [], {0}
    for y in hits:
        v = y ^ u
        if v not in space:
            basis.append(v)
            space |= {v ^ w for w in space}
    assert len(basis) == r
    coset = bits(u ^ w for w in space)

    def restriction(support):
        labels = {tuple(dot(a, v) for v in basis) for a in support}
        assert len(labels) == 1
        return labels.pop()

    labels = [restriction(support) for support in supports]
    assert len({labels[x] for x in replies}) == 1 << r
    changed = {labels[x] for x in flipped}
    return tuple(col ^ (coset if label in changed else 0)
                 for col, label in zip(base, labels))


def check(n, r, rng, identity=False):
    d, R = 1 << n, 1 << r
    points = range(d)
    rows = [0]
    while len(rows) < d:
        v = len(rows) if identity else rng.randrange(d)
        if v not in rows:
            rows += [v ^ w for w in rows]
    cols = rng.sample(points, d)
    # Hidden coordinates as in lines.md (2), with an arbitrary first cut
    # depending on the low two row bits and all but the low two column bits.
    cut = [rng.randrange(16) for _ in range(d // 4)]
    clean = tuple(bits(y for y, i in enumerate(rows)
                       if dot(i, j) ^ (cut[j >> 2] >> (i & 3) & 1)) for j in cols)
    labels = [j >> (n - r) for j in cols]
    prefix = d // R - 1 if identity else rng.randrange(d // R)
    coset = bits(y for y, i in enumerate(rows) if i % (d // R) == prefix)
    if identity:
        # T_{n-r} sees just the all-ones prefix with a zero suffix.
        assert (coset & bits(y for y in points if y.bit_count() <= n - r)).bit_count() == 1

    sample, bias, decode = first_batch(n, r)
    assert coset & sample and coset & ~sample
    masks = [0, (1 << R) - 1] + [1 << t for t in range(R)]
    masks += [rng.getrandbits(R) for _ in range(6)]
    for mask in masks:
        table = tuple(col ^ (coset if mask >> t & 1 else 0) for col, t in zip(clean, labels))
        assert all((a ^ b).bit_count() == d // 2 for a, b in combinations(table, 2))

        first = [col & sample for col in table]
        base, supports = zip(*(decode(reply) for reply in first))
        selected, columns = second_batch(n, r, supports)
        if identity:
            assert (coset & selected).bit_count() == r + 1
        second = {x: table[x] & selected for x in columns}
        recovered = complete(n, r, base, supports, selected, second)
        assert base == clean and recovered == table
        assert max(map(len, supports)) == 4

    print("order", d, "r", r, "identity" if identity else "mixed",
          "first rows", sample.bit_count(), "bias", bias,
          "second rectangle", selected.bit_count(), "x", len(columns), "cases", len(masks))


if __name__ == "__main__":
    rng = Random(37)
    check(8, 3, rng, identity=True)
    check(8, 3, rng)
    check(9, 4, rng)
