"""Independent exact norm tests and two finite counterexamples."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt, prod, sqrt
from pathlib import Path
from statistics import median
import gzip
import json


ROOT = Path(__file__).resolve().parents[2]
FIELDS = ("q", "k", "v", "o", "gate", "up", "down")
WORD_BITS = {4: 16, 1: 0, 2: 14, 8: 18, 64: 24, None: 0}


def header(target):
    """Smallest d with d**2 >= target. Work in units 2**-136."""
    scaled = target * (1 << 272)
    y = 0 if not scaled else 1 + isqrt((scaled.numerator - 1) // scaled.denominator)
    e = max(0, y.bit_length() - 9)
    frac = max(256, -(-y // (1 << e)))
    if frac == 512:
        frac, e = 256, e + 1
    return min(65536, 256 * e + frac - 256)


def step(code):
    assert 0 <= code < 65536
    e, j = divmod(code, 256)
    return Q(2) ** (e - 128) * (1 + Q(j, 256))


def screen(n, m, column, energy):
    inv = Q(1, n) if n else Q(0)
    var = (1 + 2 * inv**2) / 12
    weight, activation = (15 - inv) / 2, (255 - inv) / 2
    p, q0 = m * var, 32 * var
    u = min(1, Q(347 * (256 * m - 1).bit_length(), 125 * m))
    v = Q(347 * 14, 250 * 64)
    allowance = weight**2 / (p * u)
    bound = 8 * (allowance + int(allowance >= 1))
    w = max(energy) / (p * q0 * bound**2)
    x = v * column / (4 * p * activation**2)
    code = header(max(w, x))

    def valid(word):
        sigma2 = p * q0 * step(word)**2
        alpha = 1 / (8 * (1 + weight**2 / (p * u)))
        if alpha > Q(1, 16):
            alpha = p * u / (8 * weight**2)
        return (sigma2 >= alpha**2 * max(energy)
                and 4 * sigma2 * activation**2 >= v * q0 * column)

    if code:
        assert not valid(code - 1)
    if code == 65536:
        return code, "abstain", None, w > x
    assert valid(code)
    ratio2 = 64**2 * p * q0 * step(code)**2 / min(energy)
    return code, ("pass" if ratio2 <= 1 else "fail"), ratio2, w > x


def census():
    pairs = []
    for layer in (0, 12, *(i for i in range(24) if i not in (0, 12))):
        with gzip.open(ROOT / f"calibration/clipping/layer-{layer:02d}.json.gz") as z:
            block = json.load(z)
        assert block["number"] == layer
        assert set(block["rows"]) == {f + "_proj" for f in FIELDS}
        for f in FIELDS:
            meta = block["rows"][f + "_proj"]["lattice"]
            unit = Q(2)**meta["exponent"]
            col = meta["largest_column_sq"] * unit
            energy = [j * unit for j in meta["frobenius_sq"]]
            assert len(energy) == 2 and 0 < min(energy)
            assert max(energy) / 32 <= col <= max(energy)
            pairs.append((meta["m"], col, energy))
    assert len(pairs) == 168
    summaries = {}
    for n, fee in WORD_BITS.items():
        rows = [screen(n, *pair) for pair in pairs]
        words = ",".join(str(row[0]) for row in rows)
        print("N", n or "continuous", "shift_bits", fee,
              "weight_binds", sum(row[3] for row in rows),
              "header_digest", sha256(words.encode("ascii")).hexdigest())
        for name, span in (("all", slice(None)), ("development", slice(14)),
                           ("comparison", slice(14, None))):
            counts = Counter(row[1] for row in rows[span])
            valid = [row[2] for row in rows[span] if row[2] is not None]
            costs = [16 + m + 64 * (4 * m + 512) + fee for m, _, _ in pairs[span]]
            smaller = sum(bits < 1024 * m
                          for bits, (m, _, _) in zip(costs, pairs[span]))
            print(" ", name, "pass", counts["pass"], "fail", counts["fail"],
                  "abstain", counts["abstain"], "smaller", smaller,
                  "bits", sum(costs), "max_squared_ratio", f"{float(max(valid)):.9f}")
            if n is not None:
                raw = sum(1024 * m for m, _, _ in pairs[span])
                relative = [sqrt(r) / 4 for r in valid]
                summaries[n, name] = (
                    [len(costs), smaller, len(valid), counts["pass"], counts["abstain"],
                     sum(costs), raw],
                    [min(relative), median(relative), max(relative)],
                )
    # Compare only after independent header decisions and eligibility tests.
    for line in (ROOT / "calibration/finite_shifts.txt").read_text().splitlines():
        fields = line.split()
        if fields[:1] == ["N"]:
            n = int(fields[1])
        elif fields and fields[0] in ("development", "comparison", "all"):
            counts, ratios = summaries.pop((n, fields[0]))
            assert counts == list(map(int, fields[1:8]))
            assert len(fields) == 11
            assert all(abs(a - float(b)) < 1e-14 for a, b in zip(ratios, fields[8:]))
    assert not summaries
    print("15 aggregate summaries matched")


def decoded_eighths(offset, h, levels):
    # At zero, the two alphabets give the same scaled decoded values.
    k = 2 * (levels - 1) + offset
    label = min(range(levels),
                key=lambda j: abs(8 * j + 2 * h - 3 - 2 * k))
    return -4 * (levels - 1) + 8 * label + 2 * h - 3


def pair_moment(mode):
    # Coordinates of a block are w1, w2, a1, a2 in that order.
    signs = list(product((-1, 1), repeat=4))
    if mode == "across":
        signs = [s for s in signs if prod(s) == -1]
        for i in range(4):
            for j in range(i):
                assert set(Counter((s[i], s[j]) for s in signs).values()) == {2}
    if mode == "within":
        signs = [s for s in signs if s[0] == s[1] and s[2] == -s[3]]
    table = {(z, h): decoded_eighths(z, h, 16)
             for z in (-1, 0, 1) for h in range(4)}
    assert all(value == decoded_eighths(z, h, 256)
               for (z, h), value in table.items())
    # Sum over all four independent shifts on a block, using Bernoulli
    # probabilities 1/4 for nonzero private offsets.
    first = second = mass = 0
    for signs4 in signs:
        for mask in product((0, 1), repeat=4):
            z = tuple(a * b for a, b in zip(mask, signs4))
            multiplicity = 3**mask.count(0)
            for h in product(range(4), repeat=4):
                a, b, c, d = (table[key] for key in zip(z, h))
                value = a * c + b * d
                first += multiplicity * value
                second += multiplicity * value**2
                mass += multiplicity
    assert first == 0 and mass == len(signs) * 4**8
    return Q(second, mass * 8**4)


def budgets():
    # Two orthogonal unit axes, one length-15 column on each.
    d = step(32768)
    p, q = 2 * Q(3, 32), 32 * Q(3, 32) * d**2
    sigma = Q(3, 4)
    assert d == 1 and sigma**2 == p * q
    assert screen(4, 2, Q(225), [Q(225)] * 2)[0] <= 32768
    for a, b in ((0, 5), (3, 4), (5, 0)):
        t = Q(a**2, 25)
        tau = (3 * a, 3 * b)
        z = [max(Q(0), x / sigma - 1) for x in tau]
        common = (64 + sum(z)) * p * q
        first, second = [common + 225 / (1 + x) for x in z]
        support = 64 * p * q + sum(x**2 - max(0, x - sigma)**2 for x in tau)
        assert t * first + (1 - t) * second == support
        print("price", t, "D1", first, "D2", second, "support", support)


if __name__ == "__main__":
    for code in (0, 1, 255, 256, 32768, 65534, 65535):
        assert header(step(code)**2) == code
        assert header(step(code)**2 + Q(1, 1 << 273)) == code + 1
    assert header(0) == 0
    census()
    budgets()
    for mode in ("independent", "across", "within"):
        block = pair_moment(mode)
        print(mode, "block_second_moment", block)
        assert block == 2 * Q(3, 32)**2 - (mode != "independent") * Q(1, 32768)
