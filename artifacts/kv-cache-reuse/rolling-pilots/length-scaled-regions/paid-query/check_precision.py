"""Small paid range trees, exact row-by-row checks and directed softmax enclosures."""
import argparse
from bisect import bisect_left
from collections import Counter
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from bucket import DIM, STEP, ZEROS, units
from geometry import attempt
from precision import EMPTY_HEADER, extend_header, head
from range_tree import Reader, decode, packet


def row(*coordinates):
    return coordinates + (0,) * (DIM - len(coordinates))


def value(*words):
    return units(np.asarray(row(*words), dtype="<u2"))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def small_block(keys, values):
    """Pack at most one split for the actual range reader."""
    nodes = bytearray()

    def store(record):
        offset = len(nodes) // 128
        data = packet(record)
        nodes.extend(data)
        return offset, len(data) // 128

    n = len(keys)
    if len(set(keys)) == 1:
        root = store((1, keys[0], n, tuple(map(sum, zip(*values)))))
    else:
        active = tuple(j for j in range(DIM) if any(k[j] != keys[0][j] for k in keys))
        assert len(active) == 1 and len(set(keys)) == n
        common = tuple(0 if j in active else k for j, k in enumerate(keys[0]))
        reduced = tuple((k[active[0]],) for k in keys)
        sample, vertices, signs = attempt(Counter(reduced), reduced)
        assert len(set(signs.values())) == n
        packed = tuple(tuple((x.numerator, x.denominator) for x in z) for z in vertices)
        children = tuple((signs[k], 1, v, store((1, key, 1, v)))
                         for k, key, v in zip(reduced, keys, values))
        bounds = ((min(k[0] for k in reduced), max(k[0] for k in reduced)),)
        root = store((2, common, active, bounds, sample, packed, children))
    return bytes(nodes), root


def small_tree(keys, values):
    n = len(keys)
    blocks, roots = {}, []
    start = 0
    while start < n:
        size = 1 << ((n - start).bit_length() - 1)
        blocks[start], root = small_block(keys[start:start + size], values[start:start + size])
        roots.append((start, size, root))
        start += size
    return Reader(packet((n, tuple(roots))), blocks, ())


def exp_bounds(deficit):
    """Rational enclosures from correctly rounded Decimal sqrt and exp."""
    if deficit == 0:
        return Fraction(1), Fraction(1)
    assert deficit > 0
    nearest = Context(prec=70)
    down = Context(prec=70, rounding=ROUND_FLOOR)
    up = Context(prec=70, rounding=ROUND_CEILING)
    root = nearest.sqrt(Decimal(DIM))
    top, scale = Decimal(-deficit), Decimal(1 << 266)
    lower = down.divide(down.divide(top, scale), nearest.next_minus(root))
    upper = up.divide(up.divide(top, scale), nearest.next_plus(root))
    return Fraction(nearest.next_minus(nearest.exp(lower))), Fraction(nearest.next_plus(nearest.exp(upper)))


def fp32_units(rank):
    """Magnitude of a finite FP32 word, in units of 2^-149."""
    exponent, mantissa = divmod(rank, 1 << 23)
    assert exponent < 255
    return ((1 << 23) + mantissa) << (exponent - 1) if exponent else mantissa


def certify_words(words, numerators, denominator, values, deficits):
    weights = [exp_bounds(d) for d in deficits]
    mass_lo = sum(lo for lo, hi in weights)
    energy_lo = sum(lo * dot(v, v) for (lo, hi), v in zip(weights, values))
    sq = 0
    for j, (word, numerator) in enumerate(zip(words, numerators)):
        rank = word & 0x7fffffff
        assert word == (rank | (1 << 31) if numerator < 0 and rank else rank)
        if numerator == 0:
            assert word == 0
        else:
            target = abs(numerator) << 16
            dist = abs(target - denominator * fp32_units(rank))
            for neighbor in (rank - 1, rank + 1):
                if neighbor >= 0:
                    alt = abs(target - denominator * fp32_units(neighbor))
                    assert dist < alt or dist == alt and rank % 2 == 0
        if not any(v[j] for v in values):
            continue
        x = Fraction(fp32_units(rank) * (-1 if word >> 31 else 1), 1 << 16)
        lower = upper = 0
        for (lo, hi), v in zip(weights, values):
            a, b = lo * (x - v[j]), hi * (x - v[j])
            lower += min(a, b)
            upper += max(a, b)
        sq += max(abs(lower), abs(upper)) ** 2
    assert sq <= Fraction(36, 1000)**2 * mass_lo * energy_lo
    if not energy_lo:
        assert not any(words)
        return 0
    ratio = sq / (mass_lo * energy_lo)
    return -(-(10**12 * ratio.numerator) // ratio.denominator)


def check_case(keys, values, query, publication):
    reader = small_tree(keys, values)
    scores = [dot(query, k) for k in keys]
    maximum = max(scores)
    levels = sorted(set(scores))
    replies = []
    for level in levels:
        hits = [v for score, v in zip(scores, values) if score >= level]
        replies.append((len(hits), tuple(map(sum, zip(*hits)))))
    replies.append((0, ZEROS))
    thresholds = []

    def ge(q, threshold):
        assert q == query
        thresholds.append(threshold)
        answer = reader.ge(q, threshold)
        assert answer == replies[bisect_left(levels, threshold)]
        return answer

    out, receipt = head(publication, query, ge)
    words = [int(w) for w in out.view("<u4")]
    assert out.dtype == "<f4" and out.shape == (DIM,)
    assert int(receipt["maximum"], 16) == maximum
    n = len(keys)
    p = n.bit_length() + 24
    probes = 8 + max(abs(x).bit_length() for k in keys for x in k) + max(abs(x).bit_length() for x in query)
    assert receipt["maximum_probes"] == probes
    deficits = [maximum - score for score in scores]
    bins = min(96 * p, 1 + max(deficits) // STEP)
    assert receipt["bin_probes"] == bins and receipt["precision"] == p
    assert len(thresholds) == reader.bill["ranges"] == probes + bins
    assert thresholds[probes:] == [maximum - (j + 1) * STEP + 1 for j in range(bins)]
    counts = Counter(d // STEP for d in deficits if d < 96 * p * STEP)
    assert [(j, count) for j, count, c in receipt["bins"]] == sorted(counts.items())
    assert receipt["tail"] == n - sum(counts.values())
    coefficients = {j: c for j, count, c in receipt["bins"]}
    for j, c in coefficients.items():
        lo, hi = exp_bounds((j + 1) * STEP)
        actual = Fraction(c, 1 << p)
        assert 0 <= actual <= lo <= hi <= actual + Fraction(2, 1 << p)
    weights = [coefficients.get(d // STEP, 0) for d in deficits]
    denominator = sum(weights)
    assert denominator == int(receipt["weighted_count"], 16) > 0
    numerators = [dot(weights, coordinate) for coordinate in zip(*values)]
    error_bound = certify_words(words, numerators, denominator, values, deficits)
    assert receipt["header_B"] == len(publication)
    assert reader.bill["native_B"] == 0  # Every row has a published aggregate.
    return dict(rows=n, key_bits=receipt["key_bits"], query_bits=receipt["query_bits"],
                maximum=receipt["maximum"], maximum_probes=probes, bin_probes=bins,
                bins=receipt["bins"], tail=receipt["tail"], words=[f"{w:08x}" for w in words[:3]],
                paid_header_B=len(publication), paid_tree_B=reader.cost()["paid_B"],
                error_over_rms_squared_upper_in_trillionths=error_bound)


def suite():
    result = {}
    one, neg_one = value(0x3f80), value(0xbf80)
    q = row(1 << 300, 1)
    # Both dots exceed the native search ceiling. The depleted row is outside the tail cut.
    keys = [row(1 << 300, 0), row(1 << 300, -(1 << 276))]
    publication = extend_header(EMPTY_HEADER, keys)
    counterexample = check_case(keys, [one, neg_one], q, publication)
    assert min(dot(q, k) for k in keys) > 1 << 529
    assert counterexample["tail"] == 1 and counterexample["words"][0] == "3f800000"
    # At a falsely capped maximum both rows enter bin zero, giving (+1-1)/2.
    assert all(dot(q, k) >= (1 << 529) - 1 - STEP + 1 for k in keys)
    assert sum(v[0] for v in [one, neg_one]) == 0
    assert exp_bounds(1 << 276)[1] < Fraction(1, 4)
    result["fixed_bracket_counterexample"] = dict(counterexample, clipped_word="00000000")

    n = 7
    cutoff = 96 * (n.bit_length() + 24) * STEP
    deficits = (0, STEP - 1, STEP, STEP + 1, cutoff - 1, cutoff, cutoff + 1)
    q = row((1 << 337) + 3, 1)
    values = [value(0x3f80, 1), value(0xbf80, 0x8001), value(0x4000, 0xbf80),
              value(0xbf80, 0x3f80), value(1, 0xff7f), value(0x8001), value(0x4000)]
    for sign, label in [(1, "positive_offset"), (-1, "negative_offset")]:
        keys = [row(sign * ((1 << 351) + 7), -d) for d in deficits]
        prefix = extend_header(EMPTY_HEADER, keys[:3])
        publication = extend_header(prefix, keys[3:])
        assert publication == extend_header(EMPTY_HEADER, keys)
        item = check_case(keys, values, q, publication)
        assert [(j, count) for j, count, c in item["bins"]] == [(0, 2), (1, 2), (cutoff // STEP - 1, 1)]
        assert item["tail"] == 2
        result[label] = item
    assert result["positive_offset"]["words"] == result["negative_offset"]["words"]

    keys = [row(1, 0), row(1, -1)]
    publication = extend_header(EMPTY_HEADER, keys)
    values = [value(0x3f80, 1), value(0xbf80, 1)]
    item = check_case(keys, values, row(1 << 704, 1), publication)
    assert (item["key_bits"], item["query_bits"]) == (1, 705)
    assert item["words"] == ["00000000", "00010000", "00000000"]
    result["wide_live_query"] = item

    keys = [row(), row(-(1 << 320)), row(1 << 704)]
    publication = EMPTY_HEADER
    updates = []
    for i, key in enumerate(keys):
        old = publication
        publication = extend_header(old, [key])
        n, width = decode(publication)
        assert (n, width) == (i + 1, (0, 321, 705)[i])
        updates.append(dict(rows=n, key_bits=width, header_read_B=len(old), header_write_B=len(publication)))
    result["prefix_headers"] = updates
    result["zero_query_and_values"] = check_case(keys, [value()] * len(keys), row(), publication)
    assert result["zero_query_and_values"]["words"] == ["00000000"] * 3
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable Python assertions for this check")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = json.loads(json.dumps(suite()))
    if args.write:
        args.write.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        path = Path(__file__).with_name("evidence") / "precision.json"
        assert json.loads(path.read_text()) == result
    for label, item in result.items():
        if "maximum_probes" in item:
            print(label, item["key_bits"], item["query_bits"], item["maximum_probes"], item["tail"], item["words"])

