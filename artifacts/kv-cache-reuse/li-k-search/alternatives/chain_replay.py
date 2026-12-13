"""Generate original finite BF16 fixtures, price packed reads, and audit dense error."""
import argparse
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, isqrt, tanh
from pathlib import Path

import numpy as np

from chain import (
    BF_UNIT, DIMENSION, ETA_DENOMINATOR, FP_UNIT, Purchaser, SOURCE_ROW,
    bf_units, boundaries, query, snapshot,
)

SEED = 20261212


def as_words(values):
    single = np.asarray(values, dtype="<f4").copy()
    words = (single.view("<u4") >> 16).astype("<u2")
    if not np.array_equal((words.astype("<u4") << 16).view("<f4"), single):
        raise ValueError("fixture generator supplied a value outside finite BF16")
    return words


def fixture(count):
    """Native bfloat16 monotone path with full affine rank, then random physical order."""
    rng = np.random.default_rng(SEED)
    r = np.arange(count, dtype=np.int64)
    c = np.arange(DIMENSION, dtype=np.int64)
    rows = np.empty(count, dtype=SOURCE_ROW)
    # At step i a single coordinate advances to its next positive finite BF16 number.
    rows["key"] = 0x3c80 + (r[:, None] + DIMENSION - 1 - c[None, :]) // DIMENSION
    if (rows["key"] >= 0x7f80).any():
        raise ValueError("fixture exceeds the positive finite BF16 ordinal range")
    signs = rng.integers(0, 2, size=(count, DIMENSION), dtype=np.uint16)
    rows["value"] = np.uint16(0x3e80) | (signs << 15)  # +/- 1/4
    rows["value"][:, 0] = np.where(r < count // 2, 0xc000, 0x4000)  # -2, +2
    rows["value"][:, 1] = np.where(r % 19 < 8, 0, 0x3f80)
    for i, location in enumerate(sorted(set([count // 7, count // 3, 2 * count // 3, count - 3]))):
        if location >= 0:
            rows["value"][location, 2 + i] = 0xc280 if i % 2 else 0x4280  # +/- 64
    if count >= 129:
        base = (rows["key"][:129].astype("<u4") << 16).view("<f4")
        difference = np.diff(base, axis=0)
        assert np.all(np.diag(difference) > 0) and np.count_nonzero(difference) == 128
    permutation = np.random.default_rng(SEED + count).permutation(count)
    return rows[permutation]


def queries():
    c = np.arange(DIMENSION)
    factor = 1.0 + (c % 4) / 4
    negative = 1.0 - 2.0 * (c % 2)
    return {name: tuple(bf_units(w) for w in as_words(value))
            for name, value in {
                "diffuse": factor, "concentrated": 64 * factor,
                "reverse": -64 * factor, "reverse_diffuse": -factor, "outside": 64 * negative * factor,
            }.items()}


def independent_matrix(words):
    """Decode through IEEE binary32 exact ratios, independently of the writer lookup."""
    unique = np.unique(words)
    decoded = {}
    for word in unique:
        value = (np.asarray(int(word) << 16, dtype="<u4").view("<f4")).item()
        numerator, denominator = float(value).as_integer_ratio()
        decoded[int(word)] = numerator * (BF_UNIT // denominator)
    nonzeros = [abs(v) for v in decoded.values() if v]
    shift = min(((v & -v).bit_length() - 1 for v in nonzeros), default=0)
    bits = max(nonzeros, default=0).bit_length() - shift
    kind = np.int64 if 2 * bits + (words.size + 1).bit_length() < 62 else object
    lut = np.zeros(65536, dtype=kind)
    for word, value in decoded.items():
        lut[word] = value >> shift
    return lut[words], shift


def ticks_for_exponential(deficit, bits, sqrt_floor, sqrt_guard):
    """Enclose exp(-deficit/(2^266 sqrt(128))) on a dyadic grid, using Decimal.exp."""
    if deficit == 0:
        return 1 << bits, 1 << bits
    if deficit >= 12 * (bits + 1) * BF_UNIT**2:
        return 0, 1
    with localcontext() as ctx:
        ctx.prec = max(65, (bits + 32) // 3 + 8)
        numerator = Decimal(-(int(deficit) << sqrt_guard))
        ctx.rounding = ROUND_FLOOR
        low_arg = numerator / Decimal(BF_UNIT**2 * sqrt_floor)
        low = low_arg.exp().next_minus() * Decimal(1 << bits)
        ctx.rounding = ROUND_CEILING
        high_arg = numerator / Decimal(BF_UNIT**2 * (sqrt_floor + 1))
        high = high_arg.exp().next_plus() * Decimal(1 << bits)
        return max(0, int(low.to_integral_value(rounding=ROUND_FLOOR))), min(
            1 << bits, int(high.to_integral_value(rounding=ROUND_CEILING))
        )


def outward_sqrt(numerator, denominator, decimal_digits=12):
    if numerator == 0:
        return "0"
    scale = 10**decimal_digits
    k = isqrt((numerator * scale * scale - 1) // denominator) + 1
    return f"{k // scale}.{k % scale:0{decimal_digits}d}"


def audit(rows, q, output):
    """Independent outward dense error on the exact output words, never reader input."""
    q = tuple(int(a) for a in q)
    keys, ks = independent_matrix(rows["key"])
    values, vs = independent_matrix(rows["value"])
    qshift = min(((abs(v) & -abs(v)).bit_length() - 1 for v in q if v), default=0)
    integer_q = [v >> qshift for v in q]
    max_key = int(np.max(np.abs(keys)))
    safe = (max_key * sum(abs(v) for v in integer_q)).bit_length() < 62
    scores = keys @ np.asarray(integer_q, dtype=np.int64 if safe else object)
    maximum = int(max(scores))
    bits, guard = 92, 384
    root_floor = isqrt(DIMENSION << (2 * guard))
    lookup = {}
    for s in np.unique(scores):
        deficit = (maximum - int(s)) << (qshift + ks)
        lookup[int(s)] = ticks_for_exponential(deficit, bits, root_floor, guard)
    lower = np.asarray([lookup[int(s)][0] for s in scores], dtype=object)
    uncertainty = sum(lookup[int(s)][1] - lookup[int(s)][0] for s in scores)
    lower_mass = sum(lower)
    lower_numer = lower @ values
    coord_max = np.max(np.abs(values), axis=0)
    energy = np.sum(values * values, axis=1)
    shift_to_fp = vs + 16
    energy_lower = int(lower @ energy) << (2 * shift_to_fp)
    output_units = []
    for x in output.view("<f4"):
        num, den = float(x).as_integer_ratio()
        output_units.append(num * (FP_UNIT // den))
    residual_bound = [
        abs((int(n) << shift_to_fp) - lower_mass * x) +
        uncertainty * ((int(m) << shift_to_fp) + abs(x))
        for n, m, x in zip(lower_numer, coord_max, output_units, strict=True)
    ]
    if energy_lower == 0:
        if all(int(z) == 0 for z in energy):
            assert not any(output_units)
            ratio = "0"
        elif not any(output_units):
            # Positive energy can lie below this audit's dyadic weight grid.
            # For a zero output, Cauchy--Schwarz gives ||o||^2 / M^2 <=
            # (mass of rows with nonzero values) / D, without a positive
            # energy lower endpoint.  All exponentials are strictly positive.
            active_mass_upper = sum(lookup[int(s)][1] for s, e in zip(scores, energy, strict=True) if e)
            assert active_mass_upper * 1000**2 <= 39**2 * lower_mass
            ratio = outward_sqrt(int(active_mass_upper), int(lower_mass))
        else:
            raise ArithmeticError("dense audit precision does not resolve positive value energy")
    else:
        num, den = sum(int(a) ** 2 for a in residual_bound), int(lower_mass) * energy_lower
        assert num * 1000**2 <= 39**2 * den
        ratio = outward_sqrt(num, den)
    span = (maximum - int(min(scores))) << (qshift + ks)
    return {
        "RMS_error_ratio_upper": ratio,
        "score_span_approx": round(span / (BF_UNIT**2 * DIMENSION**.5), 6),
        "shifted_mass_lower_approx": round(lower_mass / (1 << bits), 6),
        "output_FP32_sha256": sha256(output.tobytes()).hexdigest(),
    }


def read_case(rows, q, raw_bytes, index_bytes):
    raw = Purchaser(raw_bytes)
    index = Purchaser(index_bytes)
    output, details = query(raw, index, q)
    reader = dict(details, source_read_B=raw.paid(), index_read_B=index.paid(),
                  total_read_B=raw.paid() + index.paid(), output_write_B=output.nbytes)
    reader["dense_source_read_B"] = rows.nbytes
    observer = audit(rows, q, output)
    return reader | observer


def edge_cases():
    records = {}
    zero = np.zeros(257, dtype=SOURCE_ROW)
    q = tuple([0] * DIMENSION)
    raw, index, _ = snapshot(zero)
    records["zero_RMS"] = read_case(zero, q, raw, index)
    zero["value"][0, 0] = 0x0001
    zero["value"][0, 1] = 0x8001
    raw, index, _ = snapshot(zero)
    emitted, _ = query(Purchaser(raw), Purchaser(index), q)
    assert 0 < int(emitted[0]) < 1 << 23 and int(emitted[1]) == (1 << 31 | int(emitted[0]))
    records["signed_subnormals"] = read_case(zero, q, raw, index) | {
        "emitted_words": [hex(int(w)) for w in emitted[:2]],
    }
    rows = fixture(257)
    large = tuple([1 << 704] * DIMENSION)
    raw, index, _ = snapshot(rows)
    records["wide_query"] = read_case(rows, large, raw, index) | {"query_magnitude_bits": 705}
    count, a, k = cliff_parameters()
    descending = np.zeros(count, dtype=SOURCE_ROW)
    descending["key"][a + k:, 0] = 0xbf80
    descending["value"][a:a + k, 0] = 0x3f80
    rows = descending[::-1].copy()
    raw, index, _ = snapshot(rows)
    cliff_q = (512 * BF_UNIT, *[0] * (DIMENSION - 1))
    records["rank_energy_rare_value_cliff"] = read_case(rows, cliff_q, raw, index)
    return records


def grouped_bill(raw, index, profiles):
    source = Purchaser(raw)
    summaries = Purchaser(index)
    qset = [
        profiles["diffuse"], profiles["concentrated"], profiles["reverse"],
        profiles["reverse_diffuse"],
    ]
    details = [query(source, summaries, q)[1] for q in qset]
    assert all(row["branch"] == "chain" for row in details)
    return {"heads": len(qset), "orientations": 2, "source_read_B": source.paid(),
            "index_read_B": summaries.paid(), "total_read_B": source.paid() + summaries.paid(),
            "supplied_query_B": len(qset) * DIMENSION * 2,
            "output_write_B": len(qset) * DIMENSION * 4,
            "dense_shared_KV_read_B": len(raw)}


def cliff_parameters():
    count = 8192
    count_only_ends = boundaries(np.zeros(count, dtype=np.int64))
    a = next(end for end in count_only_ends if end >= 4096)
    k = a // ETA_DENOMINATOR
    assert a + k + 1 in count_only_ends
    return count, a, k


def controls():
    # Count-only blocks can omit a whole rare-value prefix at a steep score cliff.
    count, a, k = cliff_parameters()
    last_weight_upper = Fraction(1, 1 << 32)
    # The native score cliff is 512/sqrt(128), so last_weight <= 2^-32.
    output_lower = k / (a + k + (count - a - k) * last_weight_upper)
    surrogate_upper = k * last_weight_upper / a
    energy_upper = Fraction(k, a + k)
    ratio_squared = (output_lower - surrogate_upper) ** 2 / energy_upper
    assert ratio_squared > Fraction(12, 100) ** 2
    # Signs in two unavailable residual coordinates are anticorrelated in the slopes.
    # Every dot here is 1/4, but taking independent extrema loses their compensation.
    slopes = [(1, 1, 0), (1, 0, 1)]
    query_coeff = [Fraction(-3, 4), 1, 1]
    actual = [sum(a * b for a, b in zip(query_coeff, d)) for d in slopes]
    raw_lower = sum(min(a * d[j] for d in slopes) for j, a in enumerate(query_coeff))
    raw_upper = sum(max(a * d[j] for d in slopes) for j, a in enumerate(query_coeff))
    assert min(actual) > 0 and raw_lower < 0 < raw_upper
    rank_energy_example = [0] * 128 + [1] * 127 + [1 << 40] + [1] * 257
    ends = boundaries(np.asarray(rank_energy_example, dtype=object))
    previous = total = 0
    for end in ends:
        new_total = total
        for t in range(previous + 1, end):
            new_total += rank_energy_example[t - 1]
            assert (t - previous) * ETA_DENOMINATOR <= previous
            assert (new_total - total) * ETA_DENOMINATOR <= total
        total = new_total + rank_energy_example[end - 1]
        previous = end
    one_block = [
        {"rank": r, "features": comb(DIMENSION + r, r),
         "one_FP32_value_per_feature_B": comb(DIMENSION + r, r) * DIMENSION * 4,
         "prior_BF16_opposite_pair_radius_approx": round(tanh(2**0.5) ** (r + 1), 8)}
        for r in (1, 2, 3, 4)
    ]
    return {"rank_only_rare_value_squared_ratio_lower": str(ratio_squared),
            "rank_only_cliff_rows": count,
            "rank_only_checkpoint_before_cliff_block": a, "rare_values_in_partial_block": k,
            "unseen_mass_control_RMS_error_above": "0.12",
            "count_plus_energy_invariants_checked_at_proper_prefixes": len(rank_energy_example) - len(ends),
            "strictly_monotone_box_rejection_actual_dots": [str(a) for a in actual],
            "box_endpoints": [str(raw_lower), str(raw_upper)], "moment_costs": one_block}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sizes", nargs="+", type=int, default=[4096, 16384, 65536])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    profiles = queries()
    panel = []
    for count in args.sizes:
        rows = fixture(count)
        raw, index, writer = snapshot(rows)
        cases = {tag: read_case(rows, q, raw, index) for tag, q in profiles.items()
                 if tag != "outside" or count == args.sizes[0]}
        panel.append({"n": count, "source_sha256": sha256(rows.tobytes()).hexdigest(),
                      "index_sha256": sha256(index).hexdigest(), "writer": writer, "queries": cases,
                      "four_head_shared_bill": grouped_bill(raw, index, profiles)})
    rows = fixture(259)
    raw, index, writer = snapshot(rows, all_carries=True)
    flat_raw, flat_index, _ = snapshot(rows)
    assert raw == flat_raw and index == flat_index
    carry = {"n": len(rows), "writer": writer, "index_sha256": sha256(index).hexdigest(),
             "result": read_case(rows, profiles["reverse"], raw, index)}
    result = {"seed": SEED, "dimension": DIMENSION, "inverse_eta": ETA_DENOMINATOR,
              "fixture": "synthetic finite original BF16, independent 128-axis monotone path in shuffled physical order",
              "line_B": 128, "panel": panel, "all_appends": carry, "controls": controls(),
              "numeric_edges": edge_cases()}
    contents = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if args.output:
        args.output.write_text(contents)
    else:
        print(contents, end="")


if __name__ == "__main__":
    main()
