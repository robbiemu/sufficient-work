#!/usr/bin/env python3
"""Certify finite lattice row sizes, exercise the 79-byte codec, and price the archived scans."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
import io
from itertools import accumulate
import json
from math import factorial, isqrt
from pathlib import Path
from random import Random

from kv_lattice_finite import MAX_SHELL, ShellIndex, bf16_units, convolve, nearest_block, scale_code, scale_fields
from replay_kv_coverage import IDENTITY, POLICIES, group_rows
from replay_kv_rank_value_composition import coverage_rows, full_rank_scan


FORMATS = {
    "e8_84": (84, 16, Fraction(23, 2048), Fraction(44922, 10**6)),
    "leech_e8_79": (79, 11, Fraction(111, 8192), Fraction(44940, 10**6)),
    "leech_e8_77": (77, 11, Fraction(121, 8192), Fraction(48989, 10**6)),
}
SOURCE = {
    "original": "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz",
    "follow-up": "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz",
    "coverage": "kv_decoder_coverage_groups_16k.csv.gz",
    "center": "kv_decoder_region_center_groups_16k.csv.gz",
    "compact": "kv_decoder_rank_value_composition_groups_16k.csv.gz",
    "adaptive": "kv_decoder_adaptive_rank_values_groups_16k.jsonl.gz",
    "scalar_original": "kv_decoder_coded_values_16k.json",
    "scalar_follow_up": "kv_decoder_coded_values_16k_follow_up.json",
}
MODELS = ("four_backing", "four_transfers", "seven_backing", "seven_transfers")
LAYOUTS = ("logical_tight", "logical_stride16", "padded_keys_tight", "padded_keys_stride16",
           "streams128_tight", "streams128_stride16")


def ceil_div(a, b):
    return -(-a // b)


def aligned(n, line):
    return line * ceil_div(n, line)


def radius_bounds():
    result = {}
    for name, (size, rho2, step, upper_error) in FORMATS.items():
        assert rho2 * step**2 <= upper_error**2
        budget = Fraction(9, 200) if size != 77 else Fraction(1, 20)
        assert upper_error < budget
        center = Fraction(129, 128) / step
        unit = 10**9
        floor = isqrt(rho2 * unit**2)
        lo = center + Fraction(floor, unit)
        hi = center + Fraction(floor + (floor**2 != rho2 * unit**2), unit)
        shell = lo**2 // 2
        assert shell == hi**2 // 2
        # Half of each centrally symmetric Voronoi cell is inward-facing.
        volume = 2 * (Fraction(22, 7) * (hi**2 + rho2)) ** 64 / factorial(64)
        max_points = int(volume)
        bits = (max_points - 1).bit_length()
        assert bits <= 8 * (size - 2)
        result[name] = {
            "row_bytes": size, "spacing_per_scale": str(step), "covering_radius_squared": rho2,
            "relative_error_squared": str(rho2 * step**2),
            "outward_relative_error": str(upper_error), "scaled_point_norm_upper": str(hi),
            "max_half_squared_norm": shell, "half_cell_volume_upper_index_bits": bits,
        }
    return result


def eisenstein_nonconstant(limit, power, multiplier):
    series = [0] * (limit + 1)
    for divisor in range(1, limit + 1):
        coefficient = multiplier * divisor**power
        for j in range(divisor, limit + 1, divisor):
            series[j] += coefficient
    return series


def theta_audit(index, formats):
    largest = max(f["max_half_squared_norm"] for f in formats.values())
    e4 = eisenstein_nonconstant(largest, 3, 240)
    e4[0] = 1
    # Write E6 = 1 - A so all inputs to integer coefficient packing are nonnegative.
    a = eisenstein_nonconstant(MAX_SHELL, 5, 504)
    e6_squared = [x - 2 * y for x, y in zip(convolve(a, a, MAX_SHELL), a)]
    e6_squared[0] += 1
    e4_mix = e4[:MAX_SHELL + 1]
    e4_cubed = convolve(convolve(e4_mix, e4_mix, MAX_SHELL), e4_mix, MAX_SHELL)
    numerators = [7 * x + 5 * y for x, y in zip(e4_cubed, e6_squared)]
    assert all(x >= 0 and x % 12 == 0 for x in numerators)
    leech = [x // 12 for x in numerators]
    assert index.shells == {"Leech": leech, "E8": e4_mix}
    leech2 = convolve(leech, leech, MAX_SHELL)
    leech4 = convolve(leech2, leech2, MAX_SHELL)
    mixed = list(accumulate(convolve(convolve(leech4, leech, MAX_SHELL), e4_mix, MAX_SHELL)))
    assert mixed == index.suffix[0]
    for _ in range(4):
        e4 = convolve(e4, e4, largest)
    pure = list(accumulate(e4))
    for name, fields in formats.items():
        n = fields["max_half_squared_norm"]
        count = (pure if name == "e8_84" else mixed)[n]
        bits = (count - 1).bit_length()
        assert bits <= fields["half_cell_volume_upper_index_bits"]
        fields.update(exact_points=count, exact_index_bits=bits)


def codec_audit(index):
    # Every transition, including unreachable subnormal-grid bins, is tested at
    # the two adjacent integer squared norms in units of the minimum BF16 value.
    for code in range(1, 265 * 128 + 1):
        octave, fraction = divmod(code - 1, 128)
        first = ceil_div((128 + fraction)**2 << (2 * octave), 1 << 14)
        assert scale_code(first - 1) < code <= scale_code(first)
    rng = Random(1118192)
    total = index.suffix[0][-1]
    probes = [0, 1, total - 1, total - 2, *(rng.randrange(total) for _ in range(80))]
    for rank in probes:
        assert index.product_rank(index.product_point(rank)) == rank
    component_probes = 0
    for kind in ("Leech", "E8"):
        for shell in (0, 1, 2, 3, 8, 47, 779, MAX_SHELL):
            start = 0
            for _, words, _, _, count in index.groups(kind, shell):
                extent = len(words) * count
                if extent:
                    for rank in {start, start + extent - 1, start + rng.randrange(extent)}:
                        point = index.shell_point(kind, shell, rank=rank)
                        assert sum(x*x for x in point) == 32 * shell
                        assert index.shell_point(kind, shell, point=point) == rank
                        component_probes += 1
                start += extent
            assert start == index.shells[kind][shell]
    fixtures = {
        "signed_zero": [0, 0x8000] * 64,
        "one_min_subnormal": [1] + [0] * 127,
        "all_min_subnormal": [1] * 128,
        "subnormal_normal_boundary": [0x7e, 0x807f, 0x80, 0x8081] * 32,
        "maximum_single": [0xff7f] + [0] * 127,
        "maximum_row": [0x7f7f] * 128,
        "mixed_extremes": [0xff7f, 1, 0x7f7e, 0x8001, 0x3f80, 0, 2, 0x7f7f] * 16,
        "uniform_octave": [rng.randrange(0x3f00, 0x4000) | (rng.getrandbits(1) << 15) for _ in range(128)],
    }
    for i in range(4):
        fixtures[f"random_words_{i}"] = [rng.randrange(0x7f80) | (rng.getrandbits(1) << 15) for _ in range(128)]
    results = {}
    for label, words in fixtures.items():
        units = [bf16_units(word) for word in words]
        norm2 = sum(x*x for x in units)
        payload = index.encode(words)
        decoded = index.decode(payload)
        code = int.from_bytes(payload[:2], "little")
        if norm2:
            m, e = scale_fields(code)
            scale = Fraction(m) * Fraction(2)**(e + 133)
            assert scale**2 <= norm2 < (Fraction(129, 128) * scale)**2
        else:
            assert payload == bytes(79)
        residual = sum((Fraction.from_float(v) * 2**133 - x)**2 for x, v in zip(units, decoded))
        assert residual <= 11 * Fraction(111, 8192)**2 * norm2
        results[label] = {
            "payload_hex": payload.hex(), "scale_code": code,
            "squared_relative_error": str(residual / norm2) if norm2 else "0",
        }
    # Check the three-byte lookup against a direct scan of all 8192 Leech cosets,
    # including half-grid ties where their enumeration order determines the bytes.
    for i in range(16):
        d = 1 if i < 8 else 1777
        target = [rng.randrange(-8 * d, 8 * d + 1) for _ in range(24)]
        assert nearest_block(target, d, "Leech") == nearest_block(target, d, "Leech", exhaustive=True)
    tables = [*index.tables.values(), *index.suffix, *index.shells.values()]
    return {"seed": 1118192, "scale_transitions": 33920, "product_inverse_checks": len(probes),
            "component_inverse_checks": component_probes, "matched_shells_per_lattice": MAX_SHELL + 1,
            "golay_lookup_vs_exhaustive": 16, "count_table_entries": sum(len(t) for t in tables),
            "count_table_bytes_fixed_width_per_table":
                sum(len(t) * ceil_div(max(t).bit_length(), 8) for t in tables),
            "row_fixtures": results}


def csv_by_identity(path):
    result = {}
    with gzip.open(path, "rt", newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[f] for f in IDENTITY[:3]) + tuple(int(row[f]) for f in IDENTITY[3:])
            assert key not in result
            result[key] = row
    return result


def joined(directory):
    paths = {name: directory / name_on_disk for name, name_on_disk in SOURCE.items()}
    base = coverage_rows(paths["coverage"])
    rank = group_rows(paths["original"], "original") | group_rows(paths["follow-up"], "follow-up")
    center, compact = csv_by_identity(paths["center"]), csv_by_identity(paths["compact"])
    adaptive = group_rows(paths["adaptive"])
    assert len(base) == 7168 and all(tab.keys() == base.keys() for tab in (rank, center, compact, adaptive))
    result = []
    for key, row in sorted(base.items()):
        n = key[4]
        r = rank[key]["methods"]["8"]
        logical = full_rank_scan(r, row, key)
        complete = n // 128
        coded = complete - r["raw_sealed_records"]
        streams = (64, complete, 512 * coded, 128 * 128 * coded, 256 * (n - 128 * coded))
        padded = (sum(aligned(s, 128) for s in streams) + aligned(4 * (complete + 1), 128)
                  + r["padded_rank_stored_bytes"])
        assert padded == r["padded_stored_key_bytes"] and logical <= padded and r["value_norm_bytes"] == 16
        backing = {name: row[f"{name}_backing_bytes"] for name in POLICIES if row[f"{name}_certified"]}
        transfers = dict(backing)
        for name in ("k1b", "combined"):
            if name in transfers:
                transfers[name] += row["joint_temporary_bytes"]
        if "k4a" in transfers:
            transfers["k4a"] += row["rank_refinement_batches"] * row["rank_values_per_scan_bytes"]
        b = min(backing.values())
        t = min(transfers.values())
        cent, comp, adapt = center[key], compact[key], adaptive[key]
        assert (cent["k3_center_certified"] == comp["compact_v128_certified"] == "1" and adapt["verified"]
                and float(cent["retention_floor"]) == adapt["retention_floor"] == row["retention_floor"]
                and int(comp["rank8_full_key_bytes"]) == logical
                and adapt["dense_bytes"] == row["dense_bytes"] == int(cent["dense_bytes"]))
        seven_b = min(b, int(cent["k3_center_backing_bytes"]), int(comp["compact_v128_backing_bytes"]),
                      adapt["backing_bytes"])
        seven_t = min(t, int(cent["k3_center_backing_bytes"]),
                      int(comp["compact_v128_backing_bytes"]) + int(comp["compact_v128_scratch_bytes"]),
                      adapt["value_reread_total_bytes"])
        result.append(dict(zip(IDENTITY, key), dense_bytes=n * 512, retention_floor=row["retention_floor"],
                           full_key_bytes=logical, padded_full_key_bytes=padded, four_backing=b,
                           four_transfers=t, seven_backing=seven_b, seven_transfers=seven_t))
    return result


def layout_cost(row, width, layout):
    stride = aligned(width, 16) if layout.endswith("_stride16") else width
    key = row["full_key_bytes"] if layout.startswith("logical_") else row["padded_full_key_bytes"]
    value = stride * row["position"]
    if layout.startswith("streams128_"):
        return key + aligned(value, 128) + 128
    return key + value + 16


def summary(rows):
    bands = {"all": rows, "floor_gt_80": [r for r in rows if r["retention_floor"] > 0.8]}
    assert len(bands["floor_gt_80"]) == 1106
    for cohort, workload in Counter((r["cohort"], r["workload"]) for r in rows):
        bands[f"{cohort}_{workload}"] = [r for r in rows if (r["cohort"], r["workload"]) == (cohort, workload)]
    assert all(len(g) == 1792 for k, g in bands.items() if k not in ("all", "floor_gt_80"))
    prices = {}
    for width in (77, 79, 84, 100):
        prices[width] = {}
        for layout in LAYOUTS:
            sections = {}
            for label, group in bands.items():
                shares = sorted(Fraction(layout_cost(r, width, layout), r["dense_bytes"]) for r in group)
                tail = shares[ceil_div(95 * len(shares), 100) - 1]
                sections[label] = dict(groups=len(group), p95=str(tail), p95_percent=float(100 * tail),
                                       at_most_half=sum(x <= Fraction(1, 2) for x in shares))
            prices[width][layout] = sections
    comparisons = {}
    for label in ("all", "floor_gt_80"):
        comparisons[label] = {}
        group = bands[label]
        for model in MODELS:
            by_budget = {}
            for p in range(46, 51):
                old = candidate = added = 0
                for row in group:
                    limit = p * row["dense_bytes"]
                    covered = 100 * row[model] <= limit
                    qualifies = 100 * layout_cost(row, 79, "logical_tight") <= limit
                    old += covered
                    candidate += qualifies
                    added += qualifies and not covered
                by_budget[p] = dict(baseline=old, lattice_alone=candidate, added=added, union=old + added)
            comparisons[label][model] = by_budget
    return prices, comparisons


def write_ledger(path, rows):
    with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
            fields = [*rows[0], "lattice79_backing_bytes", "new_four_backing_at_half", "new_four_transfers_at_half"]
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            for row in rows:
                cost = layout_cost(row, 79, "logical_tight")
                writer.writerow(dict(row, lattice79_backing_bytes=cost,
                                     new_four_backing_at_half=int(2*cost <= row["dense_bytes"] < 2*row["four_backing"]),
                                     new_four_transfers_at_half=int(2*cost <= row["dense_bytes"] < 2*row["four_transfers"])))


def arithmetic_transfer(directory):
    # The fixed-INT8 directed residual includes the nonnegative, value-independent
    # decoded_cap*(Z_hi-Z_lo). All the other residual terms can only increase it.
    gap_upper = Fraction(49, 10**8)
    arithmetic_upper = Fraction(103, 10**8)
    maxima = {}
    for source in ("scalar_original", "scalar_follow_up"):
        panels = json.loads((directory / SOURCE[source]).read_text())["panels"]
        for label, size in (("all", 3584), ("pg19", 1792), ("ruler", 1792)):
            fixed = panels[label]["methods"]["fixed_int8"]
            actual = Fraction.from_float(fixed["max_numeric_error_bound"])
            assert panels[label]["groups"] == size and 0 <= actual < gap_upper
            assert fixed["unverified_groups"] == fixed["exact_shift_retries"] == 0
        maxima[source] = panels["all"]["methods"]["fixed_int8"]["max_numeric_error_bound"]
    # Correctly rounded binary64 output adds a relative roundoff and an absolute
    # subnormal allowance in each coordinate, with Vmax >= 2**-133 when nonzero.
    cap = Fraction(21, 20)
    rounded_mean = cap * Fraction(2)**-53 + 12 * Fraction(2)**(-1075 + 133)
    assert 2 * cap * gap_upper + rounded_mean < arithmetic_upper
    assert all(upper + arithmetic_upper < Fraction(1, 20) for _, _, _, upper in FORMATS.values())
    return {"groups": 7168, "fixed_int8_max_numeric_error_bound": maxima,
            "relative_mass_gap_upper": str(gap_upper), "normalized_arithmetic_upper": str(arithmetic_upper),
            "arithmetic": "Exact dyadic sums using the archived first-pass lower weight endpoints, "
                          "one exact normalization and a correctly rounded binary64 output per coordinate."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", default=Path("artifacts"), type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--ledger", required=True, type=Path)
    args = parser.parse_args()
    formats = radius_bounds()
    index = ShellIndex()
    theta_audit(index, formats)
    fixtures = codec_audit(index)
    rows = joined(args.artifacts)
    prices, comparisons = summary(rows)
    write_ledger(args.ledger, rows)
    report = {
        "formats": formats, "cpu_codec": fixtures, "groups": len(rows), "prices": prices,
        "thresholds_79_logical_tight": comparisons,
        "frozen_exact_accumulation": arithmetic_transfer(args.artifacts),
        "inputs_sha256": {p: sha256((args.artifacts / p).read_bytes()).hexdigest() for p in SOURCE.values()},
        "group_ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
        "accounting": "One complete lossless key scan, one sequential historical V scan and a 16-byte norm pair. "
                      "Padded keys align base streams, rank directory and individual rank records to 128 bytes. "
                      "Stride16 rounds each V row to a 16-byte multiple. Streams128 also line-rounds the whole "
                      "V stream and the norm pair. P95 is the nearest rank over per-group fractions. "
                      "Transfers price comparator scratch and V rereads. Lattice lookup traffic, spills, extra "
                      "passes, cache updates and hardware traffic are unmeasured.",
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
