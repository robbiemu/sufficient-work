"""Independent arithmetic checks for the Li/K round synthesis. Stdlib only."""

from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import json
import math
import re
import struct
import zlib
from fractions import Fraction
from pathlib import Path
from urllib.parse import urlsplit
from zipfile import ZipFile


REVIEW = Path(__file__).resolve().parent
STUDY = REVIEW.parents[1]
LAYERS = (0, 13, 27)
TARGETS = ("mass_1_over_40", "RMS_value")
LINE = 128
ROW = 256


def fraction_string(a: int, b: int) -> str:
    return str(Fraction(a, b))


def distinct_key_witness(n: int) -> dict:
    """Both opposite queries act on k_i=e_1/i, including every original row."""
    levels_bits = n.bit_length()
    query = 32 * (levels_bits + 40)
    # For the positive query the gap to every other row exceeds Q/24.
    assert 11**2 < 128 < 12**2
    assert Fraction(query, 24) > levels_bits + 53
    sparse_upper = 1 + Fraction(n - 1, 2**(levels_bits + 13))
    assert sparse_upper < 1 + Fraction(1, 2**13)

    # For the negative query x_i=Q(1/i-1/n)/sqrt(128) is nonnegative.
    # 1-x_i <= exp(-x_i) <= 1/(1+x_i); use 11 < sqrt(128) < 12.
    scale = 1 << 32
    lower_ticks = 0
    upper_ticks = 0
    for i in range(1, n + 1):
        difference = query * (n - i)
        lower_denom = 11 * n * i
        lower_ticks += max(0, scale * (lower_denom - difference) // lower_denom)
        upper_base = 12 * n * i
        upper_denom = upper_base + difference
        upper_ticks += (scale * upper_base + upper_denom - 1) // upper_denom
    assert lower_ticks <= upper_ticks <= n * scale
    harmonic_bound = n - Fraction(query * (n - 1).bit_length(), 11)
    assert lower_ticks >= harmonic_bound * scale
    allowed_miss = Fraction(1, 40)
    required_fraction = (1 - allowed_miss) * lower_ticks / (scale * n)
    if n == 65536:
        assert required_fraction > Fraction(9602, 10000)
    return {
        "rows": n,
        "query_magnitude_both_signs": query,
        "positive_entire_grid_expected_hits_strict_upper": str(sparse_upper),
        "negative_first_level_expected_hits_lower": fraction_string(lower_ticks, scale),
        "negative_first_level_expected_hits_upper": fraction_string(upper_ticks, scale),
        "negative_reported_fraction_lower_at_expected_missed_HT_1_over_40": str(required_fraction),
    }


def stopped_ht_witness() -> dict:
    # One addressed maximizer k=e1 and one pool row k=0 under q=e1.
    # Its physical weight w=exp(-1/sqrt(128)) lies in (10/11,12/13).
    # The default second threshold 2**(-1/4) is below w since log(2)>1/2.
    low, high = Fraction(10, 11), Fraction(12, 13)
    assert low > Fraction(1, 2) and high < 1
    assert 8**2 < 128
    # On a first-level hit stop with pool HT contribution 1, else stop at w.
    # Its excess over the true w is w(1-w), decreasing for w>1/2.
    return {
        "first_default_threshold": "1",
        "second_default_threshold": "2^(-1/4)",
        "expected_stopped_pool_denominator": "2w-w^2",
        "bias_strictly_between": [str(high * (1 - high)), str(low * (1 - low))],
        "missed_realized_sample_weight_every_reached_level": 0,
    }


def issue_constants() -> dict:
    alpha, eta, tail = Fraction(1, 256), Fraction(1, 512), Fraction(1, 2**31)
    root_tail, fp32_round = Fraction(1, 2**15), Fraction(1, 350)
    assert root_tail**2 > tail and fp32_round**2 > Fraction(1, 2**17)
    native_bound = 2 * (alpha + root_tail + 2*eta) / ((1-eta)*(1-alpha-tail)) + fp32_round
    # 2^-10.5 < 1/1024 gives a rational bound for compact rounding.
    compact_bound = 2 * Fraction(9, 1000) + Fraction(1, 1024)
    assert max(native_bound, compact_bound) < Fraction(19, 1000)
    width = 201
    magnitudes = 1024 * (2*width + 11)
    field = (2*magnitudes).bit_length()
    assert field == 11 + (2*width + 10).bit_length()
    header_B = (width.bit_length() + 6) // 7
    frame_B = header_B + 128 * field // 8
    fixed_point_B = header_B + 128 * (2*width+22) // 8
    assert (frame_B, fixed_point_B) == (322, 6786)
    # Adjacent powers of two must have disjoint first-coordinate tolerances
    # even if the fixed second coordinate contributes its full RMS upper bound.
    radius = 2 * Fraction(19, 1000)
    assert (1 + radius) < 2 * (1 - radius)
    return {
        "strict_native_original_RMS_factor_upper": str(native_bound),
        "strict_growing_value_original_RMS_factor_upper": str(compact_bound),
        "value_width_example": width, "compact_field_bits": field,
        "whole_frame_B": frame_B, "previous_fixed_point_frame_B": fixed_point_B,
        "same_width_singleton_disjoint_messages": 2*width - 1,
    }


def earlier_evidence() -> dict:
    scalars = set()
    for word in range(65536):
        exponent, fraction = (word >> 7) & 255, word & 127
        if exponent < 255:
            units = fraction if exponent == 0 else (128 + fraction) << (exponent - 1)
            scalars.add(-units if word >> 15 else units)
    assert len(scalars) == 65279
    coordinates = [tuple(((i * (2*j + 1) + j*j) % 127) - 63 for j in range(128)) for i in range(128)]
    constants = [j for j, column in enumerate(zip(*coordinates)) if len(set(column)) == 1]
    assert constants == [63] and coordinates[0][63] == -31 and len(set(coordinates)) == 127
    assert coordinates[0] == coordinates[-1] and all(row[0] == row[127] for row in coordinates)
    root = STUDY.parents[2] / "artifacts/kv-key-discovery"
    with gzip.open(root / "paired.json.gz", "rt") as source:
        ordinary = json.load(source)["rows"]
    with gzip.open(root / "refined-rms.json.gz", "rt") as source:
        continued = json.load(source)["rows"]
    key = lambda r: (r["prompt"], r["layer"], r["group"], r["position"])
    ids = {key(r) for r in ordinary}
    assert ids == {key(r) for r in continued} and len(ids) == len(ordinary) == len(continued) == 256
    for row in ordinary:
        arm = row["arms"]["40"]["joint"]
        assert not arm["full_scan"] and arm["omitted_rows"] > 0
        assert len(arm["cap"]) == 6 and max(arm["cap"]) <= 0.025
    for row in continued:
        assert row["passes"] and not row["exact_fallback"] and row["retained_value_rows"] < row["n"]
        assert len(row["pressure"]) == 6 and max(row["pressure"]) <= 0.05
    with gzip.open(root / "formats.json.gz", "rt") as source:
        seals = {(r["prompt"], r["layer"], r["group"], r["pool"]): r["layouts"]["deflate"]
                 for r in json.load(source)["layouts"]}
    ordinary_by_key = {key(row): row for row in ordinary}
    published_labels = ("ordinary_keys_as_fraction_dense", "rms_keys_as_fraction_dense", "rms_kv_as_fraction_dense")
    bills = {workload: {label: [] for label in published_labels} for workload in ("pg19", "ruler")}
    for outcome in continued:
        row = ordinary_by_key[key(outcome)]
        arm = row["arms"]["40"]["joint"]
        n, pool = row["n"], row["pool"]
        assert (outcome["n"], outcome["pool"]) == (n, pool)
        layout = seals[row["prompt"], row["layer"], row["group"], pool]
        base = layout["fixed"] + layout["raw"] + layout["prefix"] + ROW * (n - pool)
        opened = sum(byte.bit_count() for byte in bytes.fromhex(arm["opened_hex"]))
        assert layout["raw_pages"] == 0 and opened == arm["lines"]
        assert 2 * opened + arm["omitted_rows"] == pool
        assert layout["packed"] + ROW * (n - pool) == base + LINE * (pool // 2)
        continued_lines = opened + outcome["extra_lines_for_rms"]
        assert n - pool + 2 * continued_lines == outcome["retained_value_rows"]
        group = bills[row["workload"]]
        dense_key = ROW * n
        continued_key = base + LINE * continued_lines
        both_values = ROW * (outcome["retained_value_rows"] + outcome["extra_sampled_value_rows"])
        group["ordinary_keys_as_fraction_dense"].append(Fraction(base + LINE * opened, dense_key))
        group["rms_keys_as_fraction_dense"].append(Fraction(continued_key, dense_key))
        group["rms_kv_as_fraction_dense"].append(Fraction(LINE + continued_key + both_values, 2 * dense_key))
    published = json.loads((root / "combined-summary.json").read_bytes())["p95"]
    quantiles = {}
    for workload, group in bills.items():
        quantiles[workload] = {}
        for label, fractions in group.items():
            size = len(fractions)
            assert size == 128
            p95 = sorted(fractions)[(95 * size + 99) // 100 - 1]
            assert float(p95) == published[workload][label]
            quantiles[workload][label] = str(p95)
    return {
        "finite_numerical_BF16_scalars": len(scalars),
        "modulo_fixture_distinct_keys": len(set(coordinates)),
        "modulo_fixture_constant_coordinate": constants[0],
        "prior_K3_ordinary_and_continued_RMS_calls": len(ids), "heads_per_call": 6,
        "ordinary_full_scans": 0, "continued_exact_fallbacks": 0,
        "p95_key_and_joint_traffic_before_mark_staging_from_masks_and_fields": quantiles,
    }


def npy_words(raw: bytes, dtype: str, shape: tuple) -> bytes:
    assert raw[:8] == b"\x93NUMPY\x01\x00"
    end = 10 + struct.unpack_from("<H", raw, 8)[0]
    header = ast.literal_eval(raw[10:end].decode("ascii"))
    assert header == {"descr": dtype, "fortran_order": False, "shape": shape}
    assert len(raw) - end == math.prod(shape) * int(dtype[-1])
    return raw[end:]


def native_identity() -> dict:
    folders = [STUDY / d / "capture" for d in ("native-screen", "heldout-native", "aggregate-native", "decode-workload")]
    manifests = [json.loads((d / "manifest.json").read_bytes()) for d in folders]
    fields = ("model", "revision", "model_files", "layers", "kv_group", "query_heads", "head_dimension")
    assert all(m[k] == manifests[0][k] for m in manifests for k in fields)
    assert manifests[0]["layers"] == list(LAYERS) and manifests[0]["query_heads"] == [0, 1]
    assert len({m["text_sha256"] for m in manifests}) == 3
    previous, consecutive = folders[-2:]
    a = npy_words((previous / "input-ids.npy").read_bytes(), "<u4", (16386,))
    b = npy_words((consecutive / "input-ids.npy").read_bytes(), "<u4", (16400,))
    assert b.startswith(a)
    for layer in LAYERS:
        name = f"layer-{layer:02}.npz"
        with ZipFile(previous / name) as old, ZipFile(consecutive / name) as new:
            for array in ("key_words.npy", "value_words.npy"):
                earlier = npy_words(old.read(array), "<u2", (16386, 128))
                longer = npy_words(new.read(array), "<u2", (16400, 128))
                assert longer.startswith(earlier)
            old_positions = struct.unpack("<4I", npy_words(old.read("query_positions.npy"), "<u4", (4,)))
            new_positions = struct.unpack("<18I", npy_words(new.read("query_positions.npy"), "<u4", (18,)))
            old_q = npy_words(old.read("query_words.npy"), "<u2", (4, 2, 128))
            new_q = npy_words(new.read("query_words.npy"), "<u2", (18, 2, 128))
            for j, position in enumerate(old_positions):
                k = new_positions.index(position)
                assert new_q[512*k:512*(k+1)] == old_q[512*j:512*(j+1)]
    return {
        "checkpoint": manifests[0]["revision"], "distinct_texts": 3,
        "matched_CPython_prefix_tokens": 16386, "matched_CPython_layer_KV_pairs": len(LAYERS),
        "matched_CPython_query_vectors": 4 * 2 * len(LAYERS),
        "positions_per_layer": [len(old_positions), len(new_positions)],
    }


def seal_boundary_inputs() -> dict:
    earlier = STUDY / "decode-workload/capture"
    later = STUDY / "seal-boundary/capture"
    original_n, final_n = 16400, 16583
    old_positions = (4096, 4097, *range(16384, 16400))
    bursts = (tuple(range(16439, 16455)), tuple(range(16567, 16583)))
    new_positions = bursts[0] + bursts[1]
    positions = old_positions + new_positions
    ids = npy_words((later / "input-ids.npy").read_bytes(), "<u4", (final_n,))
    old_ids = npy_words((earlier / "input-ids.npy").read_bytes(), "<u4", (original_n,))
    assert ids[:4*original_n] == old_ids
    a, b = [json.loads((folder / "manifest.json").read_bytes()) for folder in (earlier, later)]
    for field in ("model", "revision", "model_files", "text_sha256", "layers", "query_heads", "kv_group"):
        assert a[field] == b[field]
    for layer in LAYERS:
        name = f"layer-{layer:02}.npz"
        with ZipFile(earlier / name) as old, ZipFile(later / name) as new:
            for key in ("key_words.npy", "value_words.npy"):
                prefix = npy_words(old.read(key), "<u2", (original_n, 128))
                extended = npy_words(new.read(key), "<u2", (final_n, 128))
                assert extended[:len(prefix)] == prefix
            old_pos = npy_words(old.read("query_positions.npy"), "<u4", (len(old_positions),))
            new_pos = npy_words(new.read("query_positions.npy"), "<u4", (len(positions),))
            assert tuple(k for k, in struct.iter_unpack("<I", old_pos)) == old_positions
            assert tuple(k for k, in struct.iter_unpack("<I", new_pos)) == positions
            previous_q = npy_words(old.read("query_words.npy"), "<u2", (len(old_positions), 2, 128))
            current_q = npy_words(new.read("query_words.npy"), "<u2", (len(positions), 2, 128))
            assert current_q[:len(previous_q)] == previous_q
    views = {}
    for label, group in (("first_burst", bursts[0]), ("second_burst", bursts[1]),
                         ("all_new", new_positions), ("prior_long_and_new", old_positions[2:]+new_positions)):
        fine_sizes = [(position+1-64)//128 for position in group]
        full_sizes = [(position+1)//128 for position in group]
        views[label] = {
            "calls_per_layer": len(group), "through_rows": group[-1]+1,
            "fine_pool_histogram_in_blocks": {str(g): fine_sizes.count(g) for g in sorted(set(fine_sizes))},
            "full_key_pool_histogram_in_blocks": {str(g): full_sizes.count(g) for g in sorted(set(full_sizes))},
            "common_three_layer_ingress_and_IO_B": len(LAYERS)*(2*ROW*(group[-1]+1) + 1536*len(group)),
        }
    assert views["all_new"]["fine_pool_histogram_in_blocks"] == {"127": 8, "128": 16, "129": 8}
    return {
        "same_checkpoint_and_text": b["revision"], "matched_token_prefix": original_n,
        "matched_earlier_original_KV_words": len(LAYERS)*2*128*original_n,
        "matched_earlier_two_head_queries_by_layer": len(LAYERS)*len(old_positions),
        "fine_sealing_zero_based_positions": [16447, 16575], "views": views,
    }


def frame_extent(event: dict) -> int:
    actual = min(event["candidates"], key=lambda candidate: (candidate["frame_B"], candidate["id"]))
    assert actual == event["winner"]
    assert actual["frame_B"] == LINE * (1 + (actual["payload_B"] + LINE - 1) // LINE)
    return actual["frame_B"]


def legacy_lifecycle() -> dict:
    review = STUDY / "review/decode-workload"
    with (STUDY / "decode-workload/lifecycle.csv").open(newline="") as source:
        reported = {
            (row["layer"], row["criterion"], row["fine_publication"], row["method"]):
                int(row["build_plus_cold_B"])
            for row in csv.DictReader(source) if row["span"] == "long_sixteen"
        }
    fixed = {target: {method: 0 for method in ("cap", "chord", "quadratic", "append_complete_blocks")}
             for target in TARGETS}
    mixed = {target: 0 for target in TARGETS}
    every_seal = {target: 0 for target in TARGETS}
    for layer in LAYERS:
        backing = json.loads((review / f"backing-{layer:02}.json").read_bytes())
        decisions = json.loads((review / f"decisions-{layer:02}.json").read_bytes())["calls"]
        calls = [call for call in decisions if call["rows"] > 16384]
        assert [call["rows"] for call in calls] == list(range(16385, 16401))
        snapshots = backing["fine_snapshots"]
        g = len(snapshots)
        keys = len(backing["blocks"])
        assert g == 127 and keys == 128
        f = sum(map(frame_extent, backing["blocks"]))
        fine_B = snapshots[-1]["global_snapshot_write_B"]
        raw_fine_B = LINE + 8704 * g
        base_writer = g * (128 * ROW + 8704) + LINE * (2 * g + 1) + raw_fine_B + fine_B
        spectral_writer = 256 * g + LINE * (1 + 4 * g - (g + 63) // 64)
        norm_writer = (128 * ROW + 256) * g
        append_writer = keys * 128 * ROW + f + LINE * (1 + 4 * keys - (keys + 15) // 16)
        extra_old_global_snapshots = sum(
            LINE + 8704 * snap["seal"] + snap["global_snapshot_write_B"]
            for snap in snapshots[:-1]
        )
        for target in TARGETS:
            rms = target == "RMS_value"
            costs = {"cap": base_writer, "chord": base_writer + spectral_writer,
                     "quadratic": base_writer + spectral_writer, "append_complete_blocks": append_writer}
            for call in calls:
                n = call["rows"]
                assert call["pool"] == g * 128 and call["fine_B"] == fine_B
                for arm in call["compact"]:
                    if arm["criterion"] != target:
                        continue
                    method = arm["arm"]
                    spectral = (LINE + 256 * g + LINE * ((g + 63) // 64)) if method != "cap" else 0
                    selected_B = ROW * (arm["bought_original_K_rows"] + arm["bought_original_V_rows"])
                    cold_B = selected_B + fine_B + spectral + (256 * g if rms else 0)
                    assert cold_B == arm["cold_source_index_B"]
                    costs[method] += cold_B
                full = call["controls"][target]["full"]
                cold_K = f + LINE * (1 + (keys + 15) // 16) + ROW * (n - 128 * keys)
                costs["append_complete_blocks"] += cold_K + ROW * full["V_rows"] + (256 * g if rms else 0)
            if rms:
                costs = {method: price + norm_writer for method, price in costs.items()}
            for method, price in costs.items():
                assert price == reported[(str(layer), target, "requested_pools", method)]
                fixed[target][method] += price
            expensive = costs["quadratic"] + extra_old_global_snapshots
            assert expensive == reported[(str(layer), target, "every_fine_seal", "quadratic")]
            every_seal[target] += expensive
            mixed[target] += costs["cap" if layer == 27 else "append_complete_blocks"]
    return {
        "cold_calls_per_target": 48,
        "three_layer_requested_snapshot_build_plus_cold_B": fixed,
        "three_layer_every_global_seal_quadratic_B": every_seal,
        "post_hoc_append_K_layers_0_13_cap_layer_27_B": mixed,
        "fixed_quadratic_savings_against_fixed_append_K_B": {
            target: fixed[target]["append_complete_blocks"] - fixed[target]["quadratic"] for target in TARGETS
        },
    }


def append_fine_delta() -> dict:
    fine_arms = {"cap", "chord", "quadratic", "fine_eager"}
    new = STUDY / "append-fine"
    old = STUDY / "decode-workload"
    phases = {"early_two": [(31, 2)], "long_sixteen": [(127, 16)], "all_eighteen": [(31, 2), (127, 16)]}
    with (old / "lifecycle.csv").open(newline="") as source:
        previous = {(r["layer"], r["span"], r["criterion"], r["method"]): r
                    for r in csv.DictReader(source) if r["fine_publication"] == "requested_pools"}
    with (new / "lifecycle.csv").open(newline="") as source:
        next_frames = {(r["layer"], r["phase"], r["criterion"], r["method"]): r
                       for r in csv.DictReader(source) if r["fine_publication"] == "append_fine_frames"}
    assert set(previous) == set(next_frames)
    primary = {}
    for layer in LAYERS:
        directory = new / f"results/layer-{layer:02}"
        frames = (directory / "frames.bin").read_bytes()
        snapshots = json.loads((STUDY / f"review/decode-workload/backing-{layer:02}.json").read_bytes())["fine_snapshots"]
        extents = {}
        for g in (31, 127):
            desc = (directory / f"root-{g:03}.bin").read_bytes()
            ends = (directory / f"ends-{g:03}.bin").read_bytes()
            offsets = struct.unpack(f"<{g}Q", ends[:8*g])
            assert len(desc) == LINE and len(ends) == LINE * ((g + 15) // 16) and not any(ends[8*g:])
            assert all(y > x and y % LINE == 0 for x, y in zip((0, *offsets), offsets))
            assert offsets[-1] <= len(frames) and (g < 127 or offsets[-1] == len(frames))
            assert all(frames[x:x+4] == b"AFF1" for x in (0, *offsets[:-1]))
            extents[g] = (offsets[-1], len(desc) + len(ends) + offsets[-1])
        for phase, calls in phases.items():
            g = calls[-1][0]
            old_build = g * (32768 + 8704) + LINE * (2 * g + 1)
            old_build += sum(LINE + 8704 * u + snapshots[u-1]["global_snapshot_write_B"] for u, _ in calls)
            new_build = 32768 * g + extents[g][0] + LINE * (1 + 4 * g - (g + 15) // 16)
            build_delta = new_build - old_build
            cold_delta = sum(count * (extents[u][1] - snapshots[u-1]["global_snapshot_write_B"])
                             for u, count in calls)
            for k, current in next_frames.items():
                layer_key, phase_key, _, method = k
                if layer_key != str(layer) or phase_key != phase:
                    continue
                initial = previous[k]
                for field, delta in (("build_B", build_delta), ("cold_sum_B", cold_delta),
                                     ("build_plus_cold_B", build_delta + cold_delta)):
                    if method not in fine_arms:
                        delta = 0
                    assert int(current[field]) - int(initial[field]) == delta
            if phase == "long_sixteen":
                primary[layer] = (build_delta, cold_delta)
    panel = {target: {} for target in TARGETS}
    for target in TARGETS:
        def total(phase: str, method: str, field: str = "build_plus_cold_B") -> int:
            return sum(int(next_frames[(str(layer), phase, target, method)][field]) for layer in LAYERS)

        quad = total("long_sixteen", "quadratic")
        immediate = total("long_sixteen", "append_complete_blocks")
        mixed = sum(int(next_frames[(str(k), "long_sixteen", target, "cap" if k == 27 else "append_complete_blocks")]
                        ["build_plus_cold_B"]) for k in LAYERS)
        panel[target] = {
            "long_quadratic_B": quad, "long_append_K_B": immediate, "mixed_B": mixed,
            "quad_savings_over_append_K_B": immediate - quad,
            "quad_excess_over_whole_prefix_seven_cold_B": total("long_sixteen", "quadratic", "cold_sum_B")
                        - total("long_sixteen", "whole_prefix_seven", "cold_sum_B"),
            "all_eighteen_quad_minus_immediate_K_B": total("all_eighteen", "quadratic")
                        - total("all_eighteen", "append_complete_blocks"),
        }
    return {
        "shared_primary_build_change_B": sum(x for x, _ in primary.values()),
        "shared_primary_cold_change_B": sum(y for _, y in primary.values()),
        "comparison": panel,
    }


def address_sets(records: bytes, references: dict, n: int) -> dict:
    ids = {}
    for label, ref in references.items():
        start, size = ref["start_B"], ref["payload_B"]
        inflater = zlib.decompressobj()
        words = inflater.decompress(records[start:start+size]) + inflater.flush()
        assert inflater.eof and not inflater.unused_data and not inflater.unconsumed_tail
        assert hashlib.sha256(words).hexdigest() == ref["u32le_sha256"]
        rows = {i for (i,) in struct.iter_unpack("<I", words)}
        assert len(rows) == ref["count"] == len(words) // 4 and all(i < n for i in rows)
        ids[label] = rows
    assert ids["V_first_paid_order"] == ids["head0_retained_order"] | ids["head1_retained_order"]
    return ids


def eight_bit_control() -> dict:
    study = STUDY / "finer-cap"
    with (study / "lifecycle.csv").open(newline="") as stream:
        bills = {(r["layer"], r["phase"], r["criterion"], r["method"]): r for r in csv.DictReader(stream)}
    sources = ("K_first_paid_order", "V_first_paid_order", "head0_retained_order", "head1_retained_order")
    checked = 0
    for layer in LAYERS:
        folder = study / f"results/layer-{layer:02}"
        archive = (folder / "frames.bin").read_bytes()
        records = (folder / "decision-addresses.zstreams").read_bytes()
        calls = json.loads((study / f"results/receipt-{layer:02}.json").read_bytes())["calls"]
        sums = {(phase, target): 0 for phase in ("early_two", "long_sixteen", "all_eighteen") for target in TARGETS}
        for call in calls:
            n = call["rows"]
            g = (n - 64) // 128
            ends = (folder / f"ends-{g:03}.bin").read_bytes()
            body = struct.unpack_from("<Q", ends, 8*(g-1))[0]
            fine = body + (folder / f"root-{g:03}.bin").stat().st_size + len(ends)
            assert body <= len(archive) and g == call["eligible_blocks"]
            phase = "early_two" if n < 16385 else "long_sixteen"
            for dec in call["decisions"]:
                assert set(dec["diagnostic_address_streams"]) == set(sources)
                ids = address_sets(records, dec["diagnostic_address_streams"], n)
                assert ids["V_first_paid_order"] <= ids["K_first_paid_order"]
                assert set(range(128*g, n)) <= ids["V_first_paid_order"]
                target = dec["criterion"]
                cold = fine + ROW * (len(ids[sources[0]]) + len(ids[sources[1]]))
                cold += 256 * g if target == "RMS_value" else 0
                assert cold == dec["cold_B"]
                sums[phase, target] += cold
                sums["all_eighteen", target] += cold
                checked += 1
        for (phase, target), cold in sums.items():
            g = 31 if phase == "early_two" else 127
            end = (folder / f"ends-{g:03}.bin").read_bytes()
            encoded = struct.unpack_from("<Q", end, 8*(g-1))[0]
            build = g * 32768 + encoded + LINE * (1 + 4*g - (g+15)//16)
            build += g * (32768+256) if target == "RMS_value" else 0
            claim = bills[str(layer), phase, target, "cap8"]
            assert int(claim["cold_sum_B"]) == cold and int(claim["build_B"]) == build
            assert int(claim["build_plus_cold_B"]) == build + cold
    results = {}
    for target in TARGETS:
        three = {k[3]: int(v["build_plus_cold_B"]) for k, v in bills.items()
                 if k[:3] == ("all_three_layers", "long_sixteen", target)}
        winners = []
        for layer in LAYERS:
            cheapest = min((int(v["build_plus_cold_B"]), k[3]) for k, v in bills.items()
                           if k[:3] == (str(layer), "long_sixteen", target))
            winners.append(cheapest)
        assert min(three, key=three.get) == "cap8" and len(three) == 10
        results[target] = {"cap8_B": three["cap8"], "fixed_quadratic_minus_cap8_B": three["quadratic"] - three["cap8"],
                           "post_hoc_layer_minima_B": sum(bill for bill, _ in winners),
                           "post_hoc_minimizers_0_13_27": [name for _, name in winners]}
    return {"two_head_cold_decisions_with_address_streams_checked": checked, "long_lifecycle": results}


def compact_spill_sensitivity() -> dict:
    results = {}
    for corpus in ("alice", "cpython"):
        fractions = []
        for layer in LAYERS:
            ledger = STUDY / f"review/small-scratch/{corpus}-{layer:02}.json"
            for call in json.loads(ledger.read_bytes())["calls"]:
                arms = {(r["arm"], r["criterion"]): r for r in call["results"]}
                for target in TARGETS:
                    quad, cap = arms["quadratic", target], arms["cap", target]
                    saving = cap["cold_B"] - quad["cold_B"]
                    assert cap["private"] is None and saving > 0
                    extra = quad["private"]["logical_named_traffic_B"]
                    assert extra == quad["private"]["logical_reads_B"] + quad["private"]["logical_writes_B"]
                    threshold = Fraction(saving, extra)
                    assert 0 < threshold < Fraction(3, 25)
                    fractions.append((threshold, layer, call["rows"], target, saving, extra))
        assert len(fractions) == 24
        lo, hi = min(fractions), max(fractions)
        results[corpus] = {label: {"break_even_fraction": str(r[0]), "layer": r[1], "rows": r[2],
                                   "criterion": r[3], "saved_backing_B": r[4], "additional_named_access_B": r[5]}
                           for label, r in (("minimum", lo), ("maximum", hi))}
    return {"panels": results, "comparisons_lost_with_12_percent_additional_access_surcharge": 48}


def boundary_archive_size(ends_path: Path, root_path: Path, count: int) -> tuple[int, int]:
    ends = ends_path.read_bytes()
    assert root_path.stat().st_size == LINE and len(ends) == LINE * ((count+15)//16)
    offsets = struct.unpack_from(f"<{count}Q", ends)
    assert not any(ends[8*count:]) and all(y > x and y % LINE == 0 for x, y in zip((0, *offsets), offsets))
    return offsets[-1], offsets[-1] + LINE + len(ends)


def check_boundary_transport(folder: Path, layer: int, events: list) -> int:
    data = (folder / "whole-frames.bundle").read_bytes()
    magic, count, _ = struct.unpack_from("<8sI8s", data)
    assert magic == b"SKZF\x01\0\0\0" and count == len(events) == 32
    inflater = zlib.decompressobj()
    entries = inflater.decompress(data[20:]) + inflater.flush()
    assert inflater.eof and not inflater.unused_data and not inflater.unconsumed_tail
    capture = STUDY / "seal-boundary/capture" / f"layer-{layer:02}.npz"
    with ZipFile(capture) as archive:
        native = npy_words(archive.read("key_words.npy"), "<u2", (16583, 128))
    form = struct.Struct("<IIII32s128s")
    entry_offset = source_offset = bytes_published = 0
    measured = hashlib.sha256()
    for event in events:
        p, added, length, fallback, digest, header = form.unpack_from(entries, entry_offset)
        entry_offset += form.size
        assert event["position"] == p and event["winner"]["frame_B"] == length
        assert event["winner"]["frame_sha256"] == digest.hex() and header[:4] == b"KZ01"
        assert header[4] == event["winner"]["id"] and added == (p+1)*ROW - source_offset
        assert entries[entry_offset:entry_offset+added] == native[source_offset:(p+1)*ROW]
        entry_offset += added
        source_offset = (p+1)*ROW
        assert fallback in (0, length)
        if fallback:
            assert hashlib.sha256(entries[entry_offset:entry_offset+fallback]).digest() == digest
            entry_offset += fallback
        measured.update(struct.pack("<II", p, length) + digest)
        bytes_published += length
    observed = json.loads((REVIEW / "measured-whole-frames.json").read_bytes())["layers"][str(layer)]
    assert entry_offset == len(entries) and source_offset == len(native)
    assert bytes_published == observed["total_frame_B"] and measured.hexdigest() == observed["position_length_digest_list_sha256"]
    return bytes_published


def seal_boundary_costs() -> dict:
    study = STUDY / "seal-boundary"
    cap, quad, block, prefix, raw = methods = ("cap8", "quadratic", "append_complete_blocks", "whole_prefix_seven", "raw_K")
    route = {0: cap, 13: block, 27: quad}
    first, second = tuple(range(16439, 16455)), tuple(range(16567, 16583))
    old = tuple(range(16384, 16400))
    new = first + second
    phases = {"burst_1": first, "burst_2": second, "new_32": new, "combined_48": old + new}
    phases.update({"burst_1_pre": first[:8], "burst_1_post": first[8:],
                   "burst_2_pre": second[:8], "burst_2_post": second[8:]})
    with (study / "lifecycle.csv").open(newline="") as stream:
        claimed = {(r["phase"], r["layer"], r["criterion"], r["method"]): r for r in csv.DictReader(stream)}
    with (STUDY / "finer-cap/calls.csv").open(newline="") as stream:
        earlier = {(int(r["layer"]), int(r["position"]), r["criterion"], m): int(r[m])
                   for r in csv.DictReader(stream) if int(r["position"]) in old for m in methods}
    prices = {}
    checked, streams, physical_whole_K_B, failed = 0, 0, 0, []
    for layer in LAYERS:
        folder = study / "results" / f"layer-{layer:02}"
        fine, full = folder / "fine", folder / "full"
        extents = {}
        for count in (127, 128, 129):
            for method in (cap, quad):
                extents[method, count] = boundary_archive_size(
                    fine / f"{method}-ends-{count}.bin", fine / f"{method}-root-{count}.bin", count)
            extents[block, count] = boundary_archive_size(
                full / f"full_ends-{count}.bin", full / f"full_root-{count}.bin", count)
        for method, body in ((cap, fine / f"{cap}-frames.bin"), (quad, fine / f"{quad}-frames.bin"),
                             (block, full / "append-frames.bin")):
            assert extents[method, 129][0] == body.stat().st_size
        latest = json.loads((full / "writer.json").read_bytes())
        physical_whole_K_B += check_boundary_transport(full, layer, latest["whole_prefixes"])
        whole = {r["position"]: frame_extent(r) for r in latest["whole_prefixes"]}
        older = json.loads((STUDY / f"review/decode-workload/backing-{layer:02}.json").read_bytes())
        whole.update({r["position"]: frame_extent(r[prefix]) for r in older["calls"] if r["position"] in old})
        for p in new:
            physical = full / f"whole-{p}.kz"
            if physical.is_file():
                assert whole[p] == physical.stat().st_size
        cold = {(p, t, m): earlier[layer, p, t, m] for p in old for t in TARGETS for m in methods}
        for reader in (fine, full):
            log = json.loads((reader / "receipt.json").read_bytes())["calls"]
            address_bytes = (reader / "addresses.zstreams").read_bytes()
            assert tuple(c["position"] for c in log) == new
            for call in log:
                p = call["position"]
                n, fine_count, full_count = p+1, (p+1-64)//128, (p+1)//128
                assert call["rows"] == n and call["fine_blocks"] == fine_count
                for r in call["decisions"]:
                    m, t = r["method"], r["criterion"]
                    assert (p, t, m) not in cold
                    if r["status"] != "issued":
                        failed.append([layer, p, t, m])
                        cold[p, t, m] = None
                        continue
                    ids = address_sets(address_bytes, r["diagnostic_address_streams"], n)
                    v = ids["V_first_paid_order"]
                    assert set(range(128*fine_count, n)) <= v
                    paid = ROW * len(v) + (256*fine_count if t == "RMS_value" else 0)
                    if m in (cap, quad):
                        assert v <= ids["K_first_paid_order"]
                        paid += ROW * len(ids["K_first_paid_order"]) + extents[m, fine_count][1]
                        if m == quad:
                            spec = LINE + 256*fine_count + LINE*((fine_count+63)//64)
                            assert spec == (fine / f"quadratic-spectrum-{fine_count}.bin").stat().st_size
                            paid += spec
                    else:
                        k = {raw: ROW*n, prefix: whole[p], block: extents[block, full_count][1] + ROW*(n%128)}
                        paid += k[m]
                    assert paid == r["cold_B"] and r["postdecision_gate_and_word_checks"]
                    cold[p, t, m] = paid
                    checked += 1
                    streams += len(ids)
        assert all((p, t, m) in cold for p in new for t in TARGETS for m in methods)

        for phase, positions in phases.items():
            n = positions[-1]+1
            g, b = (n-64)//128, n//128
            for m in methods:
                build = 0
                if m == prefix:
                    build = sum(ROW*(p+1) + whole[p] for p in positions)
                if m in (cap, quad, block):
                    count = b if m == block else g
                    build = 32768*count + extents[m, count][0] + LINE*(1 + 4*count - (count+15)//16)
                if m == quad:
                    build += 256*g + LINE*(1 + 4*g - (g+63)//64)
                for t in TARGETS:
                    const = build + (g*(32768+256) if t == "RMS_value" else 0)
                    calls = [cold[p, t, m] for p in positions]
                    price = None if None in calls else const + sum(calls)
                    reported = claimed[phase, str(layer), t, m]
                    assert int(reported["build_B"]) == const
                    assert (None if reported["build_plus_cold_B"] == "" else int(reported["build_plus_cold_B"])) == price
                    common = 512*n + 1536*len(positions)
                    assert int(reported["common_original_KV_ingress_B"]) + int(reported["common_Q_and_FP32_output_B"]) == common
                    if price is not None:
                        assert int(reported["including_common_B"]) == price + common
                    prices[phase, layer, t, m] = price
    totals = {}
    for phase in phases:
        totals[phase] = {}
        for t in TARGETS:
            bills = {}
            for m in (*methods, "preselected_layer_route"):
                entries = [prices[phase, l, t, route[l] if m == "preselected_layer_route" else m] for l in LAYERS]
                cost = None if None in entries else sum(entries)
                stated = claimed[phase, "all", t, m]["build_plus_cold_B"]
                assert (None if stated == "" else int(stated)) == cost
                bills[m] = cost
            totals[phase][t] = bills
    ranking = {}
    for t in TARGETS:
        selected = [min((prices["new_32", l, t, m], m) for m in methods
                        if prices["new_32", l, t, m] is not None) for l in LAYERS]
        ranking[t] = {
            "cheapest_fixed_method_each_layer_0_13_27": [item[1] for item in selected],
            "retrospective_minimum_B": sum(item[0] for item in selected),
            "preselected_layer_13_append_K_minus_cap8_B": prices["new_32", 13, t, block] - prices["new_32", 13, t, cap],
        }
    first_pre, second_post = totals["burst_1_pre"][TARGETS[0]], totals["burst_2_post"][TARGETS[1]]
    return {"issued_two_head_cold_decisions": checked, "decoded_address_streams": streams, "failures": failed,
            "physical_whole_K_frame_B_matched_to_bundle_headers_and_native_K": physical_whole_K_B,
            "construction_plus_cold_B": {k:totals[k] for k in ("burst_1","burst_2","new_32","combined_48")},
            "first_preseal_8_ordinary_cap8_minus_quadratic_B": first_pre[cap] - first_pre[quad],
            "second_postseal_8_RMS_preselected_minus_cap8_B": second_post["preselected_layer_route"] - second_post[cap],
            "new_32_per_layer": ranking}


def source_links() -> dict:
    register = json.loads((REVIEW / "subjects.json").read_bytes())
    subjects = register["reviewed"] | register["root_support_at_freeze"]
    counts = {}
    for name, subject in subjects.items():
        source = (REVIEW / subject["archived_as"]).read_bytes()
        assert hashlib.sha256(source).hexdigest() == subject["sha256"]
        if not name.endswith(".md"):
            continue
        local = anchors = 0
        for target in re.findall(r"\]\(([^()\s]+)\)", source.decode()):
            parts = urlsplit(target)
            if parts.scheme:
                continue
            local += 1
            path = STUDY / (parts.path or name)
            assert path.is_file(), (name, target)
            if parts.fragment:
                headings = [s.lstrip("#").strip().lower() for s in path.read_text().splitlines() if s.startswith("#")]
                slugs = {re.sub(r"[^\w\- ]", "", s).replace(" ", "-") for s in headings}
                assert parts.fragment in slugs, (name, target)
                anchors += 1
        counts[name] = {"local_targets": local, "named_anchors": anchors}
    return counts


def wrapper_correction() -> dict:
    directory = STUDY / "seal-boundary"
    archive = directory / "archive/wrapper-initial"

    def manifest(path: Path) -> dict:
        return {name: digest for digest, name in (line.split(None, 1) for line in path.read_text().splitlines())}

    old = manifest(archive / "SHA256SUMS")
    new = manifest(directory / "SHA256SUMS")
    assert len(old) == 152 and len(new) == 157 and old.keys() <= new.keys()
    changed = sorted(name for name in old if old[name] != new[name])
    assert changed == ["README.md", "reproduce.sh"]
    assert hashlib.sha256((archive / "reproduce.sh").read_bytes()).hexdigest() == old["reproduce.sh"]
    assert hashlib.sha256((directory / "reproduce.sh").read_bytes()).hexdigest() == new["reproduce.sh"]
    assert "ModuleNotFoundError" in (archive / "failure.log").read_text()
    return {"prior_entries": len(old), "corrected_entries": len(new), "changed_existing_files": changed,
            "identical_existing_files": len(old) - len(changed), "added_evidence": sorted(new.keys() - old.keys())}


if __name__ == "__main__":
    result = {
        "reviewed_synthesis_local_links": source_links(),
        "continuation_reproduction_wrapper_correction": wrapper_correction(),
        "same_keys_opposite_queries": [distinct_key_witness(n) for n in (257, 65536)],
        "stopped_HT_with_perfect_candidates": stopped_ht_witness(),
        "deterministic_issuer_constants": issue_constants(),
        "original_repair_and_pinned_K3_receipts": earlier_evidence(),
        "native_input_sharing": native_identity(),
        "legacy_global_fine_accounting": legacy_lifecycle(),
        "common_immutable_fine_format_delta": append_fine_delta(),
        "eight_bit_control_from_paid_addresses": eight_bit_control(),
        "boundary_trajectory_and_publication_schedule": seal_boundary_inputs(),
        "compact_placement_sensitivity": compact_spill_sensitivity(),
        "boundary_control_costs_from_paid_addresses": seal_boundary_costs(),
    }
    print(json.dumps(result, sort_keys=True, indent=2))
