#!/usr/bin/env python3
"""Measure bounded packed caches and compressed mass state for joint value-page and BF16-key upgrading."""

import argparse
import gzip
import json
import tracemalloc
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from time import process_time
from unittest import TestCase

import numpy as np
from kv_boxed_value_pages import Headers
from kv_cert_intervals import norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_compact_boxed_state import (
    MIDDLE,
    PHASED,
    POLICIES,
    RELEASED,
    run,
    touched_lines,
)
from kv_guarded_e8_values import decode_columns, encode_columns
from kv_mixed_rank_native import pack_keys
from replay_kv_boxed_value_pages import PAGE, POLICY, Windows, growing, planned
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import RADIUS_CALIBRATION, codecs, read_input
from replay_kv_selective_lattice import (
    ARTIFACTS,
    IDENTITY,
    digest,
    identity,
    stream_name,
)
from replay_kv_streaming_lattice import select_panel
from summarize_kv_guarded_e8 import cuts, save

PRIOR = "kv_decoder_boxed_value_pages_groups_16k.jsonl.gz"
POLICY_SETS = {"main": POLICIES, "phased": PHASED, "middle": MIDDLE, "released": RELEASED}


def serving_format(args):
    short, long, choice = codecs(args.short_library, args.long_library, args.artifacts, False)
    c = json.loads((args.artifacts / RADIUS_CALIBRATION).read_bytes())
    return short, long, choice, np.asarray(c["levels"]) / c["denominator"]


def prepare(words, codec_args):
    raw = expand_bf16(words)
    columns = encode_columns(words, POLICY, *codec_args)
    cap_hi = norm_bounds(raw)[1].max(initial=0.0)
    point, _, _ = decode_columns(columns, len(words), cap_hi, POLICY, *codec_args)
    return columns, Headers.build(raw, point)


def write_json(path, result):
    def convert(x):
        if isinstance(x, np.generic):
            return x.item()
        raise TypeError(type(x).__name__)

    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(result, default=convert, allow_nan=False, separators=(",", ":")) + "\n")
    partial.replace(path)


def run_stream(args, rows, measured):
    first = rows[0]
    nmax = max(r["position"] for r in rows)
    key, vals, queries, source = read_input(args, first, nmax)
    raw = expand_bf16(vals)
    lo, hi = norm_bounds(raw)
    fmt = serving_format(args)
    columns, header = prepare(vals[:nmax], fmt)
    packed = pack_keys(key[:nmax], mixed_library=args.mixed_library)
    result = {"source_layer_sha256": source, "values_sha256": digest(b"".join(columns)), "rows": nmax, "groups": []}
    for r in rows:
        n = r["position"]
        ref = dense_reference_bounds(queries[n], expand_bf16(key[: n + 1]), raw[: n + 1])
        g = dict(**{k: r[k] for k in IDENTITY}, panel=r["panel"], dense_bytes=512 * n, methods={})
        cap = lo[: n + 1].max(), hi[: n + 1].max()
        params = queries[n], packed, key[n // 128 * 128 : n + 1], raw[n], cap, n, header, columns, fmt
        selected = POLICY_SETS[args.policy_set]
        for p in selected:
            start = process_time()
            output, bill = run(*params, p)
            bill["query_cpu_s"] = process_time() - start
            bound = reference_error_bounds(output.output, ref)[1]
            if np.any(bound > output.upper):
                raise ArithmeticError("independent dense reference rejects compact state")
            bill["directed_dense_error_per_head"] = bound.tolist()
            bill["output_sha256"] = digest(output.output.astype("<f8").tobytes())
            if identity(r) == measured:
                # Backing is already present; trace a second warmed query.
                tracemalloc.start()
                try:
                    check, b = run(*params, p)
                    current, peak = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                if b["backing_bytes"] != bill["backing_bytes"] or not np.array_equal(check.upper, output.upper):
                    raise ArithmeticError("allocation measurement changed the query")
                bill["traced_peak_bytes"], bill["traced_retained_bytes"] = peak, current
            g["methods"][p.name] = bill
        # With the same mass format and ranking, only cache work differs.
        if args.policy_set == "main":
            base = g["methods"]["f16_full"]
            for name in ("f16_one_value", "f16_16_bins", "f16_zero_bins"):
                v = g["methods"][name]
                for field in ("output_sha256", "certified_per_head", "key_batches", "value_batches"):
                    if base[field] != v[field]:
                        raise ArithmeticError("fixed-order cache controls changed numerical decisions")
        result["groups"].append(g)
    name = stream_name(first)
    write_json(args.scratch / (name + ".json"), result)
    return name


def check_fresh_histories(fmt, mixed_library):
    # Zero logits give the uniform-attention case from review. The first
    # value is one and all remaining values, including the current row, are half.
    query = np.zeros((6, 128))
    vals = np.full((PAGE + 1, 128), 0x3f00, dtype=np.uint16)
    vals[0] = 0x3f80
    raw = expand_bf16(vals)
    lo, hi = norm_bounds(raw)
    f32 = np.random.default_rng(1).normal(size=vals.shape).astype(np.float32)
    keys = (f32.view(np.uint32) >> 16).astype(np.uint16)
    policy = PHASED[1]
    require_error = TestCase().assertRaisesRegex
    short, long, choice, levels = fmt
    wrong_levels = levels.copy()
    wrong_levels[0] = np.nextafter(wrong_levels[0], 0.0)
    mismatches = (
        (replace(choice, rotate=False), levels, "signed Hadamard E8 shell"),
        (choice, wrong_levels, "calibrated lattice-radius endpoints"),
    )
    for n in (0, 1, PAGE - 1, PAGE):
        columns, header = prepare(vals[:n], fmt)
        if len(columns[0]) != 16:
            raise ArithmeticError("the version-one descriptor changed size")
        cap = lo[: n + 1].max(), hi[: n + 1].max()
        tail = keys[n // PAGE * PAGE : n + 1]
        ref = dense_reference_bounds(query, expand_bf16(keys[: n + 1]), raw[: n + 1])
        for bits in (5, 6, 7, 8):
            packed = pack_keys(keys[:n], mixed_library=mixed_library, bits=bits)
            if packed.fields.low_byte.shape != (n // PAGE, PAGE, 128 * bits // 8):
                raise ArithmeticError("fresh key history has the wrong packed bin shape")
            cert, _ = run(query, packed, tail, raw[n], cap, n, header, columns, fmt, policy)
            error = reference_error_bounds(cert.output, ref)[1]
            if np.any(error > cert.upper) or np.any(cert.upper > 0.05):
                raise ArithmeticError("fresh compact history failed the independent certificate check")
        if n == PAGE - 1 and (not columns[3] or not columns[4]):
            raise ArithmeticError("the configuration fixture needs both short and long rows")
        if n in (0, PAGE - 1, PAGE):
            # Include pathways that can certify before either payload is read.
            current, query_cap = (raw[n], cap) if n else (np.zeros(128), (0.0, 0.0))
            for bad_choice, bad_levels, message in mismatches:
                bad_fmt = short, long, bad_choice, bad_levels
                with require_error(ValueError, message):
                    encode_columns(vals[:n], POLICY, *bad_fmt)
                with require_error(ValueError, message):
                    decode_columns(columns, n, cap[1], POLICY, *bad_fmt)
                with require_error(ValueError, message):
                    Windows(columns, n, cap[1], *bad_fmt)
                with require_error(ValueError, message):
                    run(query, packed, tail, current, query_cap, n, header, columns, bad_fmt, policy)


def forced(args):
    rng = np.random.default_rng(808166)

    def words(x):
        return (np.asarray(x, dtype=np.float32).view(np.uint32) >> 16).astype(np.uint16)

    n = 129
    k = np.zeros((n + 1, 128), dtype=np.uint16)
    k[0] = words(np.full(128, 100.0))
    q = np.ones((6, 128))
    v = words(rng.normal(size=(n + 1, 128)))
    raw = expand_bf16(v)
    cap = tuple(x.max() for x in norm_bounds(raw))
    fmt = serving_format(args)
    check_fresh_histories(fmt, args.mixed_library)
    cols, header = prepare(v[:n], fmt)
    zero_cols, zero_header = prepare(np.zeros_like(v[:n]), fmt)
    packed = pack_keys(k[:n], mixed_library=args.mixed_library)
    ref = dense_reference_bounds(q, expand_bf16(k), raw)
    results = {}
    checked = (POLICIES[0], POLICIES[-1], PHASED[1])
    if args.policy_set in ("middle", "released"):
        checked += (RELEASED[-1],)
    for p in checked:
        cert, bill = run(q, packed, k[128:], raw[n], cap, n, header, cols, fmt, p)
        bound = reference_error_bounds(cert.output, ref)[1]
        if not bill["exact_completion"] or bill["completion_key_bytes"] <= 0 or np.any(bound > cert.upper):
            raise ArithmeticError("failed full-payload range completion")
        zero, cost = run(q, packed, k[128:], np.zeros(128), (0.0, 0.0), n, zero_header, zero_cols, fmt, p)
        if np.any(zero.output) or cost["backing_bytes"] != 16:
            raise ArithmeticError("zero norm fetched any key/value records")
        results[p.name] = {
            "reason": bill["exact_completion"],
            "completion_key_bytes": bill["completion_key_bytes"],
            "initial_key_bytes": bill["initial_key_bytes"],
            "total_bytes": bill["backing_bytes"],
            "aligned_total_bytes": bill["aligned_backing_bytes"],
            "value_payload_bytes": bill["value_payload_bytes"],
            "directed_max": float(bound.max()),
            "zero_bytes": 16,
        }
        bill["directed_dense_error_per_head"] = bound.tolist()
        audit({"position": n, "methods": {p.name: bill}}, (p,))
    # Read shorter prefixes from the original append-only columns across
    # both tag-byte and sealed-record boundaries, including local-only output.
    q_zero = np.zeros_like(q)
    cuts = []
    for m in (0, 1, 7, 8, 127, 128, 129):
        cap_m = tuple(x.max() for x in norm_bounds(raw[: m + 1]))
        ref_m = dense_reference_bounds(q_zero, expand_bf16(k[: m + 1]), raw[: m + 1])
        p = PHASED[1]
        c, b = run(q_zero, packed, k[m // 128 * 128 : m + 1], raw[m], cap_m, m, header, cols, fmt, p)
        bounds = reference_error_bounds(c.output, ref_m)[1]
        b["directed_dense_error_per_head"] = bounds.tolist()
        audit({"position": m, "methods": {p.name: b}}, (p,))
        cuts.append({"rows": m, "logical_bytes": b["backing_bytes"], "max_directed": float(bounds.max())})
    results["chronological_prefixes"] = cuts
    return results


def trace_resident(args, row, expected):
    n = row["position"]
    key, values, queries, _ = read_input(args, row, n)
    raw = expand_bf16(values)
    cap = tuple(x.max() for x in norm_bounds(raw))
    fmt = serving_format(args)
    columns, header = prepare(values[:n], fmt)
    packed = pack_keys(key[:n], mixed_library=args.mixed_library)

    def serve():
        wire = Windows(columns, n, cap[1], *fmt)
        return growing(queries[n], key[n // 128 * 128 : n + 1], raw[n], cap, packed, n, header, wire, False)

    serve()
    tracemalloc.start()
    try:
        cert, bill = serve()
        live, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    ref = dense_reference_bounds(queries[n], expand_bf16(key), raw)
    direct = reference_error_bounds(cert.output, ref)[1]
    if (
        cert.upper.tolist() != expected["certified_per_head"]
        or bill["backing_bytes"] != expected["backing_bytes"]
        or direct.tolist() != expected["directed_dense_error_per_head"]
    ):
        raise ArithmeticError("resident allocation control did not reproduce its prior decision")
    return {
        "traced_peak_bytes": peak,
        "traced_retained_bytes": live,
        "backing_bytes": bill["backing_bytes"],
        "point_bytes": bill["decoded_point_array_bytes"],
        "key_endpoints_bytes": bill["key_endpoint_array_bytes"],
        "packed_bin_bytes": bill["packed_bin_cache_bytes"],
        "value_norm_radius_bytes": bill["value_norm_radius_bytes"],
    }


def endpoint_transfers(v, n, p):
    """Logical entry transfers if the query explicitly spills the mass arrays between actions."""
    if v["exact_completion"]:
        return None
    if not (
        len(v["key_batches"]) == len(v["value_batches"])
        and len(v["key_read_order"]) == v["open_keys"]
        and sum(map(len, v["value_batches"])) == v["open_values"]
    ):
        raise ArithmeticError("mismatched monotone update log")
    keys = [b for batch in v["key_batches"] for b in batch]
    vals = [b for batch in v["value_batches"] for b in batch]
    if len(keys) != len(set(keys)) or len(vals) != len(set(vals)) or sorted(keys) != sorted(v["key_read_order"]):
        raise ArithmeticError("a monotone record was opened twice")
    changed = 0
    for k, vv in zip(v["key_batches"], v["value_batches"], strict=True):
        if not (0 < len(k) + len(vv) <= 8):
            raise ArithmeticError("a serving batch violated its action limit")
        changed += len(set(k) | set(vv))
    # put() writes the entry then immediately reconstructs its represented
    # endpoints. Each subsequent affected block reads its old entry once.
    # Replacing a key interval uses one more put(); opening V alone reuses w.
    page = 6 * (2 * 128 * (8 if p.precision == "f64" else 2) + (0 if p.precision == "f64" else 2))
    written = v["state"]["mass_endpoints_bytes"] + len(keys) * page
    read = written + changed * page
    costs = v["value_record_costs"] + [v["value_tail_cost"]]
    decoded = sum(costs[b] for b in v["value_decode_order"])
    warm_key = (len(keys) - len(v["cold_bin_records"])) * v["bin_tile_bytes"]
    return {
        "mass_reads": read,
        "mass_writes": written,
        "packed_value_decode_bytes": decoded,
        "retained_key_read_bytes": warm_key,
        "with_mass_spill": v["backing_bytes"] + read + written,
    }


def audit(g, policies):
    n = g["position"]
    pages, tail = divmod(n, 128)
    for policy in policies:
        v = g["methods"][policy.name]
        if (
            any(
                e > u or u > 0.05
                for e, u in zip(v["directed_dense_error_per_head"], v["certified_per_head"], strict=True)
            )
            or v["backing_bytes"] != v["key_bytes"] + v["value_bytes"] + 16
            or v["aligned_backing_bytes"] < v["backing_bytes"]
        ):
            raise ArithmeticError("invalid compact certificate or total charge")
        if v["bin_tile_bytes"] != 128 * 132 or v["cold_bin_bytes"] != (128 * 132) * len(v["cold_bin_records"]):
            raise ArithmeticError("cold key tiles disagree with actual reread bill")
        ranks = v["rank_lengths"]
        if v["rank_bytes"] != sum(ranks[b] for b in v["key_read_order"]):
            raise ArithmeticError("key-rank lengths disagree with the physical reads")
        state = v["state"]
        directory = state["key_directory_bytes"]
        if (
            v["key_bytes"]
            != v["initial_key_bytes"] + directory + v["cold_bin_bytes"] + v["rank_bytes"] + v["completion_key_bytes"]
        ):
            raise ArithmeticError("key bytes disagree with base, directory, cold bins, suffixes and completion")
        costs = v["value_record_costs"] + [v["value_tail_cost"]]
        if len(costs) != pages + 1 or len(ranks) != pages:
            raise ValueError("wrong number of value or key pages")
        # Each total uniquely determines a page's two physical column lengths.
        # Rebuild both offsets and independently replay the LRU in decoder order.
        short_bytes = [0]
        long_bytes = [0]
        for b, cost in enumerate(costs):
            count = 128 if b < pages else tail
            shorts, remainder = divmod(79 * count - cost, 13)
            if remainder or not (0 <= shorts <= count):
                raise ArithmeticError("a packed value count is not representable")
            short_bytes.append(short_bytes[-1] + 66 * shorts)
            long_bytes.append(long_bytes[-1] + 79 * (count - shorts))
        cache = OrderedDict()
        reads = []
        peak = written = 0
        calls = v["value_decode_order"]
        flags = v.get("retain_on_value_decode", [True] * len(calls))
        if policy.release_completed and not v["exact_completion"]:
            # Independently decide residency from the monotone action masks.
            complete_k = set(v["initial_raw_key_pages"])
            complete_v = set()
            at = 1
            if calls[0] != pages or flags[0]:
                raise ArithmeticError("a finished tail occupied a released-value slot")
            for ks, vs in zip(v["key_batches"], v["value_batches"], strict=True):
                complete_k.update(ks)
                used = set(vs) | (set(ks) & complete_v)
                visits = calls[at : at + len(used)]
                if set(visits) != used or flags[at : at + len(used)] != [b not in complete_k for b in visits]:
                    raise ArithmeticError("value-cache admission disagrees with completed key/value records")
                complete_v.update(vs)
                at += len(used)
            if at != len(calls):
                raise ArithmeticError("an unexplained value page was decoded")
        for b, retain in zip(calls, flags, strict=True):
            if costs[b] == 0:
                continue
            if b in cache:
                if retain:
                    cache.move_to_end(b)
                else:
                    cache.pop(b)
                continue
            reads.append(b)
            if retain:
                if len(cache) == policy.value_cache:
                    cache.popitem(last=False)
                cache[b] = costs[b]
                written += costs[b]
                peak = max(peak, sum(cache.values()))
        if (
            reads != v["value_read_order"]
            or peak != state["value_cache_peak_bytes"]
            or state["bin_cache_peak_bytes"] > policy.key_cache * v["bin_tile_bytes"]
        ):
            raise ArithmeticError("measured fetches or cache allocations exceed the bounded-cache contract")
        if policy.pair_mode == "key_first" and not v["exact_completion"] and len(set(reads)) != len(reads):
            raise ArithmeticError("opening the key first caused a packed value record to be reread")
        v_aligned = sum(
            touched_lines(short_bytes[b], short_bytes[b + 1]) + touched_lines(long_bytes[b], long_bytes[b + 1])
            for b in reads
        )
        if (
            v["value_payload_bytes"] != sum(costs[b] for b in reads)
            or v["value_payload_aligned_bytes"] != v_aligned
            or v["value_cache_writes"] != written
        ):
            raise ArithmeticError("packed value intervals disagree with the charged read bytes")
        metadata = [16, (n + 7) // 8, 4 * pages, pages, 16, 256 * pages, 4 * pages, 4 * pages]
        if (
            metadata != v["metadata_field_lengths"]
            or state["value_metadata_bytes"] != sum(metadata)
            or v["value_bytes"] != sum(metadata) + v["value_payload_bytes"]
        ):
            raise ArithmeticError("packed values, page metadata and means do not reconcile")
        rank_starts = np.r_[0, np.cumsum(ranks)].tolist()
        aligned_keys = (
            v["initial_aligned_key_bytes"]
            + touched_lines(0, directory)
            + v["cold_bin_bytes"]
            + v["aligned_completion_key_bytes"]
            + sum(touched_lines(rank_starts[b], rank_starts[b + 1]) for b in v["key_read_order"])
        )
        if v["aligned_backing_bytes"] != 128 + aligned_keys + v_aligned + sum(
            touched_lines(0, size) for size in metadata
        ):
            raise ArithmeticError("aligned reads disagree with separately reconstructed column spans")
        if not v["exact_completion"]:
            mass_bytes = 2 * 6 * (n + 1) * (8 if policy.precision == "f64" else 2)
            if policy.precision == "f16":
                mass_bytes += 2 * 6 * (pages + 1)
            if state["mass_endpoints_bytes"] != mass_bytes:
                raise ArithmeticError("mass state disagrees with the chosen representation")


def summarize(args, jobs):
    with gzip.open(args.artifacts / PRIOR, "rt") as stream:
        prior = {identity(g): g for g in map(json.loads, stream)}
    out = {}
    old_streams = {stream_name(g): g["stream_audit"] for g in prior.values() if "stream_audit" in g}
    policies = POLICY_SETS[args.policy_set]
    if args.phase_scratch:
        policies += PHASED if args.policy_set == "main" else RELEASED
    for job in jobs:
        shard = json.loads((args.scratch / (stream_name(job[0]) + ".json")).read_bytes())
        groups = shard.pop("groups")
        if set(map(identity, groups)) != set(map(identity, job)):
            raise ArithmeticError("compact-state replay omitted selected identities")
        old = old_streams[stream_name(job[0])]
        if old["source_layer_sha256"] != shard["source_layer_sha256"] or (
            old["rows"] == shard["rows"] and old["value_stream_sha256"] != shard["values_sha256"]
        ):
            raise ArithmeticError("archived layer or append-time value payload changed")
        if args.phase_scratch:
            extra = json.loads((args.phase_scratch / (stream_name(job[0]) + ".json")).read_bytes())
            extra_groups = {identity(g): g for g in extra.pop("groups")}
            if extra != shard or set(map(identity, groups)) != set(extra_groups):
                raise ArithmeticError("phase controls used different streams or value payloads")
            for g in groups:
                g["methods"].update(extra_groups[identity(g)]["methods"])
        for g in groups:
            base = prior[identity(g)]
            if g["dense_bytes"] != base["dense_bytes"]:
                raise ArithmeticError("resident control uses a different dense cost")
            for k in (
                "backing_bytes",
                "key_bytes",
                "value_bytes",
                "opened_value_records",
                "refined_key_records",
                "directed_dense_error_per_head",
                "certified_per_head",
            ):
                g["resident_" + k] = base["methods"]["free_joint"][k]
            audit(g, policies)
            for p in policies:
                v = g["methods"][p.name]
                transfer = endpoint_transfers(v, g["position"], p)
                if transfer is not None:
                    v["scratch_transfers"] = transfer
            out[identity(g)] = g
        groups[-1]["stream_audit"] = shard
    save(args.ledger, out)
    data = list(out.values())
    stats = {}
    for p in policies:
        vals = [g["methods"][p.name] for g in data]

        def percent(field, vals=vals):
            return cuts([100 * v[field] / g["dense_bytes"] for v, g in zip(vals, data, strict=True)])

        def hits(field, vals=vals):
            return {
                str(b): sum(100 * v[field] <= b * g["dense_bytes"] for v, g in zip(vals, data, strict=True))
                for b in (44, 46, 48)
            }

        compared = [v["backing_bytes"] - g["resident_backing_bytes"] for v, g in zip(vals, data, strict=True)]
        traced = [v for v in vals if "traced_peak_bytes" in v]
        if len(traced) != 1:
            raise ValueError("expected one warmed allocation measurement")
        stats[p.name] = {
            "logical_pct": percent("backing_bytes"),
            "logical_hits": hits("backing_bytes"),
            "aligned_pct": percent("aligned_backing_bytes"),
            "aligned_hits": hits("aligned_backing_bytes"),
            "cold_bin_bytes": cuts([v["cold_bin_bytes"] for v in vals]),
            "value_payload_bytes": cuts([v["value_payload_bytes"] for v in vals]),
            "value_read_events": cuts([len(v["value_read_order"]) for v in vals]),
            "value_reread_events": cuts([len(v["value_read_order"]) - len(set(v["value_read_order"])) for v in vals]),
            "cold_bin_events": cuts([len(v["cold_bin_records"]) for v in vals]),
            "mass_spill_pct": cuts(
                [
                    100 * v["scratch_transfers"]["with_mass_spill"] / g["dense_bytes"]
                    for g, v in zip(data, vals, strict=True)
                    if "scratch_transfers" in v
                ]
            ),
            "mass_state_read_bytes": cuts(
                [v["scratch_transfers"]["mass_reads"] for v in vals if "scratch_transfers" in v]
            ),
            "mass_state_write_bytes": cuts(
                [v["scratch_transfers"]["mass_writes"] for v in vals if "scratch_transfers" in v]
            ),
            "packed_value_cache_write_bytes": cuts([v["value_cache_writes"] for v in vals]),
            "packed_bin_cache_write_bytes": cuts([v["bin_cache_writes"] for v in vals]),
            "frontier_hits": {
                str(b): sum(
                    100 * v["backing_bytes"] <= b * g["dense_bytes"]
                    for g, v in zip(data, vals, strict=True)
                    if "frontier" in g["panel"]
                )
                for b in (44, 46, 48)
            },
            "opened_keys": cuts([v["open_keys"] for v in vals]),
            "opened_values": cuts([v["open_values"] for v in vals]),
            "versus_resident_bytes": cuts(compared),
            "cheaper_than_resident": sum(x < 0 for x in compared),
            "traced_peak_bytes": traced[0]["traced_peak_bytes"],
            "traced_state": traced[0]["state"],
            "query_cpu_s": cuts([v["query_cpu_s"] for v in vals]),
            "max_directed": max(max(v["directed_dense_error_per_head"]) for v in vals),
            "max_certified": max(max(v["certified_per_head"]) for v in vals),
            "completions": sum(v["exact_completion"] is not None for v in vals),
        }
    traced_row = next(g for g in data if "traced_peak_bytes" in g["methods"][policies[0].name])
    report = {
        "groups": len(out),
        "frontier_groups": sum("frontier" in g["panel"] for g in data),
        "streams": len(jobs),
        "traced_identity": list(identity(traced_row)),
        "resident_warmed_control": trace_resident(
            args, traced_row, prior[identity(traced_row)]["methods"]["free_joint"]
        ),
        "policies": stats,
        "fixtures": forced(args),
        "resident_hits": {
            str(b): sum(100 * g["resident_backing_bytes"] <= b * g["dense_bytes"] for g in data) for b in (44, 46, 48)
        },
        "resident_pct": cuts([100 * g["resident_backing_bytes"] / g["dense_bytes"] for g in data]),
        "resident_frontier_hits": {
            str(b): sum(
                100 * g["resident_backing_bytes"] <= b * g["dense_bytes"] for g in data if "frontier" in g["panel"]
            )
            for b in (44, 46, 48)
        },
        "ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
        "prior_ledger_sha256": sha256((args.artifacts / PRIOR).read_bytes()).hexdigest(),
    }
    args.summary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--traces", type=Path, required=True)
    p.add_argument("--follow-up", type=Path, required=True)
    p.add_argument("--short-library", type=Path, required=True)
    p.add_argument("--long-library", type=Path, required=True)
    p.add_argument("--mixed-library", type=Path, required=True)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument(
        "--extra-scratch",
        "--phase-scratch",
        dest="phase_scratch",
        type=Path,
        help="additional phase-order shards for the main set or release-policy shards for the middle set",
    )
    p.add_argument("--policy-set", choices=tuple(POLICY_SETS), default="main")
    p.add_argument("--scope", choices=("pilot", "frontier"), default="pilot")
    p.add_argument("--stage", choices=("run", "summarize"), default="run")
    p.add_argument("--summary", type=Path)
    p.add_argument("--ledger", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    jobs = planned(args.artifacts, args.scope)
    if args.stage == "summarize":
        if args.phase_scratch and args.policy_set not in ("main", "middle"):
            p.error("--extra-scratch accepts the second shard directory for a main or middle comparison")
        if not args.ledger or not args.summary:
            p.error("summary requires --summary and --ledger")
        summarize(args, jobs)
        return
    args.scratch.mkdir(parents=True, exist_ok=True)
    measured = next(
        identity(r)
        for r in select_panel(args.artifacts)
        if r["cohort"] == "follow-up" and r["workload"] == "pg19" and r["stratum"] == "maximum"
    )
    todo = []
    for rows in jobs:
        path = args.scratch / (stream_name(rows[0]) + ".json")
        if not path.exists():
            todo.append(rows)
        elif {identity(g) for g in json.loads(path.read_bytes())["groups"]} != set(map(identity, rows)):
            raise ValueError("incompatible restart ledger")
    print(len(jobs), "streams,", sum(map(len, jobs)), "groups,", len(todo), "pending", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_stream, args, rows, measured) for rows in todo]
        for i, future in enumerate(as_completed(futures), 1):
            name = future.result()
            if i <= 4 or i % 20 == 0 or i == len(todo):
                print(i, name, flush=True)


if __name__ == "__main__":
    main()
