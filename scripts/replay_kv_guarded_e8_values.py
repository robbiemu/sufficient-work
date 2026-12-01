#!/usr/bin/env python3
"""Replay serialized lattice/E8 mixtures with fresh selective and complete-key decisions."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter, process_time

import numpy as np

from kv_cert_intervals import norm_bounds, scores
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_neighborhood import NeighborhoodCodec, refit_scale
from kv_e8_short import ShortCodec, row_features
from kv_guarded_e8_values import BY_NAME, POLICIES, Layout, LongRows, ShortRows
from kv_lattice_native import NativeLatticeCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from probe_kv_page_value_streaming import read_choices
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_rank_suffix import append_stream, base_lengths
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import NORM_BYTES, RECORD, WIDTH
from replay_kv_refined_key_scan import Values, line_bytes, weight_certificate
from replay_kv_selective_lattice import ARTIFACTS, IDENTITY, STREAM, digest, identity, joint, panels, stream_name


BASELINE = "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
UNION = "kv_lattice_followup_union_16k.json"
CALIBRATION = "kv_decoder_e8_short_calibration_16k.json"
AUDIT = "kv_decoder_selective_lattice_audit_16k.json"
FINITE = "kv_decoder_lattice_finite_16k.json"
RADIUS_CALIBRATION = "kv_decoder_guarded_e8_calibration_16k.json"
LADDER = "kv_decoder_context_ladder_manifest.json"


def timed(stats, key, fn):
    start = process_time()
    out = fn()
    stats[key] = process_time() - start
    return out


def jobs_for(artifacts, scope):
    if scope == "ladder":
        groups = []
        for prompt in json.loads((artifacts / LADDER).read_bytes())["prompts"]:
            if prompt["split"] != "evaluation" or prompt["split_index"] != 0:
                continue
            for layer in (0, 13, 27):
                for group in range(2):
                    groups.append([dict(cohort=prompt["cohort"], workload=prompt["workload"], prompt=prompt["id"],
                                        layer=layer, position=prompt["query_positions"][-1], group=group,
                                        old44=None, archived_cost=None, panel=["ladder"],
                                        nominal_context=prompt["nominal_context_length"])])
        if len(groups) != 48:
            raise ValueError("expected 48 ladder groups across two contexts and four strata")
        return groups
    with gzip.open(artifacts / BASELINE, "rt") as stream:
        archive = [json.loads(line) for line in stream]
    audits = {identity(r, STREAM): r["stream_audit"] for r in archive if "stream_audit" in r}
    rows = [{**{k: r[k] for k in IDENTITY}, "fixed_key_bytes": r["fixed_key_bytes"],
             "archived_key": r["79"]["key_bytes"], "archived_cost": r["79"]["backing_bytes"],
             "archived_output": r["79"]["decoded_output_sha256"], "archived_cert": r["79"]["certified_per_head"],
             "old44": r["uncovered_44"]} for r in archive]
    if len(rows) != 7168 or len(set(map(identity, rows))) != 7168:
        raise ValueError("pinned group census changed")
    _, pilot_streams = panels(rows)
    by_prompt = defaultdict(list)
    for r in rows:
        by_prompt[r["cohort"], r["workload"], r["prompt"]].append(r)
    def regular_hash(r):
        name = "|".join(map(str, identity(r)))
        return sha256(("guarded-e8-independent-v1|" + name).encode()).digest()
    regular = {identity(min(g, key=regular_hash)) for g in by_prompt.values()}
    union = json.loads((artifacts / UNION).read_bytes())["budgets"]["44"]
    frontier = {tuple(x[:3]) + tuple(map(int, x[3:])) for x in union["compact_misses_after_all_alternatives"]}
    if len(frontier) != 106 or len(pilot_streams) != 4 or len(regular) != 32:
        raise ValueError("pinned panel size changed")
    jobs = defaultdict(list)
    for r in rows:
        key = identity(r)
        stream = identity(r, STREAM)
        panel = []
        if stream in pilot_streams:
            panel.append("pilot")
        if key in regular:
            panel.append("regular")
        if key in frontier:
            panel.append("frontier")
        if scope == "all" or (scope == "panel" and panel) or scope in panel:
            a = audits[stream]
            jobs[stream].append(dict(r, panel=panel, audited_rows=a["rows"], audited_decoded=a["79"]["decoded_sha256"],
                                     audited_source=a["source_layer_sha256"], packed_spots=a["79"].get("packed_spot_checks", {})))
    return sorted(jobs.values(), key=lambda g: ("pilot" not in g[0]["panel"], identity(g[0])))


@cache
def codecs(short_path, long_path, artifacts, need_neighbors):
    short = NeighborhoodCodec(short_path) if need_neighbors else ShortCodec(short_path)
    long = NativeLatticeCodec(long_path)
    expected = json.loads((artifacts / FINITE).read_bytes())["formats"]["leech_e8_79"]["exact_points"]
    if long.cardinality != expected or long.cardinality.bit_length() != 614:
        raise ValueError("canonical count does not leave exactly two high index bits")
    choice = read_choices(artifacts / CALIBRATION)["e8"]
    return short, long, choice


@cache
def manifest(artifacts, cohort):
    return cohort_manifest(artifacts, cohort)


def read_input(args, row, n):
    cohort, workload, prompt, layer, group = identity(row, STREAM)
    if args.scope == "ladder":
        root = args.ladder
        pinned = {p["id"]: p for p in json.loads((args.artifacts / LADDER).read_bytes())["prompts"]}
    else:
        root = args.traces if cohort == "original" else args.follow_up
        pinned = manifest(args.artifacts, cohort)
    meta = pinned[prompt]
    folder = root / prompt
    local = json.loads((folder / "prompt.json").read_text())
    if meta["workload"] != workload or meta["split"] != "evaluation" or local["id"] != prompt:
        raise ValueError("expected an evaluation stream in its pinned workload")
    hashes = prompt_layer_hashes(folder, local, pinned)
    filename = f"layer_{layer:02d}.npz"
    with verified_layer(folder / filename, hashes) as capture:
        k, v, q, positions = (capture[name] for name in ("k", "v", "q", "query_positions"))
        if (positions.tolist() != meta["query_positions"] or k.shape != (meta["length"], 2, WIDTH)
                or v.shape != k.shape or q.shape != (len(positions), 12, WIDTH)
                or any(x.dtype != np.uint16 for x in (k, v, q))):
            raise ValueError("BF16 capture arrays or query indices differ from the manifest")
        return (np.ascontiguousarray(k[:n + 1, group]), np.ascontiguousarray(v[:n + 1, group]),
                dict(zip(positions.tolist(), expand_bf16(q[:, 6*group:6*group+6]), strict=True)), hashes[filename])


def short_rows(raw, codec, choice, policies, times):
    needed = {p.encoder for p in policies if p.encoder}
    if not needed:
        return {}
    prepared = timed(times, "short_transform", lambda: codec.transform(raw))
    features = timed(times, "short_features", lambda: row_features(prepared))
    payloads = {}
    if needed & {"greedy", "refit"}:
        greedy = timed(times, "short_greedy_pack", lambda: codec.encode_prepared(prepared, choice, features))
        if "greedy" in needed:
            payloads["greedy"] = greedy
        if "refit" in needed:
            payloads["refit"] = timed(times, "short_scale_refit", lambda: refit_scale(codec, prepared, greedy, choice))
    if "local_refit" in needed:
        local = timed(times, "short_local_pack", lambda: codec.encode_neighborhood(prepared, choice, features))
        payloads["local_refit"] = timed(times, "short_local_refit", lambda: refit_scale(codec, prepared, local, choice))
    return {name: timed(times, name + "_decode_witness", lambda: ShortRows.from_bytes(raw, p, codec, choice))
            for name, p in payloads.items()}


def exact_key_size(packed, n):
    complete = n // RECORD
    coded = complete - int(packed.raw_tag[:complete].sum())
    return sum(base_lengths(n, complete, coded, packed.fields.bits)) + sum(packed.suffix.storage_cost(complete))


def account(entry, fields, n, cap_hi):
    reads = entry["refinement_batches"] + int(entry["exact_integer_retry"]) + int(entry["precision_completion_key_bytes"] > 0)
    actual = sum(fields.values()) if cap_hi else 0
    original = entry["value_bytes"]
    if original != (79 * n if cap_hi else 0) or original * reads != entry["value_reread_bytes"]:
        raise ArithmeticError("the inherited rank ledger changed")
    entry["value_fields"] = fields
    entry["value_bytes"] = actual
    entry["backing_bytes"] += actual - original
    entry["value_reread_bytes"] = reads * actual
    aligned = sum(line_bytes(size, 128) for size in fields.values()) if cap_hi else 0
    entry["aligned_backing_bytes"] += aligned - line_bytes(original, 128)
    if entry["backing_bytes"] != entry["key_bytes"] + actual + NORM_BYTES:
        raise ArithmeticError("logical backing bytes do not reconcile")


def run_stream(task):
    args, rows = task
    nmax = max(r["position"] for r in rows)
    start = rows[0]
    name = stream_name(start)
    policies = [BY_NAME[k] for k in args.policies]
    short_codec, long_codec, choice = codecs(args.short_library, args.long_library, args.artifacts,
                                             any(p.encoder == "local_refit" for p in policies))
    keys, vals, queries, source_hash = read_input(args, start, nmax)
    raw = expand_bf16(vals)
    lower, upper = norm_bounds(raw)
    times = {}
    packed, append = timed(times, "key_pack_check", lambda: append_stream(keys[:nmax], 8))
    cached = (args.canonical_cache / (name + ".u8")) if args.canonical_cache else None
    if cached and cached.is_file() and args.scope != "ladder":
        def load_payload():
            full = np.fromfile(cached, dtype=np.uint8).reshape(-1, 79)
            if len(full) != start["audited_rows"]:
                raise ValueError("cached canonical payload has the wrong complete-stream length")
            for i, expected in start["packed_spots"].items():
                if digest(full[int(i)].tobytes()) != expected:
                    raise ValueError("cached canonical bytes disagree with the archived packed witness")
            return full[:nmax]
        canonical = timed(times, "long_payload_load", load_payload)
    else:
        canonical = timed(times, "long_pack", lambda: long_codec.pack(vals[:nmax]))
    decoded = timed(times, "long_decode", lambda: long_codec.decode(canonical))
    if "audited_source" in start and (source_hash != start["audited_source"] or
            (nmax == start["audited_rows"] and digest(decoded.astype("<f8").tobytes()) != start["audited_decoded"])):
        raise ArithmeticError("decoded stream or raw layer differs from the pinned archive")
    scales = np.ascontiguousarray(canonical[:, :2]).view("<u2").ravel()
    levels = None
    if any(p.calibrated for p in policies):
        c = json.loads((args.artifacts / RADIUS_CALIBRATION).read_bytes())
        levels = np.asarray(c["levels"]) / c["denominator"]
    long = timed(times, "long_witness", lambda: LongRows.from_points(raw[:nmax], decoded, scales, canonical, levels))
    short = short_rows(raw[:nmax], short_codec, choice, policies, times)
    hand = next((s for s in json.loads((args.artifacts / AUDIT).read_bytes())["full_pilot_checks"]
                 if s["stream"] == name and s["rows"] == nmax), None)
    if hand and (hand["packed_sha256"] != digest(canonical.tobytes())
                 or hand["decoded_sha256"] != digest(decoded.astype("<f8").tobytes())
                 or hand["source_sha256"] != source_hash):
        raise ArithmeticError("native 79-byte stream differs from the archived full reference")
    preparations = {}
    checks = {}
    for policy in policies:
        v = short.get(policy.encoder)
        layout = timed(times, policy.name + "_layout", lambda: Layout.append(policy, lower[:nmax], long, v))
        preparations[policy.name] = layout
        checks[policy.name] = timed(times, policy.name + "_wire_check", lambda: layout.verify_wire(
            long, v, long_codec.decode, lambda p: short_codec.decode(p, choice)))

    info = dict(stream={k: start[k] for k in STREAM}, source_layer_sha256=source_hash, rows=nmax,
                full_reference_agreement=bool(hand), long_payload_sha256=digest(canonical.tobytes()),
                long_class_counts=np.bincount(long.classes, minlength=4).tolist(), layout_sha256=checks,
                short_grid_exclusions={k: int((~s.grid_ok).sum()) for k, s in short.items()},
                append_cpu_s=times, key_append=append, shared_native_tables_bytes=long_codec.table_bytes,
                shared_neighbor_bytes=(short_codec.neighbors.nbytes + short_codec.neighbor_counts.nbytes
                                       if isinstance(short_codec, NeighborhoodCodec) else 0), groups=[])
    if long.calibrated_classes is not None:
        info["calibrated_long_class_counts"] = np.bincount(long.calibrated_classes, minlength=4).tolist()
    mixed = None
    if args.mixed_library:
        from kv_mixed_rank_native import pack_keys
        from replay_kv_channel_bins import bin_endpoints
        mixed = timed(times, "mixed_key_pack", lambda: pack_keys(keys[:nmax], mixed_library=args.mixed_library, ordinary=packed))
        valid = np.flatnonzero(~mixed.raw_tag)
        lo, hi, code = mixed.fields.fields(slice(len(valid)))
        bounds = (valid, *bin_endpoints(lo, hi, code, 8))
        timed(times, "mixed_key_verify", lambda: mixed.verify_words(keys[:nmax // RECORD * RECORD], bounds))
    for row in sorted(rows, key=identity):
        n = row["position"]
        q, local = queries[n], raw[n]
        history = lower[:n].max(), upper[:n].max()
        cap_lo, cap_hi = lower[:n + 1].max(), upper[:n + 1].max()
        exact_keys = expand_bf16(keys[:n + 1])
        exact_size = exact_key_size(packed, n)
        exact_scores = scores(q, exact_keys)
        exact_weights = shifted_weights(exact_scores, exact_scores[1].max(axis=1))
        dense = independent_dense(q, exact_keys, raw[:n + 1])
        directed = args.scope != "all" or bool(row["panel"])
        reference = dense_reference_bounds(q, exact_keys, raw[:n + 1]) if directed else None
        group = {**{k: row[k] for k in (*IDENTITY, "panel", "old44")}, "archived_cost": row["archived_cost"],
                 "dense_bytes": 512*n, "complete_key_bytes": exact_size, "methods": {}}
        if "nominal_context" in row:
            group["nominal_context"] = row["nominal_context"]
        for policy in policies:
            layout = preparations[policy.name]
            v = short.get(policy.encoder)
            point, norm, radius = layout.read(n, cap_hi, long, v)
            selected = layout.selected[:n]
            residual = long.residual[:n].copy()
            if v is not None:
                residual[selected] = v.residual[:n][selected]
            if np.any(residual > radius):
                raise ArithmeticError(f"{name} {n} {policy.name}: encoded radius failed the directed check")
            start_cpu = process_time()
            cert, entry = joint(q, keys, n, local, history, point, norm, radius, packed, 79)
            entry["joint_cpu_s"] = process_time() - start_cpu
            fields = layout.fields(n)
            account(entry, fields, n, cap_hi)
            if mixed is not None:
                other, bill = joint(q, keys, n, local, history, point, norm, radius, mixed, 79)
                if not np.array_equal(other.output, cert.output) or not np.array_equal(other.upper, cert.upper):
                    raise ArithmeticError("lossless mixed suffix changed a certified output or bound")
                account(bill, fields, n, cap_hi)
                for field in ("key_bytes", "backing_bytes", "aligned_backing_bytes", "value_reread_bytes",
                              "bin_reread_bytes", "rank_payload_read", "rank_directory_read"):
                    entry["mixed_" + field] = bill[field]
                entry["mixed_complete_key_bytes"] = exact_key_size(mixed, n)
            entry["short_rows"] = int(selected.sum())
            entry["max_residual_over_vmax"] = float(residual.max() / cap_lo) if cap_lo else 0.
            values = Values(np.vstack((point, local)), np.r_[norm, upper[n]], np.r_[radius, 0.], cap_lo, cap_hi)
            complete = weight_certificate(*exact_weights, values)
            if not eligible(complete):
                # Same 2^-155 grid and 0.045 cap as joint on every admitted value.
                from replay_kv_selective_lattice import precision_output
                complete = precision_output(q, keys[n], keys[n // RECORD * RECORD:n], packed, n, values)
                entry["complete_precision_pass"] = True
            entry["complete_key_certified_max"] = float(complete.upper.max())
            entry["complete_key_backing_bytes"] = exact_size + sum(fields.values()) + NORM_BYTES if cap_hi else NORM_BYTES
            if entry.get("complete_precision_pass"):
                entry["complete_key_backing_bytes"] += exact_size + sum(fields.values())
            error = np.linalg.norm(cert.output - dense, axis=1) / cap_lo if cap_lo else np.zeros(len(q))
            entry["dense_error_max"] = float(error.max())
            if reference is None and (np.any(error > cert.upper) or entry["precision_completion_key_bytes"]
                                      or entry["exact_integer_retry"]):
                reference = dense_reference_bounds(q, exact_keys, raw[:n + 1])
            if reference is not None:
                bound = reference_error_bounds(cert.output, reference)[1]
                full_bound = reference_error_bounds(complete.output, reference)[1]
                if np.any(bound > cert.upper) or np.any(full_bound > complete.upper):
                    raise ArithmeticError("independent directed reference rejected an emitted vector")
                entry["directed_dense_error_per_head"] = bound.tolist()
                entry["complete_directed_error_max"] = float(full_bound.max())
            if policy.name == "fixed79" and row["archived_cost"] is not None and (entry["backing_bytes"] != row["archived_cost"]
                    or entry["key_bytes"] != row["archived_key"] or entry["decoded_output_sha256"] != row["archived_output"]
                    or entry["certified_per_head"] != row["archived_cert"]):
                raise ArithmeticError("fully packed fixed-79 decision differs from the archived control")
            group["methods"][policy.name] = entry
        info["groups"].append(group)
    dest = args.scratch / (name + ".json")
    tmp = dest.with_suffix(".partial")
    tmp.write_text(json.dumps(info, allow_nan=False, separators=(",", ":")) + "\n")
    tmp.replace(dest)
    return name


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--ladder", type=Path)
    parser.add_argument("--canonical-cache", type=Path)
    parser.add_argument("--mixed-library", type=Path)
    parser.add_argument("--short-library", type=Path, required=True)
    parser.add_argument("--long-library", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--scope", choices=("pilot", "regular", "frontier", "panel", "all", "ladder"), default="panel")
    parser.add_argument("--policies", nargs="+", choices=tuple(BY_NAME), default=[p.name for p in POLICIES])
    args = parser.parse_args()
    if args.scope == "ladder" and not args.ladder:
        parser.error("--scope ladder requires --ladder")
    jobs = jobs_for(args.artifacts, args.scope)
    args.scratch.mkdir(parents=True, exist_ok=True)
    todo = []
    for rows in jobs:
        path = args.scratch / (stream_name(rows[0]) + ".json")
        if path.exists():
            old = json.loads(path.read_bytes())["groups"]
            if ({identity(r) for r in old} != {identity(r) for r in rows}
                    or any(set(r["methods"]) != set(args.policies) for r in old)):
                raise ValueError(f"incompatible restart shard {path}")
        else:
            todo.append((args, rows))
    print(f"{len(jobs)} streams, {sum(map(len, jobs))} groups, {len(todo)} pending", flush=True)
    start = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_stream, job) for job in todo]
        for i, future in enumerate(as_completed(futures), 1):
            name = future.result()
            if i <= 4 or i % 20 == 0 or i == len(todo):
                print(f"{i}/{len(todo)} {name} {perf_counter()-start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
