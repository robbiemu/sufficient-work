#!/usr/bin/env python3
"""Replay native lattice values and mixed key ranks with fixed per-query bin capacity."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from functools import cache
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from time import process_time
from types import SimpleNamespace

import numpy as np

from analyze_kv_lattice_frontier import IDENTITY, identity, read_groups
from kv_capped_staging import (
    BIN_BYTES, RANK_METERS, BudgetPolicy, LatticeTiles, MassStore, SplitRadiusTiles,
    SparseKeyTiles, packed_rank_line_bytes, run_capped,
)
from kv_cert_intervals import distance_upper, norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_lattice_native import NativeLatticeCodec
from kv_mixed_rank_native import NativeMixedRanks, NativeMixedSuffix, aligned_rank_streams, pack_keys
from kv_progressive_key_plane import ProgressiveKeyTiles
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_channel_rank_suffix import ALIGNMENT, RECORD, WIDTH
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_mixed_rank_suffix import pack_reference, unpack_reference
from replay_kv_selective_lattice import LATTICE_FACTOR, lattice_scales
from replay_kv_streaming_lattice import mass_interval


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
FULL = 32768
TUNING_LAYERS = (0, 4, 8, 13, 19, 27)
LADDER_LAYERS = (0, 4, 8, 13, 18, 22, 27)

VARIANTS = {
    "ordinary-full": (BudgetPolicy(records=FULL, meter_postpass=False), False),
    "mixed-full": (BudgetPolicy(records=FULL, meter_postpass=False), True),
    "mixed-full-f32": (BudgetPolicy(records=FULL, precision="f32", meter_postpass=False), True),
    "mixed-zero": (BudgetPolicy(records=0, precision="f32"), True),
    "mixed32-f32": (BudgetPolicy(records=32, precision="f32"), True),
    "mixed48-f32": (BudgetPolicy(records=48, precision="f32"), True),
    "mixed48-f64": (BudgetPolicy(records=48), True),
    "mixed48-f32-legacy-post": (BudgetPolicy(records=48, precision="f32", meter_postpass=False), True),
    "mixed48-f16": (BudgetPolicy(records=48, precision="f16"), True),
    "mixed48-round-f32": (BudgetPolicy(records=48, precision="f32", retention="balanced"), True),
    "mixed64-f16": (BudgetPolicy(records=64, precision="f16"), True),
    "mixed32-round-f16": (BudgetPolicy(records=32, precision="f16", retention="balanced"), True),
    "mixed64-round-f16": (BudgetPolicy(records=64, precision="f16", retention="balanced"), True),
    "mixed64-f16-tags": (BudgetPolicy(records=64, precision="f16"), True),
    "mixed64-f32-tags": (BudgetPolicy(records=64, precision="f32"), True),
    "mixed96-f16-tags": (BudgetPolicy(records=96, precision="f16"), True),
    "mixed128-f16-tags": (BudgetPolicy(records=128, precision="f16"), True),
    "mixed128-f32-tags": (BudgetPolicy(records=128, precision="f32"), True),
    "mixed-full-f16-tags": (BudgetPolicy(records=FULL, precision="f16"), True),
    "mixed48-f32-tags": (BudgetPolicy(records=48, precision="f32"), True),
    "mixed-full-f32-tags": (BudgetPolicy(records=FULL, precision="f32", meter_postpass=False), True),
    "mixed64-f16-key5-tags": (BudgetPolicy(records=64, precision="f16"), True),
    "mixed64-f16-key6-tags": (BudgetPolicy(records=64, precision="f16"), True),
    "mixed64-f16-key7-tags": (BudgetPolicy(records=64, precision="f16"), True),
    "mixed-full-f32-key7-tags": (BudgetPolicy(records=FULL, precision="f32", meter_postpass=False), True),
    "mixed-full-f32-plane0-tags": (BudgetPolicy(records=FULL, precision="f32"), True),
    "mixed-full-f32-plane33-tags": (BudgetPolicy(records=FULL, precision="f32"), True),
    "mixed-full-f32-plane67-tags": (BudgetPolicy(records=FULL, precision="f32"), True),
}

KEY_WIDTHS = {"mixed64-f16-key5-tags": 5, "mixed64-f16-key6-tags": 6,
              "mixed64-f16-key7-tags": 7, "mixed-full-f32-key7-tags": 7}
PLANE_QUOTAS = {"mixed-full-f32-plane0-tags": 0., "mixed-full-f32-plane33-tags": 1/3,
                "mixed-full-f32-plane67-tags": 2/3}


@cache
def lattice_codec(path):
    return NativeLatticeCodec(str(path.resolve()))


@cache
def cases(artifacts, cohort):
    if cohort == "ladder":
        p = json.loads((artifacts / "kv_decoder_context_ladder_manifest.json").read_text())["prompts"]
        return {m["id"]: m for m in p}
    return cohort_manifest(artifacts, cohort)


def fixed_rows(args):
    """Freeze the stream universe and directed-audit identities before observing configurations."""
    cohort = {name: cases(args.artifacts, name) for name in ("original", "follow-up")}
    jobs = {}
    if args.scope in ("frontier", "misses46", "heldout", "unresolved44"):
        old = read_groups(args.artifacts / "kv_lattice_target_groups_16k.csv.gz")
        if len(old) != 7168:
            raise ValueError("wrong frozen 16K panel")
        outstanding = None
        if args.scope == "unresolved44":
            union = json.loads((args.artifacts / "kv_lattice_followup_union_16k.json").read_text())
            outstanding = {tuple(k) for k in union["budgets"]["44"]["compact_misses_after_all_alternatives"]}
            if len(outstanding) != 106 or not outstanding <= old.keys():
                raise ValueError("unresolved 44% panel differs from the fixed prior contribution")
        for key, row in old.items():
            take = row["uncovered_46" if args.scope == "misses46" else "uncovered_44"] == "1"
            if outstanding is not None:
                take = key in outstanding
            if args.scope == "heldout" or take:
                jobs[key] = (key[0], int(row["uncovered_44"]), float(row["retention_floor"]))
    elif args.scope == "ladder":
        extra = cases(args.artifacts, "ladder")
        for meta in extra.values():
            cohort[meta["cohort"]][meta["id"]] = meta
        for meta in extra.values():
            roots_and_ids = [("ladder", meta["id"])]
            if meta["nominal_context_length"] == 8192:
                roots_and_ids.append((meta["cohort"], meta["source_16k_id"]))
            for root, pid in roots_and_ids:
                parent = cohort[meta["cohort"]][pid]
                context = parent.get("nominal_context_length", 16384)
                if getattr(args, "context", None) not in (None, context):
                    continue
                for layer in LADDER_LAYERS:
                    for group in range(2):
                        for pos in (parent["query_positions"][0], parent["query_positions"][-1]):
                            key = meta["cohort"], meta["workload"], pid, str(layer), str(pos), str(group)
                            jobs[key] = (root, None, None)
    else:
        for meta in cohort["original"].values():
            if meta["split"] != "calibration":
                continue
            for layer in TUNING_LAYERS:
                for group in range(2):
                    for pos in (meta["query_positions"][0], meta["query_positions"][-1]):
                        key = "original", meta["workload"], meta["id"], str(layer), str(pos), str(group)
                        jobs[key] = ("original", None, None)
    if not jobs:
        raise ValueError("no pinned target identities")

    if args.limit:
        jobs = {key: jobs[key] for key in sorted(jobs, key=lambda k: sha256(repr(k).encode()).digest())[:args.limit]}
    prompts = defaultdict(list)
    for key in jobs:
        prompts[key[:3]].append(key)
    audited = set()
    for rows in prompts.values():
        ordered = sorted(rows, key=lambda k: sha256(str(k).encode()).digest())
        audited.update(ordered[:args.audit_per_prompt])
    return jobs, audited


def norms_for(raw):
    lower, upper = norm_bounds(raw)
    return np.maximum.accumulate(lower), np.maximum.accumulate(upper)


def replay_stream(task):
    stream, rows, audited, args = task
    root, cohort, prompt, layer, group = stream
    data = cases(args.artifacts, root)
    path = (args.traces if root == "original" else args.follow_up if root == "follow-up" else args.ladder) / prompt
    local = json.loads((path / "prompt.json").read_text())
    if local["id"] != prompt:
        raise ValueError("the read folder differs from the named panel prompt")
    hashes = prompt_layer_hashes(path, local, data)
    filename = f"layer_{int(layer):02d}.npz"
    with verified_layer(path / filename, hashes) as captured:
        keys, values, q, positions = (captured[k] for k in ("k", "v", "q", "query_positions"))
    if (positions.tolist() != local["query_positions"] or q.shape != (4, 12, 128)
            or keys.shape != values.shape or keys.shape != (local["length"], 2, 128)
            or any(a.dtype != np.uint16 for a in (keys, values, q))):
        raise ValueError("invalid shape in verified BF16 data")
    g = int(group)
    nmax = max(int(k[4]) for k in rows)
    key_words, value_words = (np.ascontiguousarray(a[:nmax + 1, g]) for a in (keys, values))
    raw = expand_bf16(value_words)
    norm_l, norm_u = norms_for(raw)
    codec = lattice_codec(args.lattice_library)
    started = process_time()
    payload, stats = codec.pack_with_stats(value_words[:nmax])
    pack_value_seconds = process_time() - started
    scales = np.ascontiguousarray(payload[:, :2]).view("<u2").ravel()
    rank_bytes = np.ascontiguousarray(payload[:, 2:])
    decoded = codec.decode(payload)
    radius = np.where(scales == 0, 0., np.nextafter(LATTICE_FACTOR * lattice_scales(scales), np.inf))
    residual = distance_upper(raw[:nmax], decoded)
    if np.any(residual > radius):
        raise ArithmeticError("native decode exceeded the original exact radius")
    tagged = None
    if any(name.endswith("-tags") for name in args.variants):
        tagged = SplitRadiusTiles.encode_frames(payload, residual, raw[-1], codec.decode)
        sample = tagged.query_view(nmax, raw[-1])
        for block in sorted({0, nmax//256, nmax//128}):
            start = block * 128
            end = min(start + 128, nmax)
            expected = decoded[start:end]
            obtained = sample.read(block)[:len(expected)]
            if not np.array_equal(expected, obtained):
                raise ArithmeticError("the split rank bytes changed the canonical coordinates")
            bounds, _ = sample.bounds(block, norm_u[-1])
            if np.any(residual[start:end] > bounds):
                raise ArithmeticError("split format radius tag does not enclose rounding")
    key_packs, pack_elapsed = {}, {}
    formats = defaultdict(set)
    for name in args.variants:
        formats[KEY_WIDTHS.get(name, 8)].add(VARIANTS[name][1])
    for bits, mixed_flags in formats.items():
        started = process_time()
        ordinary = pack_keys(key_words[:nmax], bits=bits)
        pack_elapsed[f"{bits}/ordinary"] = process_time() - started
        if False in mixed_flags:
            key_packs[(bits, False)] = ordinary
        if True in mixed_flags:
            started = process_time()
            key_packs[(bits, True)] = pack_keys(
                key_words[:nmax], mixed_library=args.key_library, ordinary=ordinary, bits=bits)
            pack_elapsed[f"{bits}/mixed_incremental"] = process_time() - started
    if args.rank_meter == "packed-offsets":
        for fmt, packed in key_packs.items():
            key_packs[fmt] = replace(packed, suffix=aligned_rank_streams(packed.suffix))

    plane_wire = None
    if PLANE_QUOTAS.keys() & set(args.variants):
        plane_wire = ProgressiveKeyTiles.pack(key_packs[(8, True)])
    output = []
    for key, (_, frontier, floor) in rows.items():
        n = int(key[4])
        query = expand_bf16(q[positions.tolist().index(n), 6*g:6*(g+1)])
        bf16_keys = expand_bf16(key_words[:n+1])
        dense = independent_dense(query, bf16_keys, raw[:n+1])
        cap = (float(norm_l[n]), float(norm_u[n]))
        norm = float(np.linalg.norm(raw[:n+1], axis=1).max())
        exact = dense_reference_bounds(query, bf16_keys, raw[:n+1]) if key in audited else None
        methods = {}
        for name in args.variants:
            chosen, mixed_mode = VARIANTS[name]
            policy = replace(chosen, budget=args.budget, rank_meter=args.rank_meter)
            if name.endswith("-tags"):
                backing = tagged.query_view(n, raw[n])
            else:
                backing = LatticeTiles(scales[:n].copy(), rank_bytes[:n], raw[n], codec.decode)
            started = process_time()
            exact_keys = key_packs[(KEY_WIDTHS.get(name, 8), mixed_mode)]
            tail = key_words[n//128*128:n+1]
            key_tiles = (ProgressiveKeyTiles(exact_keys, tail, n, policy, PLANE_QUOTAS[name], plane_wire)
                         if name in PLANE_QUOTAS else None)
            cert, reads = run_capped(query, exact_keys, key_words[n//128*128:n+1],
                                     backing, cap, policy, key_tiles=key_tiles)
            if key_tiles is not None:
                reads["plane_ids"] = key_tiles.plane_ids
                reads["prepass_plane_ids"] = key_tiles.plane_prepass
                sealed = {b for batch in reads["batches"] for b in batch}
                if sealed | set(key_tiles.plane_prepass) != set(key_tiles.plane_ids):
                    raise ArithmeticError("a fetched eighth plane was unaccounted")
                rank_length = sum(int(key_tiles.rank_lengths[b]) for b in sealed)
                rank_aligned = sum(int(key_tiles.direct_rank[b]) for b in sealed)
                extra = len(key_tiles.plane_ids) * 2048
                if (reads["rank_bytes"], reads["padded_rank_bytes"]) != (rank_length + extra, rank_aligned + extra):
                    raise ArithmeticError("fine planes and exact ranks do not sum to the key bill")
            seconds = process_time() - started
            errors = np.linalg.norm(cert.output - dense, axis=1)
            if norm:
                errors /= norm
            if not np.isfinite(errors).all():
                raise ArithmeticError("independent binary64 dense comparison was nonfinite")
            if exact is None and np.any(errors > cert.upper + 1e-12):
                exact = dense_reference_bounds(query, bf16_keys, raw[:n+1])
            directed = None
            if exact is not None:
                directed = reference_error_bounds(cert.output, exact)[1]
                if np.any(directed > cert.upper):
                    raise ArithmeticError(f"{key}/{name}: directed dense reference exceeds the certificate")
            state = sum(reads.get(k, 0) for k in ("cache_bytes", "directory_bytes", "mass_bytes",
                        "block_statistics_bytes", "vector_accumulator_bytes", "value_headers_bytes"))
            methods[name] = {
                **reads, "query_cpu_seconds": seconds, "certified": cert.upper.tolist(),
                "observed": errors.tolist(), "directed": None if directed is None else directed.tolist(),
                "explicit_state_bytes": int(state), "head_output_sha256": sha256(cert.output.tobytes()).hexdigest(),
            }
            if args.rank_meter == "packed-offsets":
                methods[name]["rank_meter"] = args.rank_meter
        output.append({**dict(zip(IDENTITY, key, strict=True)), "context": local.get("nominal_context_length", 16384),
                       "origin": root, "source_layer_sha256": hashes[filename], "dense_bytes": 512*n, "uncovered_44": frontier,
                                              "retention_floor": floor, "key_pack_cpu_seconds": pack_elapsed,
                       "pack_value_cpu_seconds": pack_value_seconds,
                       "native_pack": stats, "methods": methods})
    return output


def fixtures(args):
    rng = np.random.default_rng(12390)
    checked = 0
    for dtype in ("f16", "f32", "f64"):
        for _ in range(24):
            exponents = rng.integers(-1060, 350, size=(6, 128))
            upper = np.ldexp(rng.uniform(.5, 1., size=(6, 128)), exponents)
            lower = np.ldexp(upper, -rng.integers(0, 40, size=upper.shape))
            lower[:, 0] = upper[:, 0] = 0.
            store = MassStore(1, dtype)
            a, _, b, _ = store.put(0, mass_interval(lower, upper))
            if np.any(a < 0.) or np.any(a > lower) or np.any(b < upper) or np.any(~np.isfinite(b)):
                raise ArithmeticError("compact interval lost a true endpoint")
            checked += upper.size
    native = NativeMixedRanks(args.key_library)
    for k in range(26):
        first = rng.integers(128, 32768, size=(128, 128), dtype=np.uint16)
        top = (65535 - first).astype(np.int32)
        last = (first + np.minimum(top - 128, rng.integers(0, max(2, 2**(1 + k % 16)), size=first.shape))).astype(np.uint16)
        if k == 0:
            first[:] = last[:] = 0x7fff
        elif k == 1:
            first[:] = 128
            last[:] = 0xff7f
        order = rng.integers(first.astype(np.int64), last.astype(np.int64) + 1, size=first.shape).astype(np.uint16)
        words = order ^ np.where(order < 0x8000, 0xffff, 0x8000).astype(np.uint16)
        packed, bits = native.encode(words, first, last)
        expected, ref_bits = pack_reference(words, first, last)
        if (bytes(packed) != expected or bits != ref_bits
                or not np.array_equal(native.decode(packed, first, last), words)
                or not np.array_equal(unpack_reference(expected, first, last), words)):
            raise ArithmeticError("mixed rank reference and native bits disagree")
        if len(packed):
            try:
                native.decode(packed[:-1], first, last)
            except ValueError:
                pass
            else:
                raise ArithmeticError("accepted truncated mixed record")

    first = np.full((128, 128), 0xbf80, dtype=np.uint16)
    source = []
    encoded = []
    for count in (8, 1024, 0, 1016):
        last = first.copy()
        last.ravel()[:count] += 1
        words = last ^ np.uint16(0x8000)
        payload, bits = native.encode(words, first, last)
        if bits != count:
            raise ArithmeticError("fixture rank size is not exact")
        source.append(words)
        encoded.append(payload)
    offsets = np.r_[0, np.cumsum([len(payload) for payload in encoded])].astype("<u4")
    tight = aligned_rank_streams(NativeMixedSuffix(np.concatenate(encoded), offsets, 0, native))
    if tuple(tight.offsets) != (0, 1, 129, 129, 256):
        raise ArithmeticError("fixture did not create the intended tight offsets")
    lines = packed_rank_line_bytes(tight.offsets)
    if tuple(lines) != (128, 256, 0, 128) or tight.storage_cost(line=128) != (128, 256):
        raise ArithmeticError("misaligned, empty or exact-end rank span was mischarged")
    lower = expand_bf16(first ^ np.uint16(0x8000))
    charged = 0
    for record in (1, 0, 1, 2, 3):
        if not np.array_equal(tight.read(record, lower, expand_bf16(source[record])), source[record]):
            raise ArithmeticError("decode changed the source in the aligned backing stream")
        charged += lines[record]
    if charged != 768:
        raise ArithmeticError("a shared backing line or repeated record was not charged again")
    near_limit = np.array([2**32 - 130, 2**32 - 1], dtype="<u4")
    if packed_rank_line_bytes(near_limit)[0] != 256:
        raise ArithmeticError("rank metering overflowed a uint32 directory offset")

    dummy_keys = SimpleNamespace(raw_tag=np.zeros(4, dtype=bool), fields=SimpleNamespace(bits=8), suffix=tight)
    bins_only = BudgetPolicy(records=0)
    modeled = SparseKeyTiles(dummy_keys, None, 512, bins_only)
    physical = SparseKeyTiles(dummy_keys, None, 512, replace(bins_only, rank_meter="packed-offsets"))
    opened = np.array([True, False, True, True, True])
    stats = np.ones((5, 1, 9))
    bound = SimpleNamespace(upper=np.ones(1))
    allowance = physical.bin_bytes + 128
    if (modeled.plans(stats, bound, np.ones(1), opened, allowance) != [1]
            or physical.plans(stats, bound, np.ones(1), opened, allowance)):
        raise ArithmeticError("the planner did not honor the extra line at the tight offset")

    key_source = np.random.default_rng(1734).uniform(60, 140, size=(2 * RECORD, WIDTH)).astype(np.float32)
    key_words = (key_source.view(np.uint32) >> 16).astype(np.uint16)
    fallback_keys = pack_keys(key_words, mixed_library=args.key_library)
    fallback_keys = replace(fallback_keys, suffix=aligned_rank_streams(fallback_keys.suffix))
    value_words = np.zeros_like(key_words)
    value_words[:, 0] = 0x3f80
    lattice = lattice_codec(args.lattice_library)
    payload = lattice.pack(value_words)
    scales = np.ascontiguousarray(payload[:, :2]).view("<u2").ravel()
    backing = LatticeTiles(scales, payload[:, 2:], expand_bf16(value_words[0]), lattice.decode)
    _, reads = run_capped(np.ones((1, WIDTH)), fallback_keys, np.zeros((1, WIDTH), dtype=np.uint16),
                          backing, (1., 1.), physical.policy)
    start, middle, stop = reads["suffix_offsets"]
    completion_reread = reads["completion_key_line_bytes"] - reads["aligned_base_bytes"]
    if (reads["completion"] != "fixed-shift range" or start != 0 or not 0 < middle < stop <= ALIGNMENT
            or completion_reread != 3 * ALIGNMENT):
        raise ArithmeticError("full completion did not reread the directory and both short ranks")
    print(json.dumps({"directed_mass_endpoints": checked, "physical_mixed_records": 26,
                      "includes_wide_radices": True, "includes_zero_bits": True,
                      "tight_offset_fixture_charged_bytes": int(charged), "tight_offset_plan_changed": True,
                      "tight_offset_completion_reread_bytes": completion_reread}))


def json_scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"unexpected ledger value {type(value).__name__}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", required=True, type=Path)
    parser.add_argument("--follow-up", required=True, type=Path)
    parser.add_argument("--ladder", type=Path)
    parser.add_argument("--lattice-library", required=True, type=Path)
    parser.add_argument("--key-library", required=True, type=Path)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--scope", choices=("calibration", "frontier", "misses46", "heldout", "ladder", "unresolved44"), default="calibration")
    parser.add_argument("--context", type=int, choices=(8192, 16384, 32768), help="select one context in the ladder")
    parser.add_argument("--variants", nargs="+", choices=tuple(VARIANTS), default=("ordinary-full", "mixed48-f32"))
    parser.add_argument("--budget", type=int, choices=(44, 46, 48), default=44)
    parser.add_argument("--rank-meter", choices=RANK_METERS, default="packed-offsets",
                        help="measure aligned spans at tight offsets, or reproduce the historical record model")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--self-check", action="store_true")
    args = parser.parse_args()
    if args.self_check:
        fixtures(args)
        return
    if args.output is None or (args.scope == "ladder" and args.ladder is None):
        parser.error("an output path, and for ladder its capture root, are required")
    jobs, audited = fixed_rows(args)
    by_stream = defaultdict(dict)
    for key, row in sorted(jobs.items()):
        by_stream[(row[0], key[0], key[2], key[3], key[5])][key] = row
    tasks = [(stream, rows, audited & rows.keys(), args) for stream, rows in sorted(by_stream.items())]
    finished = set()
    with args.output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
            with ProcessPoolExecutor(max_workers=args.workers) as pool:
                for i, batch in enumerate(pool.map(replay_stream, tasks)):
                    for row in batch:
                        key = identity(row)
                        if key in finished or key not in jobs:
                            raise ArithmeticError("duplicate or unexpected query")
                        finished.add(key)
                        stream.write(json.dumps(row, separators=(",", ":"), allow_nan=False, default=json_scalar) + "\n")
                    if i % 8 == 0 or i + 1 == len(tasks):
                        stream.flush()
                        print(f"{len(finished)}/{len(jobs)} groups, {i+1}/{len(tasks)} streams", flush=True)
    if finished != jobs.keys():
        raise ArithmeticError("incomplete capped bin replay")


if __name__ == "__main__":
    main()
