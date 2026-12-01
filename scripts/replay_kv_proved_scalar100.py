#!/usr/bin/env python3
"""Replay the proved 100-byte grid against the pinned selective-rank query policy."""

import argparse
from bisect import bisect_left
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter, process_time

import numpy as np

from kv_cert_intervals import distance_upper, norm_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_short import SCALAR_GRID as LEGACY_GRID
from kv_lattice_finite import bf16_units
from kv_scalar100_certified import DENOMINATOR, EPSILON, GRID, SIZE, decode, encode, midpoint_squares
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_rank_suffix import append_stream
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refined_key_scan import Values
from replay_kv_selective_lattice import (
    ARTIFACTS, BUDGETS, STREAM, identity, joint, precision_output, scalar_stream, source_rows,
)
from summarize_kv_selective_lattice import MODELS, archive_keys, check_row, cost, panel


CODEC = "scalar100-proved-190244"
PRIOR = "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
FRONTIER = "kv_lattice_target_groups_16k.csv.gz"


def sha(data):
    return sha256(data).hexdigest()


def exact_row(source, represented):
    squared = sum((Fraction(float(a)) - Fraction(float(b)))**2 for a, b in zip(source, represented, strict=True))
    norm2 = sum(Fraction(float(a))**2 for a in source)
    return squared, squared / norm2 if norm2 else Fraction(0)


def audit_neighboring_words():
    """Verify actual packed fields near each midpoint using exact integer distances."""
    levels = list(map(int, GRID))
    units = [bf16_units(w) for w in range(0x7f80)]
    scaled = [2 * DENOMINATOR * u for u in units]
    cases = set()
    ties = set()
    for peak_word in [1, 127, 128, 255, 0x7f7f, *range(0x3f80, 0x4000)]:
        p = units[peak_word]
        for a, b in zip(levels, levels[1:]):
            middle = (a + b) * p
            at = bisect_left(scaled, middle)
            for w in range(max(0, at - 1), min(peak_word, at + 1) + 1):
                cases.add((peak_word, w))
                if scaled[w] == middle:
                    ties.add((peak_word, w))
    examples = sorted(cases)
    words = np.zeros((len(examples), 128), dtype=np.uint16)
    words[:, 0], words[:, 1] = np.array(examples, dtype=np.uint16).T
    words[::2, 1] |= 0x8000
    payload = encode(words)
    for row, (peak_word, w) in enumerate(examples):
        target = units[w] * DENOMINATOR
        nearest = min(range(32), key=lambda j: abs(units[peak_word] * levels[j] - target))
        signed = nearest | (32 if row % 2 == 0 else 0)
        first_fields = int.from_bytes(payload[row, 4:6].tobytes(), "little")
        if (int.from_bytes(payload[row, :2].tobytes(), "little") != peak_word
                or first_fields & 63 != 31 or (first_fields >> 6) & 63 != signed):
            raise ArithmeticError("packed finite BF16 field disagrees with exact nearest-level selection")
    return {"finite_peak_magnitude_pairs": len(examples), "exact_midpoint_pairs": len(ties)}


def audit_grid():
    grid, legacy = midpoint_squares(GRID), midpoint_squares(LEGACY_GRID)
    if max(grid) > EPSILON**2 or [i for i, a in enumerate(legacy) if a > EPSILON**2] != [12]:
        raise ArithmeticError("the exact midpoint test disagrees with the two stated grid versions")
    witness = np.full((1, 128), 42.75, dtype=np.float32)
    witness[:, ::64] = 248.
    old, old_radius, _, _ = scalar_stream(witness.astype(np.float64))
    words = (witness.view(np.uint32) >> 16).astype(np.uint16)
    packed = encode(words)
    new, new_radius, _ = decode(packed)
    old_squared, old_relative = exact_row(witness[0], old[0])
    squared, relative = exact_row(witness[0], new[0])
    if not (old_squared > Fraction(float(old_radius[0]))**2 and old_relative > Fraction(9, 200)**2
            and squared <= Fraction(float(new_radius[0]))**2 and relative <= EPSILON**2):
        raise ArithmeticError("the BF16 scalar counterexample did not reproduce")
    # All zero signs, subnormal magnitudes, maximal finite peaks and mixed exponents.
    fixtures = np.tile(np.array([[0], [0x8000], [1], [0x7f7f]], dtype=np.uint16), (1, 128))
    fixtures[2, 5::7] = 0x8001
    fixtures[3, 3::4], fixtures[3, 2::4] = 1, 0xff7f
    d, r, _ = decode(encode(fixtures))
    for v, point, radius in zip(expand_bf16(fixtures), d, r, strict=True):
        err, rel = exact_row(v, point)
        if err > Fraction(float(radius))**2 or rel > EPSILON**2:
            raise ArithmeticError("the finite BF16 check failed")

    # Force the unchanged exact completion on a history of the actual counterexample.
    count = 130
    q = np.zeros((6, 128))
    keys = np.zeros((count + 1, 128), dtype=np.uint16)
    raw = np.repeat(witness.astype(np.float64), count + 1, axis=0)
    points, rad, norms = decode(encode(np.repeat(words, count, axis=0)))
    lo, hi = norm_bounds(raw)
    v = Values(np.vstack((points, raw[-1])), np.r_[norms, hi[-1]], np.r_[rad, 0.], lo.max(), hi.max())
    key_cache, _ = append_stream(keys[:count], 8)
    result = precision_output(q, keys[count], keys[128:count], key_cache, count, v)
    independent = reference_error_bounds(result.output, dense_reference_bounds(q, expand_bf16(keys), raw))[1]
    if not eligible(result) or np.any(independent > result.upper):
        raise ArithmeticError("forced completion failed the independent dense audit")
    return {
        "verified_midpoints": len(grid), "proved_worst_cell": grid.index(max(grid)),
        "proved_worst_squared_ratio": str(max(grid)), "legacy_failing_cell": [170290, 191244],
        "legacy_worst_squared_ratio": str(max(legacy)), "epsilon": str(EPSILON),
        "counterexample": {"peak": 248., "other_63": 42.75, "blocks": 2,
                           "legacy_squared_relative_error": str(old_relative),
                           "corrected_squared_relative_error": str(relative),
                           "legacy_decoded_nonpeak": float(old[0, 1]), "corrected_decoded_nonpeak": float(new[0, 1]),
                           "legacy_radius": float(old_radius[0]), "corrected_radius": float(new_radius[0]),
                           "corrected_payload_sha256": sha(packed.tobytes())},
        "finite_edge_rows": len(fixtures), "physical_boundary_checks": audit_neighboring_words(),
        "forced_completion_max": float(result.upper.max()),
        "forced_completion_directed_error_max": float(independent.max()),
    }


@cache
def pinned(artifacts, cohort):
    return cohort_manifest(artifacts, cohort)


def shard_path(scratch, row):
    return scratch / f"{row['cohort']}__{row['prompt']}__{row['layer']:02}.json"


def replay_layer(job):
    rows, args = job
    first = rows[0]
    cohort, prompt, layer = first["cohort"], first["prompt"], first["layer"]
    folder = (args.original if cohort == "original" else args.follow_up) / prompt
    meta = json.loads((folder / "prompt.json").read_text())
    if meta["id"] != prompt or meta["split"] != "evaluation" or meta["workload"] != first["workload"]:
        raise ValueError("target differs from the pinned evaluation prompt")
    hashes = prompt_layer_hashes(folder, meta, pinned(args.artifacts, cohort))
    filename = f"layer_{layer:02}.npz"
    with verified_layer(folder / filename, hashes) as data:
        keys, values, queries, pos = (data[k] for k in ("k", "v", "q", "query_positions"))
    positions = pos.tolist()
    if (positions != meta["query_positions"] or keys.shape != (meta["length"], 2, 128)
            or values.shape != keys.shape or queries.shape != (len(positions), 12, 128)
            or any(a.dtype != np.uint16 for a in (keys, values, queries))):
        raise ValueError("source dtype, shape or query positions differ from the manifest")
    last = max(positions)
    outputs = []
    for group in (0, 1):
        pending = {r["position"]: r for r in rows if r["group"] == group}
        if set(pending) != set(positions):
            raise ValueError("expected every captured query position in both KV heads")
        vw, kw = (np.ascontiguousarray(a[:last + 1, group]) for a in (values, keys))
        raw = expand_bf16(vw)
        lower, upper = norm_bounds(raw)
        start = process_time()
        payload = encode(vw[:last])
        encoded = process_time()
        represented, radii, norms = decode(payload)
        decoded = process_time()
        residual = distance_upper(raw[:last], represented)
        ratios = np.divide(residual, lower[:last], out=np.zeros_like(residual), where=lower[:last] > 0.)
        ratio = float(up(ratios.max()))
        if (np.any(residual > radii) or np.any((lower[:last] == 0.) & (residual != 0.))
                or Fraction(ratio) > EPSILON):
            raise ArithmeticError("a corrected packed row failed the directed residual check")
        stream = {"rows": last, "packed_bytes": payload.nbytes, "packed_sha256": sha(payload.tobytes()),
                  "max_relative_row_residual_upper": ratio, "pack_cpu_seconds": encoded - start,
                  "decode_and_radius_cpu_seconds": decoded - encoded, "source_sha256": hashes[filename]}
        del payload
        packed_keys, _ = append_stream(kw[:last], 8)
        for slot, n in enumerate(positions):
            row = pending[n].copy()
            sample = row.pop("directed_sample")
            q = expand_bf16(queries[slot, group * 6:(group + 1) * 6])
            result, bill = joint(q, kw, n, raw[n], (lower[:n].max(), upper[:n].max()),
                                 represented, norms, radii, packed_keys, SIZE)
            exact_keys = expand_bf16(kw[:n + 1])
            diagnostic = independent_dense(q, exact_keys, raw[:n + 1])
            cap = np.linalg.norm(raw[:n + 1], axis=1).max()
            error = np.linalg.norm(result.output - diagnostic, axis=1)
            if cap:
                error /= cap
            bill["binary64_dense_error_per_head"] = error.tolist()
            if (sample or bill["exact_integer_retry"] or bill["precision_completion_key_bytes"]
                    or np.any(error > result.upper + 1e-12)):
                direct = reference_error_bounds(result.output, dense_reference_bounds(q, exact_keys, raw[:n + 1]))[1]
                if not np.all((direct >= 0.) & (direct <= result.upper)):
                    raise ArithmeticError("independent directed dense output exceeds the serving certificate")
                bill["directed_dense_error_per_head"] = direct.tolist()
            row.update(dense_bytes=512 * n, **{"100": bill})
            if n == last:
                row["stream_audit"] = stream
            outputs.append(row)
    path = shard_path(args.scratch, first)
    with NamedTemporaryFile("w", dir=path.parent, prefix=path.name, suffix=".partial", delete=False) as f:
        json.dump({"codec": CODEC, "rows": outputs}, f, separators=(",", ":"), allow_nan=False)
    Path(f.name).replace(path)
    return path.name


def inputs(args):
    source = source_rows(args.artifacts)
    with gzip.open(args.artifacts / PRIOR, "rt") as f:
        original = {identity(r): r for r in map(json.loads, f)}
    if set(map(identity, source)) != original.keys():
        raise ValueError("the archived comparison panel differs")
    layers = defaultdict(list)
    for r in source:
        old = original[identity(r)]
        r["directed_sample"] = "directed_dense_error_per_head" in old["100"]
        layers[(r["cohort"], r["prompt"], r["layer"])].append(r)
    if len(layers) != 896 or sum(r["directed_sample"] for r in source) != 36:
        raise ValueError("expected 896 pinned layers and the original 36 directed audit groups")
    return layers, original


def replay(args):
    audit_grid()
    args.scratch.mkdir(parents=True, exist_ok=True)
    layers, _ = inputs(args)
    jobs = []
    for group in layers.values():
        path = shard_path(args.scratch, group[0])
        if path.exists():
            previous = json.loads(path.read_text())
            if (previous["codec"] != CODEC or len(previous["rows"]) != len(group)
                    or set(map(identity, previous["rows"])) != set(map(identity, group))):
                raise ValueError(f"the existing shard differs from the target at {path}")
        else:
            jobs.append((group, args))
    print(f"{len(jobs)} layers, {args.workers} workers", flush=True)
    start = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, _ in enumerate(pool.map(replay_layer, jobs), 1):
            if i % 32 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} layers, {perf_counter() - start:.1f}s", flush=True)


def publish(args):
    layers, legacy = inputs(args)
    expected = {identity(r): {k: v for k, v in r.items() if k != "directed_sample"}
                for group in layers.values() for r in group}
    if args.scratch is None:
        with gzip.open(args.ledger, "rt") as f:
            rows = list(map(json.loads, f))
    else:
        rows = []
        for group in layers.values():
            shard = json.loads(shard_path(args.scratch, group[0]).read_text())
            if (shard["codec"] != CODEC or len(shard["rows"]) != len(group)
                    or set(map(identity, shard["rows"])) != set(map(identity, group))):
                raise ValueError("a completed shard differs from its target")
            rows.extend(shard["rows"])
    rows.sort(key=identity)
    if len(rows) != len(expected) or {identity(r) for r in rows} != expected.keys():
        raise ValueError("expected each of the 7,168 original query identities once")
    charges = archive_keys(args.artifacts)
    per_stream = {}
    prompts = defaultdict(dict)
    for row in rows:
        k = identity(row)
        old = legacy[k]
        # Apply the paired ledger's original per-query source and traffic checks
        # without writing the archived 79-byte entry into the corrected ledger.
        check_row({**row, "79": old["79"]}, expected[k], charges[k])
        entry = row["100"]
        if "directed_dense_error_per_head" in old["100"] and "directed_dense_error_per_head" not in entry:
            raise ValueError("a prespecified mathematical dense reference is missing")
        info = row.get("stream_audit")
        if info:
            sk = identity(row, STREAM)
            latest = max(pinned(args.artifacts, row["cohort"])[row["prompt"]]["query_positions"])
            if (sk in per_stream or info["rows"] != row["position"] or row["position"] != latest
                    or info["packed_bytes"] != SIZE * latest or len(bytes.fromhex(info["packed_sha256"])) != 32
                    or not 0. <= info["max_relative_row_residual_upper"] <= float(EPSILON)):
                raise ValueError("invalid packed stream or row residual certificate")
            per_stream[sk] = info
            hashes = prompts[(row["cohort"], row["prompt"])]
            if hashes.setdefault(row["layer"], info["source_sha256"]) != info["source_sha256"]:
                raise ValueError("KV heads of one layer used different source bytes")
    if len(per_stream) != 1792 or len(prompts) != 32:
        raise ValueError("expected 1,792 streams from 32 evaluation prompts")
    for (cohort, prompt), source in prompts.items():
        if set(source) != set(range(28)):
            raise ValueError("missing pinned layer")
        digest = sha(b"".join(bytes.fromhex(source[layer]) for layer in range(28)))
        if digest != pinned(args.artifacts, cohort)[prompt]["layers_sha256"]:
            raise ValueError("source layer digests fail the pinned prompt aggregate")

    targeted = {}
    for budget in BUDGETS:
        subset = [r for r in rows if r[f"uncovered_{budget}"]]
        def qualifies(r, entry, model):
            return 100 * cost(entry, model) <= budget * r["dense_bytes"]
        models = {}
        for model in MODELS:
            fresh = {identity(r) for r in subset if qualifies(r, r["100"], model)}
            prior = {identity(r) for r in subset if qualifies(r, legacy[identity(r)]["100"], model)}
            models[model] = {"recovered": len(fresh), "legacy_recovered": len(prior),
                             "new_vs_legacy": len(fresh - prior), "lost_vs_legacy": len(prior - fresh)}
        targeted[str(budget)] = {"old_misses": len(subset), "models": models,
                                 "resident_union": len(rows) - len(subset) + models["resident"]["recovered"]}

    def differs(row, field):
        return row["100"][field] != legacy[identity(row)]["100"][field]
    n = 16384
    inputs_hashed = [args.artifacts / name for name in (
        FRONTIER, PRIOR, "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz",
        "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz",
        "kv_decoder_trace_manifest_16k.json", "kv_decoder_trace_manifest_16k_follow_up.json")]
    scripts = Path(__file__).resolve().parent
    inputs_hashed.extend(scripts / name for name in (
        "kv_e8_short.py", "kv_scalar100_certified.py", "replay_kv_selective_lattice.py"))
    result = {
        "format": CODEC, "groups": len(rows), "heads": len(rows) * 6, "streams": len(per_stream),
        "historical_rows_physically_packed_and_decoded": sum(a["rows"] for a in per_stream.values()),
        "physical_payload_bytes": sum(a["packed_bytes"] for a in per_stream.values()),
        "max_relative_row_residual_upper": max(a["max_relative_row_residual_upper"] for a in per_stream.values()),
        "median_process_cpu_s_per_16k_stream": {
            field: float(np.median([a[field] * n / a["rows"] for a in per_stream.values()]))
            for field in ("pack_cpu_seconds", "decode_and_radius_cpu_seconds")},
        "legacy_comparison": {"changed_output_hash": sum(differs(r, "decoded_output_sha256") for r in rows),
                              "changed_key_bytes": sum(differs(r, "key_bytes") for r in rows),
                              "changed_batch_count": sum(differs(r, "refinement_batches") for r in rows)},
        "grid_proof_and_fixtures": audit_grid(), "pooled": panel(rows, SIZE), "targeted": targeted,
        "sources_sha256": {p.name: sha(p.read_bytes()) for p in inputs_hashed},
        "accounting": ("Historical dense BF16 K/V is 512n bytes. A compact scan shares one exact 100n-byte "
                       "value read and a 16-byte norm pair across the six heads. Padded means separate "
                       "128-byte lines and padded rank records. A value spill opens the packed V stream "
                       "again after every refinement batch, exact-integer retry or precision completion. "
                       "The bin spill reopens packed bins and endpoints for each refined record."),
        "reference_array_bytes_at_16384": {
            "decoded_values_including_current": (n + 1) * 128 * 8,
            "per_head_distance_temporary_when_tightening": (n + 1) * 128 * 8,
            "six_head_score_endpoint_pair": (n + 1) * 6 * 2 * 8,
            "known_bf16_keys_including_current": (n + 1) * 128 * 2,
            "two_expanded_bin_endpoint_arrays_for_128_coded_pages": n * 128 * 2 * 8,
            "value_norms_and_radii_including_current": (n + 1) * 2 * 8},
    }
    if args.scratch is not None:
        with args.ledger.open("wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="\n") as out:
                for r in rows:
                    out.write(json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n")
    result["ledger_sha256"] = sha(args.ledger.read_bytes())
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(required=True)
    run = subs.add_parser("replay")
    run.set_defaults(action=replay)
    run.add_argument("original", type=Path)
    run.add_argument("follow_up", type=Path)
    run.add_argument("--workers", type=int, default=6)
    run.add_argument("--scratch", required=True, type=Path)
    run.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    test = subs.add_parser("self-check")
    test.set_defaults(action=lambda _: print(json.dumps(audit_grid(), indent=2)))
    report = subs.add_parser("publish")
    report.set_defaults(action=publish)
    report.add_argument("ledger", type=Path)
    report.add_argument("summary", type=Path)
    report.add_argument("--scratch", type=Path, help="assemble fresh replay shards; omit to verify the packed ledger")
    report.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
