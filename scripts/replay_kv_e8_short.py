#!/usr/bin/env python3
"""Calibrate and replay packed short E8/scalar rows with certified fallbacks."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from kv_cert_intervals import distance_upper, down, norm_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_short import (FALLBACK_BYTES, SHORT_BYTES, ShortChoice, ShortCodec, decode_fallback,
                         encode_fallback, hadamard, row_features, scales_from_words, shell_tables)
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_coded_value_scan import NORM_BYTES, TOLERANCE, VALUE_BUDGET, WIDTH, evaluate_group
from replay_kv_coverage import BANDS, IDENTITY, group_rows
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import prompts
from replay_kv_rank_value_composition import coverage_rows, full_rank_scan
from summarize_kv_certificate_rows import describe


COHORTS = ("original", "follow-up")
CALIBRATION_STRIDE = 128
CHUNK = 8192


def load_values(path, meta, hashes, *, attention=False):
    with verified_layer(path, hashes) as archive:
        values, positions = archive["v"], archive["query_positions"]
        query = archive["q"] if attention else None
        keys = archive["k"] if attention else None
    if (values.dtype != np.uint16 or values.shape != (meta["length"], 2, WIDTH)
            or positions.tolist() != meta["query_positions"] or len(positions) != 4
            or np.any((values & 0x7f80) == 0x7f80)):
        raise ValueError(f"invalid finite BF16 value trace at {path}")
    if attention and (keys.dtype != np.uint16 or keys.shape != values.shape
                      or query.dtype != np.uint16 or query.shape != (4, 12, WIDTH)):
        raise ValueError(f"invalid query or key trace at {path}")
    return values, positions, query, keys


def prefix_norms(values):
    low, high = norm_bounds(values)
    return np.maximum.accumulate(np.c_[np.zeros(2), np.stack((low, high))], axis=1)


def append_budgets(prefix):
    return np.maximum(0., down(down(VALUE_BUDGET) * prefix[0, 1:]))


def experiments():
    for rotate in (False, True):
        pairs = ((0., .08), (0., .09), (0., .10), (0., .11), (0., .12), (0., .13), (0., .14),
                 (.20, .0), (.23, .0), (.26, .0), (.29, .0), (.32, .0),
                 (.24, .08), (.26, .08), (.27, .08), (.28, .08), (.30, .08),
                 (.24, .10), (.26, .10), (.27, .10), (.28, .10), (.30, .10), (.32, .10),
                 (.24, .12), (.27, .12), (.30, .12), (.34, .10), (.36, .10), (.40, .10))
        for codec in ("scalar4", "e8_box", "e8_shell"):
            for ratio in ((3, 4, 5, 6) if codec == "e8_shell" else (0,)):
                for a, b in pairs:
                    yield ShortChoice(codec, a, b, ratio, rotate)


def calibration_sample(root, stride, prompt_filter, layer_filter, manifest):
    rows, budgets = [], []
    ids = []
    for folder, meta in prompts(root, "calibration"):
        if prompt_filter and meta["id"] not in prompt_filter:
            continue
        ids.append(meta["id"])
        hashes = prompt_layer_hashes(folder, meta, manifest)
        for layer, filename in enumerate(hashes):
            if layer_filter and layer not in layer_filter:
                continue
            words, positions, _, _ = load_values(folder / filename, meta, hashes)
            for group in range(2):
                values = expand_bf16(words[:int(positions[-1]), group])
                norms = prefix_norms(values)
                seed = sha256(f"{meta['id']}:{layer}:{group}".encode()).digest()
                phase = int.from_bytes(seed[:4], "little") % stride
                rows.append(values[phase::stride])
                budgets.append(append_budgets(norms)[phase::stride])
    if not rows:
        raise ValueError("no matching calibration traces")
    return np.concatenate(rows), np.concatenate(budgets), ids


def fit(args):
    codec = ShortCodec(args.native)
    manifest = cohort_manifest(args.artifacts, "original")
    values, budgets, prompts_used = calibration_sample(
        args.traces, args.stride, args.prompt, args.layer, manifest)
    original_rms, _ = row_features(values)
    row_norms = np.sqrt(WIDTH) * original_rms
    all_trials = defaultdict(list)
    for rotate in (False, True):
        work = hadamard(values) if rotate else values
        features = row_features(work)
        for choice in experiments():
            if choice.rotate != rotate:
                continue
            accepted = 0
            squared_relative = 0.
            for start in range(0, len(work), CHUNK):
                take = slice(start, start + CHUNK)
                payload = codec.encode_prepared(work[take], choice, tuple(x[take] for x in features))
                bound = distance_upper(values[take], codec.decode(payload, choice))
                accepted += int(np.count_nonzero(bound <= budgets[take]))
                relative = np.divide(bound, row_norms[take], out=np.zeros(len(bound)), where=row_norms[take] > 0)
                squared_relative += float(relative @ relative)
            label = choice.codec + ("_h128" if rotate else "")
            all_trials[label].append((accepted, squared_relative, choice))
        print(f"calibrated rotation={rotate} on {len(values):,} sampled rows", file=sys.stderr, flush=True)
    families = {}
    for name, trials in all_trials.items():
        gate = min(trials, key=lambda x: (-x[0], x[1]))
        error = min(trials, key=lambda x: (x[1], -x[0]))

        def summary(item):
            accepted, squared_relative, choice = item
            return {"choice": asdict(choice), "accepted_rows": accepted, "acceptance": accepted / len(values),
                    "rms_relative_outward_residual": (squared_relative / len(values)) ** .5}

        families[name] = {"profiles_tested": len(trials), "best_gate": summary(gate), "best_residual": summary(error)}
    dump(args.output, {"prompt_ids": prompts_used, "split": "calibration", "sample_rows": len(values),
                       "stride": args.stride, "layers": args.layer, "families": families})


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def self_check(codec):
    """Check packed fallbacks, extrema, and E8 searches against independent distances."""
    rng = np.random.default_rng(10)
    tiny, huge = 1, 0x7f7f
    extremes = np.array([
        [0] * WIDTH, [tiny, tiny | 0x8000] * 64, [huge, huge | 0x8000] * 64,
        [tiny, huge, tiny | 0x8000, huge | 0x8000] * 32,
        [0, tiny | 0x8000, tiny, huge] + [0] * 124,
        [0, 0x8000] * 64,
    ], dtype=np.uint16)
    arbitrary = rng.integers(0, 65536, (256, WIDTH), dtype=np.uint16)
    arbitrary[(arbitrary & 0x7f80) == 0x7f80] &= 0xff7f
    values = expand_bf16(np.concatenate((extremes, arbitrary)))
    row_lower = norm_bounds(values)[0]
    for size, bound in ((100, .044671), (132, .044629)):
        packed = encode_fallback(values, size)
        decoded = decode_fallback(packed)
        if (packed.shape != (len(values), size)
                or np.any(distance_upper(values, decoded) > np.maximum(0., down(down(bound) * row_lower)))):
            raise ArithmeticError(f"fallback {size} failed its own row bound")
    for choice in experiments():
        packed = codec.encode(values[:len(extremes)], choice)
        decoded = codec.decode(packed, choice)
        if (packed.shape != (len(extremes), SHORT_BYTES) or not np.all(np.isfinite(decoded))
                or np.any(decoded[[0, 5]])):
            raise ArithmeticError(f"extremal short row failed to round trip for {choice}")

    if not np.array_equal(codec.transform(values), hadamard(values)):
        raise ArithmeticError("native and reference Hadamard transforms differ")
    _, _, table = shell_tables()
    half = table.astype(np.float64) * .5
    if len(np.unique(table, axis=0)) != len(table):
        raise ArithmeticError("duplicate shell points")
    source = rng.standard_normal((8, WIDTH)) * np.arange(1, 9)[:, None]
    choice = ShortChoice("e8_shell", .28, .08, 4)
    packed = codec.encode(source, choice)
    words = packed.view("<u2")
    scale = scales_from_words(words[:, 0])
    blocks = source.reshape(-1, WIDTH // 8, 8) / scale[:, None, None]
    for packed_indices, block in zip(words[:, 1:].reshape(-1, 2), blocks.reshape(-1, 8), strict=True):
        for factor, code in zip((choice.ratio, 1), packed_indices, strict=True):
            best = np.square(block - factor * half).sum(axis=1).min()
            if np.square(block - factor * half[code]).sum() > best + 2e-12:
                raise ArithmeticError("the shell encoder exceeded the independent distance check")
            block = block - factor * half[code]

    choice = ShortChoice("e8_box", .28, .08)
    packed = codec.encode(source, choice)
    scale = scales_from_words(packed.view("<u2")[:, 0])
    selected = codec.decode(packed, choice).reshape(-1, WIDTH // 8, 8) / scale[:, None, None]
    blocks = source.reshape(-1, WIDTH // 8, 8) / scale[:, None, None]
    for decoded, block in zip(selected.reshape(-1, 8), blocks.reshape(-1, 8), strict=True):
        distances = []
        for half_coset in (0, .5):
            fields = np.arange(-8, 8) + half_coset
            states = (0., np.inf)
            for coordinate in block:
                square = np.square(coordinate - fields)
                even, odd = square[::2].min(), square[1::2].min()
                states = min(states[0] + even, states[1] + odd), min(states[1] + even, states[0] + odd)
            distances.append(states[0])
        if np.square(block - decoded).sum() > min(distances) + 2e-12:
            raise ArithmeticError("the box encoder exceeded the independent distance check")

    # The ordinary dense dot products lose a logit gap of 128 / sqrt(WIDTH).
    # Both packed streams must pass the public audit after the exact-shift retry.
    query = np.zeros((12, WIDTH), dtype=np.float32)
    query[:6, :2] = (2.**60, 1.)
    keys = np.zeros((2, 2, WIDTH), dtype=np.float32)
    keys[:, 0, 0] = 2.**60
    keys[0, 0, 1] = 128.
    raw_q = (query.view(np.uint32) >> 16).astype(np.uint16)
    raw_k = (keys.view(np.uint32) >> 16).astype(np.uint16)
    values = np.zeros((2, WIDTH))
    values[:, 0] = (1., -1.)
    counts, norms, streams = replay_stream(
        values[:1], np.array([1]), codec, {"box": ShortChoice("e8_box", 0., .5)},
        {"box": defaultdict(int)}, defaultdict(float), True)
    if counts["box"][0] != 1:
        raise ArithmeticError("the exact-shift attention fixture failed the short-row gate")
    for audit in audit_attention(raw_q, raw_k, values, 1, 0, norms, streams, directed=False).values():
        if (not audit["exact_shift_retry"] or audit["binary64_dense_error"] <= TOLERANCE
                or not 0. <= audit["observed_relative_error"] == audit["directed_error_upper"] < 1e-12):
            raise ArithmeticError("the exact-shift attention fixture failed the directed audit")


def stream_starts(short, fallback_size):
    sizes = np.where(short, SHORT_BYTES, fallback_size)
    return np.cumsum(sizes, dtype=np.intp) - sizes


@dataclass(frozen=True)
class MixedRows:
    """Store one little-endian tag bit and one sequential row payload."""
    tags: np.ndarray
    payload: np.ndarray
    codec: ShortCodec
    choice: ShortChoice
    fallback_size: int

    @classmethod
    def pack(cls, codec, choice, short, accepted, fallback):
        fallback_size = fallback.shape[1]
        if len(fallback) != len(short) - int(accepted.sum()):
            raise ValueError("mixed stream tag and fallback counts disagree")
        tags = np.packbits(accepted, bitorder="little")
        payload = np.empty(int(accepted.sum()) * SHORT_BYTES + fallback.size, dtype=np.uint8)
        offsets = stream_starts(accepted, fallback_size)
        payload[offsets[accepted, None] + np.arange(SHORT_BYTES)] = short[accepted]
        payload[offsets[~accepted, None] + np.arange(fallback_size)] = fallback
        return cls(tags, payload, codec, choice, fallback_size)

    def values_for_query(self, count, current_value):
        selected = np.unpackbits(self.tags, count=count, bitorder="little").astype(bool)
        offsets = stream_starts(selected, self.fallback_size)
        short = self.payload[offsets[selected, None] + np.arange(SHORT_BYTES)]
        fallback = self.payload[offsets[~selected, None] + np.arange(self.fallback_size)]
        values = np.empty((count + 1, WIDTH))
        values[:-1][selected] = self.codec.decode(short, self.choice)
        values[:-1][~selected] = decode_fallback(fallback)
        values[-1] = current_value
        return values


def read_key_ledgers(artifacts):
    rank_prefix = "kv_decoder_channel_rank_suffix_groups_16k"
    rank = group_rows(artifacts / f"{rank_prefix}.jsonl.gz", "original")
    rank |= group_rows(artifacts / f"{rank_prefix}_follow_up.jsonl.gz", "follow-up")
    coverage = coverage_rows(artifacts / "kv_decoder_coverage_groups_16k.csv.gz")
    if rank.keys() != coverage.keys() or len(rank) != 7168:
        raise ValueError("inconsistent archived key and retention-floor identities")
    return {key: (full_rank_scan(rank[key]["methods"]["8"], row, key),
                  rank[key]["methods"]["8"]["padded_stored_key_bytes"], row["retention_floor"])
            for key, row in coverage.items()}


def ledger_row(identity, accepted, projected):
    count = identity[4]
    key_bytes, padded_key_bytes, retention = projected
    tags = (count + 7) // 8
    methods = {}
    for name, short_rows in accepted.items():
        methods[name] = {"short_rows": short_rows}
        for size in FALLBACK_BYTES:
            value_bytes = short_rows * SHORT_BYTES + (count - short_rows) * size + tags
            methods[name][str(size)] = {"value_bytes": value_bytes,
                                        "tight_backing_bytes": key_bytes + value_bytes + NORM_BYTES,
                                        "padded_key_backing_bytes": padded_key_bytes + value_bytes + NORM_BYTES}
    return {**dict(zip(IDENTITY, identity, strict=True)), "retention_floor": retention,
            "dense_bytes": 512 * count, "short_tag_bytes": tags, "full_rank_key_bytes": key_bytes,
            "padded_full_rank_key_bytes": padded_key_bytes, "norm_bytes": NORM_BYTES, "methods": methods}


def audit_attention(raw_q, raw_k, values, position, group, norms, streams, *, directed):
    query = expand_bf16(raw_q[group * 6:(group + 1) * 6])
    keys = expand_bf16(raw_k[:position + 1, group])
    raw_values = values[:position + 1]
    result = evaluate_group(query, keys, raw_values[-1], streams, norms[:, position])
    dense = independent_dense(query, keys, raw_values)
    cap = norm_bounds(raw_values)[0].max()

    @cache
    def exact_reference():
        return dense_reference_bounds(query, keys, raw_values)

    audits = {}
    for name, (decoded, numeric, retry) in result.items():
        if decoded is None or not np.all(np.isfinite(decoded)):
            raise ArithmeticError(f"could not certify measured attention for {name}")
        error = (np.linalg.norm(decoded - dense, axis=1) / cap if cap
                 else np.where(np.any(decoded != 0., axis=1), np.inf, 0.))
        limit = min(down(TOLERANCE), up(up(VALUE_BUDGET) + numeric)) if cap else 0.
        mismatch = not np.all((0. <= error) & (error <= limit))
        audit = {"observed_relative_error": float(error.max()), "arithmetic_bound": numeric, "exact_shift_retry": retry}
        if directed or retry or mismatch:
            upper = reference_error_bounds(decoded, exact_reference())[1]
            if not np.all((0. <= upper) & (upper <= limit)):
                raise ArithmeticError(f"directed reference exceeds the certificate or tolerance for {name}")
            audit["directed_error_upper"] = float(upper.max())
            if retry or mismatch:
                # A large common logit offset can erase gaps in the binary64 diagnostic.
                audit["binary64_dense_error"] = audit["observed_relative_error"]
                audit["observed_relative_error"] = audit["directed_error_upper"]
        audits[name] = audit
    return audits


def replay_stream(values, positions, codec, choices, append, timers, need_attention):
    start = perf_counter()
    norm_prefix = prefix_norms(values)
    budgets = append_budgets(norm_prefix)
    timers["append_norms"] += perf_counter() - start
    trials = {}
    prepared = {False: values}
    if any(choice.rotate for choice in choices.values()):
        start = perf_counter()
        prepared[True] = codec.transform(values)
        timers["hadamard_append_shared"] += perf_counter() - start
    features = {rotate: row_features(work) for rotate, work in prepared.items()}
    zero_rows = int(np.count_nonzero(features[False][1] == 0))
    rejected_union = np.zeros(len(values), dtype=bool)
    for name, choice in choices.items():
        start = perf_counter()
        packed = codec.encode_prepared(prepared[choice.rotate], choice, features[choice.rotate])
        timers[f"{name}_encode"] += perf_counter() - start
        start = perf_counter()
        decoded = codec.decode(packed, choice)
        timers[f"{name}_decode"] += perf_counter() - start
        start = perf_counter()
        residual = distance_upper(values, decoded)
        accepted = residual <= budgets
        rejected_union |= ~accepted
        prefix_accepted = np.r_[0, np.cumsum(accepted)]
        append[name]["accepted_rows"] += int(prefix_accepted[-1])
        append[name]["zero_rows"] += zero_rows
        ratio = np.divide(residual[accepted], budgets[accepted], out=np.zeros(int(accepted.sum())),
                          where=budgets[accepted] > 0).max(initial=0.)
        append[name]["worst_accepted_fraction_of_gate"] = max(
            float(ratio), append[name]["worst_accepted_fraction_of_gate"])
        trials[name] = (packed, accepted, prefix_accepted[positions])
        timers[f"{name}_gate"] += perf_counter() - start
    streams = {}
    for size in FALLBACK_BYTES:
        start = perf_counter()
        all_fallbacks = encode_fallback(values[rejected_union], size)
        timers[f"fallback_{size}_shared_encode"] += perf_counter() - start
        start = perf_counter()
        for name, (packed, accepted, _) in trials.items():
            selected = all_fallbacks[~accepted[rejected_union]]
            stream = MixedRows.pack(codec, choices[name], packed, accepted, selected)
            if len(stream.tags) + len(stream.payload) != (
                    int(accepted.sum()) * SHORT_BYTES + selected.size + (len(values) + 7) // 8):
                raise ArithmeticError(f"packed {name}/{size} stream disagrees with its byte ledger")
            if need_attention:
                streams[f"{name}/{size}"] = stream
        timers[f"mix_{size}_all_choices"] += perf_counter() - start
    return {name: counts for name, (_, _, counts) in trials.items()}, norm_prefix, streams


def sample_stats(rows, appended, choices):
    report = {}
    cohorts = sorted({r["cohort"] for r in rows})
    workloads = sorted({r["workload"] for r in rows})
    crosses = (("all", "all"), *((c, "all") for c in cohorts), *(("all", w) for w in workloads),
               *((c, w) for c in cohorts for w in workloads))
    for cohort, workload in crosses:
        shard = [r for r in rows if cohort in ("all", r["cohort"]) and workload in ("all", r["workload"])]
        if not shard:
            continue
        append_shards = [stats for (c, w), stats in appended.items() if cohort in ("all", c) and workload in ("all", w)]
        totals = {name: {
            "rows": sum(item[name]["rows"] for item in append_shards),
            "accepted_rows": sum(item[name]["accepted_rows"] for item in append_shards),
            "zero_rows": sum(item[name]["zero_rows"] for item in append_shards),
            "worst_accepted_fraction_of_gate": max(item[name]["worst_accepted_fraction_of_gate"]
                                                   for item in append_shards)
        } for name in choices}
        for stats in totals.values():
            stats["acceptance"] = stats["accepted_rows"] / stats["rows"]
        for band in ("all", *BANDS):
            panel = [r for r in shard if band == "all" or band == BANDS[
                int(r["retention_floor"] > .5) + int(r["retention_floor"] > .8)]]
            if not panel:
                continue
            report[f"{cohort}/{workload}/{band}"] = {
                "groups": len(panel), "append": totals if band == "all" else None,
                "methods": {name: prefix_stats(panel, name) for name in choices}}
    return report


def prefix_stats(panel, name):
    totals = {}
    for size in FALLBACK_BYTES:
        entries = [row["methods"][name][str(size)] for row in panel]
        value = [entry["value_bytes"] / row["position"] for entry, row in zip(entries, panel, strict=True)]
        tight = [entry["tight_backing_bytes"] / row["dense_bytes"]
                 for entry, row in zip(entries, panel, strict=True)]
        padded = [entry["padded_key_backing_bytes"] / row["dense_bytes"]
                  for entry, row in zip(entries, panel, strict=True)]
        totals[str(size)] = {"value_bytes_per_history_row": describe(value),
                             "tight_backing_fraction": describe(tight), "padded_key_backing_fraction": describe(padded),
                             "prefixes_at_most_79_value_bytes": sum(ratio <= 79 for ratio in value),
                             "prefixes_at_most_half_tight_dense": sum(ratio <= .5 for ratio in tight),
                             "prefixes_at_most_half_padded_key_dense": sum(ratio <= .5 for ratio in padded)}
    acceptance = [row["methods"][name]["short_rows"] / row["position"] for row in panel]
    return {"prefix_acceptance": {**describe(acceptance), "min": min(acceptance), "max": max(acceptance)},
            "fallbacks": totals}


def replay_prompt(job, codec, choices, ledgers, audit_per_prompt, directed):
    cohort, meta, paths, hashes = job
    prompt = meta["id"]
    workload = meta["workload"]
    rows = {}
    audits = {}
    timers = defaultdict(float)
    append = {name: {"rows": 0, "accepted_rows": 0, "zero_rows": 0, "worst_accepted_fraction_of_gate": 0.}
              for name in choices}
    order = sorted(range(8 * len(paths)), key=lambda i: sha256(f"{prompt}:{i}".encode()).digest())
    sample = set(order[:audit_per_prompt])
    for layer_index, path in enumerate(paths):
        layer = int(path.stem.split("_")[-1])
        inspect_layer = any(8 * layer_index + slot in sample for slot in range(8))
        begin = perf_counter()
        raw_values, positions, raw_q, raw_k = load_values(path, meta, hashes, attention=inspect_layer)
        timers["trace_load"] += perf_counter() - begin
        last = int(positions[-1])
        for group in range(2):
            group_slots = [slot for slot in range(4) if 8 * layer_index + 4 * group + slot in sample]
            values = expand_bf16(raw_values[:, group])
            counts, norms, streams = replay_stream(values[:last], positions, codec, choices, append, timers,
                                                  bool(group_slots))
            for stats in append.values():
                stats["rows"] += last
            for slot, position in enumerate(map(int, positions)):
                key = cohort, workload, prompt, layer, position, group
                if key in rows:
                    raise ValueError(f"duplicate trace identity {key}")
                rows[key] = ledger_row(key, {name: int(chunks[slot]) for name, chunks in counts.items()}, ledgers[key])
                if slot in group_slots:
                    begin = perf_counter()
                    audits[key] = audit_attention(raw_q[slot], raw_k, values, position, group, norms, streams,
                                                 directed=directed)
                    timers["attention_sample"] += perf_counter() - begin
    return rows, audits, append, timers


def replay(args):
    started = perf_counter()
    codec = ShortCodec(args.native)
    fitted = json.loads(args.calibration.read_text())
    choices = {name: ShortChoice(**profile["best_gate"]["choice"]) for name, profile in fitted["families"].items()}
    if args.choice:
        choices = {name: choices[name] for name in args.choice}
    self_check(codec)
    ledgers = read_key_ledgers(args.artifacts)
    rows, appended, audits, jobs = {}, {}, {}, []
    timers = defaultdict(float)
    for cohort, traces in zip(COHORTS, (args.original, args.follow_up), strict=True):
        manifest = cohort_manifest(args.artifacts, cohort)
        for folder, meta in prompts(traces, "evaluation"):
            prompt = meta["id"]
            if args.prompt and prompt not in args.prompt:
                continue
            if prompt in fitted["prompt_ids"]:
                raise ValueError(f"calibration overlaps evaluation at {prompt}")
            hashes = prompt_layer_hashes(folder, meta, manifest)
            paths = [folder / filename for layer, filename in enumerate(hashes)
                     if not args.layer or layer in args.layer]
            if paths:
                jobs.append((cohort, meta, paths, hashes))
    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        pending = {
            workers.submit(replay_prompt, job, codec, choices, ledgers, args.audit_per_prompt, args.audit_directed): job[:2]
            for job in jobs
        }
        for complete in as_completed(pending):
            cohort, meta = pending[complete]
            result, measured, addition, clock = complete.result()
            if rows.keys() & result.keys():
                raise ValueError(f"duplicate trace group in {cohort}/{meta['id']}")
            rows.update(result)
            audits.update(measured)
            panel = appended.setdefault((cohort, meta["workload"]), {
                name: {"rows": 0, "accepted_rows": 0, "zero_rows": 0, "worst_accepted_fraction_of_gate": 0.}
                for name in choices})
            for name in choices:
                for field in ("rows", "accepted_rows", "zero_rows"):
                    panel[name][field] += addition[name][field]
                field = "worst_accepted_fraction_of_gate"
                panel[name][field] = max(panel[name][field], addition[name][field])
            for name, seconds in clock.items():
                timers[name] += seconds
            print(f"{cohort} {meta['id']}: {len(rows):,} cumulative prefixes", file=sys.stderr, flush=True)

    if not rows or (not args.prompt and not args.layer and rows.keys() != ledgers.keys()):
        raise ValueError("the evaluation traces did not match the projected prefix identities")
    with args.output.open("wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as stream:
        for key in sorted(rows):
            stream.write(json.dumps(rows[key], allow_nan=False, separators=(",", ":")).encode() + b"\n")
    report = {"scope": "Synchronized chronological appends. The query/current pair is exact and local.",
              "choices": {name: asdict(choice) for name, choice in choices.items()},
              "gate": "Outward distance to actual packed decode <= 0.045 times append-prefix norm lower bound.",
              "byte_model": "One full exact rank-key scan, one mixed packed value scan, one bit per row rounded up "
                            "to a prefix byte, and a 16-byte value norm pair. Padded sensitivity rounds only the "
                            "archived key streams. Shared resident decoder tables, intermediate scratch, and "
                            "actual device reads are outside this backing ledger.",
              "append_scope": "Each row counted once through the last visible historical row per prompt/layer/KV group.",
              "prefix_panel_percentiles": "Sample median and nearest-rank p95. Each prefix is a separate grouped query.",
              "panels": sample_stats(list(rows.values()), appended, choices),
              "numerical_attention_samples": [{**dict(zip(IDENTITY, key, strict=True)), "methods": audits[key]}
                                               for key in sorted(audits)]}
    dump(args.summary, report)
    if args.timings:
        dump(args.timings, {"elapsed_seconds": perf_counter() - started,
                            "rows_per_choice": sum(next(iter(x.values()))["rows"] for x in appended.values()),
                            "workers": args.workers, "summed_worker_wall_seconds_by_stage": dict(timers)})


def command_line():
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    fit_parser = subcommands.add_parser("fit")
    fit_parser.add_argument("traces", type=Path)
    fit_parser.add_argument("output", type=Path)
    fit_parser.add_argument("--stride", type=int, default=CALIBRATION_STRIDE)
    evaluate = subcommands.add_parser("replay")
    evaluate.add_argument("original", type=Path)
    evaluate.add_argument("follow_up", type=Path)
    evaluate.add_argument("calibration", type=Path)
    evaluate.add_argument("output", type=Path)
    evaluate.add_argument("summary", type=Path)
    evaluate.add_argument("--choice", action="append")
    evaluate.add_argument("--audit-per-prompt", type=int, default=1)
    evaluate.add_argument("--audit-directed", action="store_true")
    evaluate.add_argument("--timings", type=Path)
    evaluate.add_argument("--workers", type=int, default=1)
    for sub in (fit_parser, evaluate):
        sub.add_argument("--artifacts", type=Path, default=Path("artifacts"))
        sub.add_argument("--native", type=Path, required=True)
        sub.add_argument("--prompt", action="append")
        sub.add_argument("--layer", type=int, action="append")
    args = parser.parse_args()
    if args.command == "fit":
        if args.stride <= 0:
            parser.error("stride must be positive")
        fit(args)
    else:
        if args.audit_per_prompt < 0 or args.workers <= 0:
            parser.error("sample count must be nonnegative and workers must be positive")
        replay(args)


if __name__ == "__main__":
    command_line()
