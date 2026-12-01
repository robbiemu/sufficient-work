#!/usr/bin/env python3
"""Redo six-head selective rank decisions with 79-byte lattice and 100-byte scalar values."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter, process_time

import numpy as np

from kv_cert_intervals import distance_upper, down, iter_bf16_dots, norm_bounds, sqrt_upper, up
from kv_cert_reference import _mass_integers, dense_reference_bounds, reference_error_bounds
from kv_e8_short import SCALAR_GRID, decode_fallback, encode_fallback
from kv_lattice_finite import ShellIndex
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_bins import bin_endpoints
from replay_kv_channel_rank_suffix import append_stream, run as run_rank
from replay_kv_coded_value_scan import unpack
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import NORM_BYTES, RECORD, WIDTH
from replay_kv_refined_key_scan import Certificate, Values, line_bytes


IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")
STREAM = ("cohort", "workload", "prompt", "layer", "group")
BUDGETS = (44, 46, 48)
STEPS = (79, 100)
ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
LATTICE_FACTOR = up(sqrt_upper(11.) * (111 / 8192))
SCALAR_FACTOR = up(44671 / 1_000_000)


def identity(row, fields=IDENTITY):
    return tuple(row[k] for k in fields)


def digest(data):
    return sha256(data).hexdigest()


def stream_name(row):
    return f"{row['cohort']}__{row['prompt']}__{row['layer']}__{row['group']}"


def source_rows(artifacts):
    """Join on every identity before choosing any panel or modeling any key bytes."""
    fields = {}
    for cohort, suffix in (("original", ""), ("follow-up", "_follow_up")):
        path = artifacts / f"kv_decoder_channel_rank_suffix_groups_16k{suffix}.jsonl.gz"
        with gzip.open(path, "rt") as f:
            for r in map(json.loads, f):
                k = identity(dict(r, cohort=cohort))
                entry = r["methods"]["8"]
                if k in fields or not entry["verified"]:
                    raise ValueError(f"invalid fixed-132-byte baseline at {k}")
                fields[k] = (entry["key_bytes"], entry["refined_keys"], entry["refinement_batches"])
    groups = []
    with gzip.open(artifacts / "kv_lattice_target_groups_16k.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            entry = {key: row[key] if key in IDENTITY[:3] else int(row[key]) for key in IDENTITY}
            k = identity(entry)
            n = entry["position"]
            fixed, refinements, batches = fields.pop(k)
            if (int(row["dense_bytes"]) != 512 * n or any(
                    int(row[f"selective_fixed{w}_bytes"]) != fixed + w * n + NORM_BYTES for w in STEPS)):
                raise ValueError(f"archived fixed-decision prices disagree for {k}")
            entry.update(fixed_key_bytes=fixed, fixed_refined_keys=refinements, fixed_batches=batches,
                         **{f"uncovered_{b}": bool(int(row[f"uncovered_{b}"])) for b in BUDGETS})
            groups.append(entry)
    if len(groups) != 7168 or fields:
        raise ValueError("expected the same 7,168 unique groups in both archived ledgers")
    return sorted(groups, key=identity)


def panels(rows):
    by_stream = {}
    for row in rows:
        by_stream.setdefault(identity(row, STREAM), []).append(row)
    selected = {}
    for pair in sorted({identity(r, IDENTITY[:2]) for r in rows}):
        population = [r for r in rows if identity(r, IDENTITY[:2]) == pair]
        # The archived fixed-79 forecast divided by 512*n has the same ordering.
        target = min(population, key=lambda r: (-Fraction(r["fixed_key_bytes"] + NORM_BYTES,
                                                           r["position"]), identity(r)))
        selected[identity(target, STREAM)] = target["position"]
    return by_stream, selected


@cache
def index():
    return ShellIndex()


def lattice_scales(codes):
    octave, fraction = np.divmod(codes.astype(np.int32) - 1, 128)
    return np.where(codes == 0, 0., np.ldexp((128 + fraction).astype(np.float64), octave - 140))


def scalar_stream(raw):
    """Decode the archived 100-byte control used in the pinned corpus audit.

    Its grid has 191244 where the universal-bound proof uses 190244.
    The returned proposed radius and relative cap require raw-row checks.
    """
    start = process_time()
    packed = encode_fallback(raw, 100)
    encoded = process_time()
    decoded = decode_fallback(packed)
    finished = process_time()
    peaks = expand_bf16(np.ascontiguousarray(packed[:, :4]).view("<u2"))
    codes = unpack(packed[:, 4:], 6).reshape(-1, 2, 64).astype(np.int16) & 31
    gaps = np.diff(SCALAR_GRID)
    halfwidth = np.maximum(np.r_[0, gaps], np.r_[gaps, 0])[codes]
    # A peak is reconstructed exactly in every nonzero block. Every size-31
    # cell has the same worst-case radius, so removing any one is sufficient.
    at = np.argmax(codes, axis=2)[..., None]
    if np.any((peaks != 0) & (np.take_along_axis(codes, at, axis=2)[..., 0] != 31)):
        raise ValueError("nonzero scalar block lacks its exact BF16 peak")
    np.put_along_axis(halfwidth, at, 0, axis=2)
    # These products are dyadics with <= 8+21 significant bits.
    cell = np.ldexp(halfwidth * peaks[..., None], -21).reshape(-1, WIDTH)
    per_cell = norm_bounds(cell)[1]
    # ||v-vhat|| <= e||v|| <= e/(1-e)||vhat||.
    factor = up(SCALAR_FACTOR / down(1. - SCALAR_FACTOR))
    decoded_norm = norm_bounds(decoded)[1]
    radius = np.minimum(per_cell, np.where(decoded_norm == 0., 0., up(factor * decoded_norm)))
    return decoded, radius, decoded_norm, {
        "mode": "packed", "payload_sha256": digest(packed.tobytes()), "rows": len(raw),
        "pack_cpu_s": encoded - start, "decode_cpu_s": finished - encoded,
    }


def packed_lattice(words):
    start = process_time()
    codec = index()
    built = process_time()
    payload = b"".join(codec.encode(row.tolist()) for row in words)
    encoded = process_time()
    decoded = np.array([codec.decode(payload[i:i + 79]) for i in range(0, len(payload), 79)])
    end = process_time()
    codes = np.frombuffer(payload, dtype=np.uint8).reshape(len(words), 79)[:, :2].copy().view("<u2").ravel()
    info = {"mode": "packed", "rows": len(words), "payload_sha256": digest(payload),
            "build_cpu_s": built - start, "pack_cpu_s": encoded - built, "decode_cpu_s": end - encoded}
    return decoded, codes, info


def precision_output(query, current, tail, packed, count, values):
    """Complete with stored ranks, exact integer dots, directed masses and exact dyadic V."""
    full = count // RECORD
    tags = packed.raw_tag[:full]
    words = np.empty((count + 1, WIDTH), dtype=np.uint16)
    records = words[:full * RECORD].reshape(full, RECORD, WIDTH)
    records[tags] = packed.raw_exceptions[:int(tags.sum())]
    valid = np.flatnonzero(~tags)
    lo, hi = bin_endpoints(*packed.fields.fields(slice(len(valid))), packed.fields.bits)
    for i, record in enumerate(valid):
        records[record] = packed.suffix.read(record, lo[i], hi[i])
    words[full * RECORD:] = np.vstack((tail, current))
    dots = np.concatenate([x for _, x in iter_bf16_dots(query, expand_bf16(words))], axis=1)
    # All decoded values and the local BF16 row are integer multiples of
    # 2^-155, including at the least positive lattice scale (e=-140).
    scaled = np.ldexp(values.decoded, 155)
    if np.any(scaled != np.trunc(scaled)):
        raise ArithmeticError("a decoded coordinate falls outside the exact fixed-point grid")
    units = np.frompyfunc(int, 1, 1)(scaled)
    beta = Fraction(9, 200)
    cap_lower = Fraction.from_float(float(values.cap_lo))
    # Each exact lower-mass mean coordinate is <= (1+beta)*Vmax. Correct
    # binary64 rounding adds at most 2^-53 of its magnitude plus 2^-1075.
    # A nonzero original BF16 Vmax >= 2^-133, even at the smallest subnormal.
    global_roundoff = WIDTH * ((1 + beta) * Fraction(1, 1 << 53) + Fraction(1, 1 << 942))
    bits = 160
    while True:
        low, high = _mass_integers(dots, WIDTH, bits)
        den, num = low.sum(axis=1), low @ units
        output = np.empty((len(query), WIDTH))
        numeric = np.empty(len(query))
        for h in range(len(query)):
            rounding = Fraction(0)
            for j in range(WIDTH):
                mean = Fraction(num[h, j], den[h] << 155)
                output[h, j] = float(mean)
                rounding += abs(Fraction.from_float(output[h, j]) - mean)
            gap = Fraction(sum(high[h] - low[h]), den[h])
            rounding_bound = min(rounding / cap_lower, global_roundoff)
            numeric[h] = up(float(2 * (1 + beta) * gap + rounding_bound))
        value = np.full(len(query), up(float(beta)))
        result = Certificate(output, up(value + numeric), np.zeros(len(query)), value, numeric,
                             None, None, None)
        if eligible(result):
            return result
        bits *= 2


def joint(query, words, count, original_local, historical_norm, decoded, decoded_norm, radius, packed, width):
    """Certify supplied row enclosures and the codec's justified relative cap."""
    local_norm = norm_bounds(original_local)
    cap_lo, cap_hi = (max(a, b) for a, b in zip(historical_norm, local_norm, strict=True))
    if not 0. <= cap_lo <= cap_hi < np.inf:
        raise ArithmeticError("invalid BF16 norm enclosure")
    key = dict(key_bytes=0, aligned_key_bytes=0, stored_key_bytes=0, padded_stored_key_bytes=0,
               rank_payload_read=0, rank_directory_read=0, key_bytes_with_bin_rereads=0,
               refinement_batches=0, exact_integer_retry=False, refined_keys=0)
    extra = 0
    if cap_hi == 0.:
        result = Certificate.zero(len(query), WIDTH)
        value_bytes = 0
    else:
        if cap_lo <= 0.:
            raise ArithmeticError("invalid positive norm enclosure")
        point = np.vstack((decoded[:count], original_local))
        # Both codecs give a second cap through their uniform relative error.
        envelope = up((LATTICE_FACTOR if width == 79 else SCALAR_FACTOR) * cap_hi)
        values = Values(point, np.r_[decoded_norm[:count], local_norm[1]],
                        np.r_[np.minimum(radius[:count], envelope), 0.], cap_lo, cap_hi)
        tail = words[count // RECORD * RECORD:count]
        result, key = run_rank(query, words[count], tail, values, packed, count)
        if not eligible(result):
            result = precision_output(query, words[count], tail, packed, count, values)
            extra = key["stored_key_bytes"]
        value_bytes = count * width
    if not eligible(result):
        raise ArithmeticError("failed to certify the six emitted heads")
    retry = int(key["exact_integer_retry"])
    key_bytes = key["key_bytes"] + extra
    backing = key_bytes + value_bytes + NORM_BYTES
    reread = value_bytes * (key["refinement_batches"] + retry + int(extra > 0))
    bin_reread = key["key_bytes_with_bin_rereads"] - key["key_bytes"]
    return result, {
        "key_bytes": key_bytes, "value_bytes": value_bytes, "norm_bytes": NORM_BYTES, "backing_bytes": backing,
        "rank_directory_read": key["rank_directory_read"], "rank_payload_read": key["rank_payload_read"],
        "refined_keys": key["refined_keys"], "refinement_batches": key["refinement_batches"],
        "exact_integer_retry": bool(retry), "precision_completion_key_bytes": extra,
        "value_reread_bytes": reread, "bin_reread_bytes": bin_reread,
        "exact_key_spill_bytes": retry * key["stored_key_bytes"],
        "aligned_backing_bytes": (key["aligned_key_bytes"] + (key["padded_stored_key_bytes"] if extra else 0)
                                  + line_bytes(value_bytes, 128) + line_bytes(NORM_BYTES, 128)),
        "certified_per_head": result.upper.tolist(), "key_upper_max": float(result.key_upper.max()),
        "value_upper_max": float(result.value_upper.max()), "numeric_upper_max": float(result.numeric_upper.max()),
        "decoded_output_sha256": digest(result.output.astype("<f8").tobytes()),
    }


@cache
def manifest(artifacts, cohort):
    return cohort_manifest(artifacts, cohort)


def replay_stream(job):
    rows, pilot_position, directed_position, args = job
    first = rows[0]
    folder = args.traces if first["cohort"] == "original" else args.follow_up
    pinned = manifest(args.artifacts, first["cohort"])
    by_n = {r["position"]: r for r in rows}
    last = max(by_n)
    group = first["group"]
    prompt = pinned[first["prompt"]]
    if prompt["split"] != "evaluation" or prompt["workload"] != first["workload"]:
        raise ValueError("requested group disagrees with the pinned evaluation manifest")
    directory = folder / first["prompt"]
    hashes = prompt_layer_hashes(directory, prompt, pinned)
    filename = f"layer_{first['layer']:02}.npz"
    source = hashes[filename]
    with verified_layer(directory / filename, hashes) as layer:
        slots = layer["query_positions"].tolist()
        if slots != prompt["query_positions"] or set(slots) != set(by_n):
            raise ValueError("layer query positions disagree with the group identities")
        keys, vals, q = layer["k"], layer["v"], layer["q"]
        if (keys.shape != (prompt["length"], 2, WIDTH) or vals.shape != keys.shape or q.shape != (4, 12, WIDTH)
                or any(x.dtype != np.uint16 for x in (keys, vals, q))):
            raise ValueError("expected BF16 grouped-query captures of width 128")
        queries = expand_bf16(q[:, 6 * group:6 * (group + 1)])
        words = np.ascontiguousarray(keys[:last + 1, group])
        value_words = np.ascontiguousarray(vals[:last + 1, group])
        del keys, vals, q
    name = stream_name(first)
    raw = expand_bf16(value_words)
    t = process_time()
    packed, _ = append_stream(words[:last], 8)
    key_pack_cpu = process_time() - t
    lo, hi = norm_bounds(raw)
    if pilot_position is not None:
        decoded, codes, lattice_info = packed_lattice(value_words[:last])
    else:
        from kv_selective_lattice_points import represented_rows
        decoded, codes, lattice_info = represented_rows(value_words[:last], lo[:last], hi[:last],
                                                       args.library, index, name)
    scales = lattice_scales(codes)
    lattice_info["decoded_sha256"] = digest(decoded.astype("<f8").tobytes())
    lattice = decoded, np.where(codes == 0, 0., up(LATTICE_FACTOR * scales)), norm_bounds(decoded)[1], lattice_info
    scalar = scalar_stream(raw[:last])
    meta = {"stream": {k: first[k] for k in STREAM}, "source_layer_sha256": source, "key_pack_cpu_s": key_pack_cpu,
            "rows": last, "79": lattice_info, "100": scalar[-1], "groups": []}
    for width, (represented, radius, _, info) in zip(STEPS, (lattice, scalar), strict=True):
        residual = distance_upper(raw[:last], represented)
        if np.any(residual > radius):
            raise ArithmeticError(f"{name}: {width}-byte row radius failed the directed check")
        relative = np.divide(residual, lo[:last], out=np.zeros_like(residual), where=lo[:last] > 0.)
        if np.any((lo[:last] == 0.) & (residual != 0.)):
            raise ArithmeticError(f"{name}: a zero row changed")
        relative_upper = float(up(relative.max()))
        if width == 100 and relative_upper > down(44671 / 1_000_000):
            raise ArithmeticError(f"{name}: the archived 100-byte grid needs a stronger relative cap")
        info["max_relative_row_residual_upper"] = relative_upper
    for n, row in sorted(by_n.items()):
        query = queries[slots.index(n)]
        raw_keys = expand_bf16(words[:n + 1])
        dense = independent_dense(query, raw_keys, raw[:n + 1])
        normalized = max(np.linalg.norm(raw[:n + 1], axis=1))
        reference = None
        out = {**row, "dense_bytes": 512 * n}
        for width, (represented, radius, decoded_norm, _) in zip(STEPS, (lattice, scalar), strict=True):
            start = process_time()
            result, entry = joint(query, words, n, raw[n], (lo[:n].max(), hi[:n].max()),
                                  represented, decoded_norm, radius, packed, width)
            entry["query_cpu_s"] = process_time() - start
            error = np.linalg.norm(result.output - dense, axis=1)
            if normalized:
                error /= normalized
            mismatch = np.any(error > result.upper + 1e-12)
            entry["binary64_dense_error_per_head"] = error.tolist()
            if (n in (pilot_position, directed_position) or mismatch or entry["exact_integer_retry"]
                    or entry["precision_completion_key_bytes"]):
                if reference is None:
                    reference = dense_reference_bounds(query, raw_keys, raw[:n + 1])
                bound = reference_error_bounds(result.output, reference)[1]
                if np.any(bound > result.upper):
                    raise ArithmeticError(f"{name} {n}: independent directed dense error exceeds certificate")
                entry["directed_dense_error_per_head"] = bound.tolist()
            out[str(width)] = entry
        meta["groups"].append(out)
    target = args.scratch / (name + ".json")
    with NamedTemporaryFile("w", dir=target.parent, prefix=name, suffix=".partial", delete=False) as tmp:
        json.dump(meta, tmp, allow_nan=False, separators=(",", ":"))
        tmp.write("\n")
    Path(tmp.name).replace(target)
    return name


def run(args):
    rows = source_rows(args.artifacts)
    streams, pilots = panels(rows)
    by_prompt = {}
    for r in rows:
        by_prompt.setdefault(r["prompt"], []).append(r)
    # One independent dense reference per held-out prompt, plus the four pilot extrema.
    directed = {}
    for group in by_prompt.values():
        picked = min(group, key=lambda r: sha256(repr(identity(r)).encode()).digest())
        directed[identity(picked, STREAM)] = picked["position"]
    jobs = []
    for key, group in streams.items():
        if args.scope == "pilot" and key not in pilots:
            continue
        if args.scope == "targets" and key not in pilots and not any(r["uncovered_44"] for r in group):
            continue
        path = args.scratch / (stream_name(group[0]) + ".json")
        if path.exists():
            record = json.loads(path.read_text())
            if set(map(identity, record["groups"])) != set(map(identity, group)):
                raise ValueError(f"incomplete existing replay at {path}")
            continue
        jobs.append((group, pilots.get(key), directed.get(key), args))
    jobs.sort(key=lambda j: (j[1] is None, -sum(r["uncovered_48"] for r in j[0]),
                             -sum(r["uncovered_46"] for r in j[0]), -sum(r["uncovered_44"] for r in j[0]),
                             identity(j[0][0], STREAM)))
    args.scratch.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    print(f"{len(jobs)} streams, {args.workers} workers", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        work = [pool.submit(replay_stream, job) for job in jobs]
        for i, future in enumerate(as_completed(work), 1):
            name = future.result()
            if i < 5 or i % 25 == 0 or i == len(work):
                print(f"{i}/{len(work)} streams, {perf_counter() - start:.1f}s wall, last {name}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    ap.add_argument("--traces", required=True, type=Path)
    ap.add_argument("--follow-up", required=True, type=Path)
    ap.add_argument("--scratch", required=True, type=Path)
    ap.add_argument("--scope", choices=("pilot", "targets", "all"), default="all")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--library", type=Path)
    run(ap.parse_args())


if __name__ == "__main__":
    main()
