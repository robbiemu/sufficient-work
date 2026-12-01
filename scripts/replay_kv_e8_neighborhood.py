#!/usr/bin/env python3
"""Test append-side E8 search against the held-out 16K shared-page certificate."""

import argparse
from collections import defaultdict
from dataclasses import asdict
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter, process_time

import numpy as np

from analyze_kv_lattice_frontier import identity, read_groups
from kv_cert_intervals import norm_bounds, scores
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_neighborhood import NeighborhoodCodec, refit_scale
from kv_e8_short import row_features
from kv_shared_page_search import improve, search
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes
from probe_kv_page_value_streaming import read_choices
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_e8_short import load_values
from replay_kv_lattice_finite_groups import key_roundtrip
from replay_kv_page_value_residuals import (
    IDENTITY, PAGE, WIDTH, ResidualPages, page_contributions, raw_pages, seal,
)
from replay_kv_shared_page_search import bytes_read, replay_choice


ROOT = Path(__file__).resolve().parents[1]
COHORTS = ("original", "follow-up")
LAYERS = (0, 13, 27)
MASK_IDS = (0, 2001, 2002, 2003, 2004)


def mask_from_id(index):
    if index == 0:
        return np.ones(WIDTH, dtype=np.int8)
    digest = sha256(f"K4d1 input signs {index}".encode()).digest()[:WIDTH // 8]
    return 1 - 2 * np.unpackbits(np.frombuffer(digest, dtype=np.uint8), bitorder="little").astype(np.int8)


def read_trace(root, prompt, layer, manifest, *, attention=False):
    folder = root / prompt["id"]
    local = json.loads((folder / "prompt.json").read_text())
    if local["id"] != prompt["id"]:
        raise ValueError(f"pinned prompt identity differs at {folder}")
    hashes = prompt_layer_hashes(folder, local, manifest)
    path = folder / f"layer_{layer:02}.npz"
    return load_values(path, local, hashes, attention=attention), hashes[path.name]


def calibrate(root, manifest, codec, choice):
    """Compare a fixed small sign bank on the first calibration prompt per workload."""
    prompts = [m for m in manifest.values() if m["split"] == "calibration" and m["split_index"] == 0]
    if {m["workload"] for m in prompts} != {"pg19", "ruler"} or len(prompts) != 2:
        raise ValueError("expected one calibration prompt per workload")
    blocks = []
    layer_hashes = {}
    for prompt in prompts:
        for layer in LAYERS:
            (values, positions, _, _), digest = read_trace(root, prompt, layer, manifest)
            layer_hashes[f"{prompt['id']}/{layer}"] = digest
            for group in range(2):
                offset = sha256(f"{prompt['id']}/{layer}/{group}".encode()).digest()[0] % 64
                blocks.append(expand_bf16(values[offset:positions[0]:64, group]))
    values = np.concatenate(blocks)
    scores = {}
    for index in MASK_IDS:
        signs = mask_from_id(index)
        start = process_time()
        packed = codec.encode(values * signs, choice)
        decoded = codec.decode(packed, choice) * signs
        scores[index] = {"relative_squared_error": float(np.sum((values - decoded)**2) / np.sum(values**2)),
                         "cpu_seconds": process_time() - start}
    best = min(MASK_IDS, key=lambda index: scores[index]["relative_squared_error"])
    return best, {"selected": best, "rows": len(values), "layer_sha256": layer_hashes, "candidates": scores}


def prepared_stream(values, codec, choice, selected):
    timings = {}

    def timed(name, task):
        start = process_time()
        result = task()
        timings[name] = process_time() - start
        return result

    prepared = timed("transform", lambda: codec.transform(values))
    features = row_features(prepared)
    greedy = timed("greedy_pack", lambda: codec.encode_prepared(prepared, choice, features))
    local = timed("local_pack", lambda: codec.encode_neighborhood(prepared, choice, features))
    greedy_refit = timed("greedy_scale_refit", lambda: refit_scale(codec, prepared, greedy, choice))
    local_refit = timed("local_scale_refit", lambda: refit_scale(codec, prepared, local, choice))
    signs = mask_from_id(selected)
    frozen = timed("calibrated_sign_pack", lambda: codec.encode(values * signs, choice))
    payloads = {
        "greedy": greedy, "local": local, "scale": greedy_refit, "local_scale": local_refit, "sign": frozen,
    }
    decodes = {}
    headers = {}
    for name, packed in payloads.items():
        decoded = codec.decode(packed, choice)
        if name == "sign":
            decoded *= signs
        decodes[name] = decoded
        headers[name] = seal(values, decoded)

    first, last = headers["greedy"], headers["local_scale"]
    take = (last.mean_radius <= first.mean_radius) & (last.sigma <= first.sigma)
    take &= np.any(greedy.reshape(-1, PAGE * greedy.shape[1])
                   != local_refit.reshape(-1, PAGE * greedy.shape[1]), axis=1)
    payloads["guarded"] = np.where(np.repeat(take, PAGE)[:, None], local_refit, greedy)
    decodes["guarded"] = np.where(np.repeat(take, PAGE)[:, None], decodes["local_scale"], decodes["greedy"])
    headers["guarded"] = ResidualPages(
        np.where(take[:, None], last.mean, first.mean),
        *(np.where(take, getattr(last, key), getattr(first, key))
          for key in ("mean_radius", "sigma", "gershgorin_sigma")),
    )
    return payloads, decodes, headers, timings, take


def frozen_identities(manifests):
    return {(cohort, prompt["workload"], prompt["id"], str(layer),
             str(prompt["query_positions"][0]), str(group))
            for cohort, manifest in manifests.items()
            for prompt in manifest.values()
            if prompt["split"] == "evaluation" and prompt["split_index"] == 0
            for layer in LAYERS for group in range(2)}


def replay_group(k, control, words, value_words, query, codec, choice, selected, prepared, *, frontier):
    packed, decoded, headers, timings, take = prepared
    n = int(k[4])
    complete = n // PAGE
    raw = expand_bf16(value_words[:n + 1])
    keys, key_cost = key_roundtrip(words[:n + 1])
    if key_cost != control["key_bytes"] or 512 * n != control["dense_bytes"]:
        raise ValueError(f"archived key or dense bill differs at {k}")
    cap_lo, cap_hi = (float(x.max()) for x in norm_bounds(raw))
    slo, shi = scores(query, keys)
    lo, hi = shifted_weights((slo, shi), shi.max(axis=1))
    reference = dense_reference_bounds(query, keys, raw)
    source = raw[:complete * PAGE]
    base_sse = np.sum((decoded["greedy"][:len(source)] - source)**2, axis=1)
    source_energy = float(np.sum(source**2))
    result = {}

    for name, payload in packed.items():
        page = headers[name].prefix(n)
        charge = page_contributions(lo, hi, page, cap_lo)
        greedy, _ = raw_pages(charge)
        local, _, _ = improve(charge, greedy)
        selected_pages, stats = search(charge) if frontier else (local, None)

        def decode(rows):
            data = codec.decode(payload[rows], choice)
            return data * mask_from_id(selected) if name == "sign" else data

        output, rem, arith, upper, raw_bytes = replay_choice(
            lo, hi, page, cap_lo, cap_hi, selected_pages, value_words[:n + 1], decode, charge)
        observed = reference_error_bounds(output, reference)[1]
        if not np.all((0. <= observed) & (observed <= upper)):
            raise ArithmeticError(f"directed reference exceeds reported error at {k}/{name}")

        bill = bytes_read(n, int(selected_pages.sum()), key_cost, control["padded_key_bytes"])
        if bill["raw_bytes"] != raw_bytes:
            raise ArithmeticError("raw value charge differs from replayed bytes")
        sign_bytes = 16 if name == "sign" and selected != 0 else 0
        sse = np.sum((decoded[name][:len(source)] - source)**2, axis=1)
        result[name] = {
            **bill, "backing_bytes": bill["backing_bytes"] + sign_bytes,
            "aligned_backing_bytes": bill["aligned_backing_bytes"] + (128 if sign_bytes else 0),
            "sign_bytes": sign_bytes, "raw_count_greedy": int(greedy.sum()), "raw_count_local": int(local.sum()),
            "raw_pages": np.flatnonzero(selected_pages).tolist(),
            "search_lower": None if stats is None else stats["lower"],
            "relative_squared_error": float(sse.sum()) / source_energy,
            "rows_sse_increased_1e12": int(np.count_nonzero(sse > base_sse * (1. + 1e-12) + 1e-30)),
            "pages_spectral_cap_higher": int(np.count_nonzero(page.sigma > headers["greedy"].sigma[:complete])),
            "pages_mean_radius_higher": int(np.count_nonzero(page.mean_radius > headers["greedy"].mean_radius[:complete])),
            "mean_spectral_cap": float(page.sigma.mean()), "mean_radius": float(page.mean_radius.mean()),
            "outward_residual": rem.tolist(), "outward_arithmetic": arith.tolist(),
            "outward_total": upper.tolist(), "directed_dense_error_upper": observed.tolist(),
            "payload_sha256": sha256(payload[:len(source)].tobytes()).hexdigest(),
        }

    archive = control["methods"]["e8/spectral"]
    old = result["greedy"]
    bill = bytes_read(n, old["raw_count_greedy"], key_cost, control["padded_key_bytes"])
    if (archive["key_passes"] != 1 or old["raw_count_greedy"] != archive["raw_pages"]
            or any(bill[m] != archive[m] for m in ("backing_bytes", "aligned_backing_bytes"))):
        raise ValueError(f"archived greedy 66-byte control differs at {k}")
    if result["guarded"]["pages_spectral_cap_higher"] or result["guarded"]["pages_mean_radius_higher"]:
        raise ArithmeticError("the page guard increased a certificate ingredient")
    return {**dict(zip(IDENTITY, k, strict=True)), "dense_bytes": 512*n, "archive_bytes": archive["backing_bytes"],
            "sealed_rows": len(source), "guard_selected_pages": int(take[:complete].sum()),
            "source_energy": source_energy, "append_seconds_cpu": timings, "methods": result}


def report(rows):
    by_stream = {}
    for row in rows:
        fields = identity(row)
        by_stream[fields[:4] + fields[5:]] = row

    def panel(sample):
        totals = {}
        for name in rows[0]["methods"]:
            m = [r["methods"][name] for r in sample]
            base = [r["methods"]["greedy"] for r in sample]
            total = sum(r["source_energy"] for r in sample)
            def hits(which, budget):
                return {identity(r) for r, value in zip(sample, which, strict=True)
                        if r["frontier"][str(budget)] and value["backing_bytes"] * 100 <= budget * r["dense_bytes"]}

            totals[name] = {
                "groups": len(m),
                "relative_squared_error": sum(r["source_energy"] * v["relative_squared_error"]
                                              for r, v in zip(sample, m, strict=True)) / total,
                "groups_saving_greedy_raw_pages_vs_greedy_codec": sum(
                    l["raw_count_greedy"] < r["raw_count_greedy"] for l, r in zip(m, base, strict=True)),
                "groups_saving_searched_raw_pages_vs_greedy_codec": sum(
                    len(l["raw_pages"]) < len(r["raw_pages"]) for l, r in zip(m, base, strict=True)),
                "groups_costing_extra_searched_raw_pages_vs_greedy_codec": sum(
                    len(l["raw_pages"]) > len(r["raw_pages"]) for l, r in zip(m, base, strict=True)),
                "page_spectral_increase_count": sum(v["pages_spectral_cap_higher"] for v in m),
                "page_mean_radius_increase_count": sum(v["pages_mean_radius_higher"] for v in m),
                "row_sse_increase_count": sum(v["rows_sse_increased_1e12"] for v in m),
                "max_directed_error": max(max(v["directed_dense_error_upper"]) for v in m),
                "uncovered_hits": {str(b): len(hits(m, b)) for b in (44, 46, 48)},
                "new_hits_after_greedy_codec_search": {
                    str(b): len(hits(m, b) - hits(base, b)) for b in (44, 46, 48)},
                "lost_hits_after_greedy_codec_search": {
                    str(b): len(hits(base, b) - hits(m, b)) for b in (44, 46, 48)},
            }
        return totals

    return {
        "unique_streams": len(by_stream),
        "panels": {"all": panel(rows), "frozen": panel([r for r in rows if r["frozen"]]),
                   "48_percent_frontier": panel([r for r in rows if r["frontier"]["48"]]),
                   "46_percent_floor_eligible": panel([r for r in rows if r["frontier"]["46"]])},
        "cpu_seconds_per_16k_stream_median": {
            n: median(row["append_seconds_cpu"][n] * 16384 / row["stream_rows"] for row in by_stream.values())
            for n in rows[0]["append_seconds_cpu"]
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("follow_up", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--artifacts", type=Path, default=ROOT / "artifacts")
    args = parser.parse_args()
    started = perf_counter()
    paths = dict(zip(COHORTS, (args.original, args.follow_up), strict=True))
    manifests = {cohort: cohort_manifest(args.artifacts, cohort) for cohort in COHORTS}
    codec = NeighborhoodCodec(args.library.resolve())
    choice = read_choices(args.artifacts / "kv_decoder_e8_short_calibration_16k.json")["e8"]
    selected, calibration = calibrate(args.original, manifests["original"], codec, choice)
    print(json.dumps(calibration), flush=True)
    frontier = read_groups(args.artifacts / "kv_lattice_target_groups_16k.csv.gz")
    controls = read_groups(args.artifacts / "kv_decoder_page_value_residuals_groups_16k.jsonl.gz")
    targets = {key for key, item in frontier.items() if any(
        item[f"uncovered_{budget}"] == "1" and int(item[f"page_allowance_{budget}"]) >= 0 for budget in (46, 48))}
    frozen = frozen_identities(manifests)
    if len(frontier) != 7168 or frontier.keys() != controls.keys() or len(targets) != 44 or len(frozen) != 24:
        raise ValueError("pinned frontier or frozen selection changed")
    jobs = defaultdict(list)
    for key in targets | frozen:
        jobs[key[:4] + (key[5],)].append(key)

    rows = []
    with args.ledger.open("wb") as handle, gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=handle) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream:
            for (cohort, workload, pid, layer, group), keys in sorted(jobs.items()):
                prompt = manifests[cohort][pid]
                if prompt["split"] != "evaluation" or prompt["workload"] != workload:
                    raise ValueError("wrong held-out prompt identity")
                (value_words, positions, queries, key_words), layer_digest = read_trace(
                    paths[cohort], prompt, int(layer), manifests[cohort], attention=True)
                g = int(group)
                maximum = max(int(k[4]) for k in keys)
                selected_raw = np.ascontiguousarray(value_words[:maximum + 1, g])
                selected_keys = np.ascontiguousarray(key_words[:maximum + 1, g])
                source = expand_bf16(selected_raw[:maximum // PAGE * PAGE])
                prepared = prepared_stream(source, codec, choice, selected)
                for key in sorted(keys):
                    slot = positions.tolist().index(int(key[4]))
                    q = expand_bf16(queries[slot, 6 * g:6 * (g + 1)])
                    row = replay_group(key, controls[key], selected_keys, selected_raw, q, codec, choice,
                                       selected, prepared, frontier=key in targets)
                    target = {str(b): frontier[key][f"uncovered_{b}"] == "1" and
                              int(frontier[key][f"page_allowance_{b}"]) >= 0 for b in (44, 46, 48)}
                    row.update(frontier=target, frozen=key in frozen, source_layer_sha256=layer_digest,
                               stream_rows=len(source))
                    stream.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
                    stream.flush()
                    rows.append(row)
                    counts = {n: len(v["raw_pages"]) for n, v in row["methods"].items()}
                    print(f"{len(rows)}/{len(targets | frozen)} {pid} L{layer} G{group} N{key[4]} {counts}",
                          flush=True)

    if len(rows) != len(targets | frozen) or {identity(row) for row in rows} != targets | frozen:
        raise ValueError("replay did not see all selected groups")
    summary = {"host": platform.machine(), "choice": asdict(choice), "calibration": calibration,
               "adjacency_setup_seconds": codec.setup_seconds,
               "adjacency_bytes": codec.neighbors.nbytes + codec.neighbor_counts.nbytes,
               "measured_elapsed_seconds": perf_counter() - started, **report(rows)}
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
