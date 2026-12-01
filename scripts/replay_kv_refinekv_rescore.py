#!/usr/bin/env python3
"""Compare one-shot, fixed-order and capped mixed-state RefineKV on pinned traces.

    python scripts/replay_kv_refinekv_rescore.py replay --panel ladder \
        --original DIR --follow-up DIR --ladder DIR --output groups.jsonl.gz
    python scripts/replay_kv_refinekv_rescore.py replay --panel fresh \
        --fresh DIR --output generated.jsonl.gz
    python scripts/replay_kv_refinekv_rescore.py summarize groups.jsonl.gz generated.jsonl.gz

The ladder uses the established seven-layer, two-position, two-KV-group
cross-section at 8K, 16K and near 32K. Census16 covers every evaluation
prompt, layer, selected teacher-forced position and KV group at 16K.
"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys

import numpy as np

from kv_cert_reference import dense_reference_bounds
from kv_refinekv_rescore import Group, Header
from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_decoder_headroom import expand_bf16


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
LAYERS = (0, 4, 8, 13, 18, 22, 27)
MODES = ("tau01", "tau10", "fixed", "two", "four", "every")
MANIFEST = {
    "original": "kv_decoder_trace_manifest_16k.json",
    "follow-up": "kv_decoder_trace_manifest_16k_follow_up.json",
    "ladder": "kv_decoder_context_ladder_manifest.json",
    "fresh": "kv_decoder_fresh_continuation_manifest.json",
}
MANIFEST_SHA256 = {
    "original": "1e18ae78bd0b7637d70c920a172aff012d186b9010782c535325d592ebc75f20",
    "follow-up": "02b286b5036cb2d9119b75575ddd779249caf7ae34aa62d3c5c75a7a22223e9d",
    "ladder": "a6021f784998a51840758618b6a6f9858bc1b2648a474e0af8add5f43e6c5fed",
    "fresh": "11a63f582d4bd7ac46b05b32465bf47ad11d75d94568aff3b8e9c9d43ffa0e70",
}


def panel(args):
    manifests, digests = {}, {}
    for name, filename in MANIFEST.items():
        if (args.panel == "fresh") != (name == "fresh"):
            continue
        payload = (args.artifacts / filename).read_bytes()
        digests[name] = sha256(payload).hexdigest()
        if digests[name] != MANIFEST_SHA256[name]:
            raise ValueError("pinned manifest digest differs for " + filename)
        rows = json.loads(payload)["prompts"]
        manifests[name] = {m["id"]: m for m in rows}
        if len(manifests[name]) != len(rows):
            raise ValueError("duplicate prompt in " + filename)
    entries = []
    if args.panel == "fresh":
        entries = [("fresh", m["cohort"], m, 32768, (0, 13, 27),
                    tuple(range(len(m["query_positions"])))) for m in manifests["fresh"].values()]
    elif args.panel == "census16":
        for name in ("original", "follow-up"):
            entries.extend((name, name, m, 16384, range(28), range(4))
                           for m in manifests[name].values() if m["split"] == "evaluation")
    else:
        for m in manifests["ladder"].values():
            name, length = m["cohort"], m["nominal_context_length"]
            entries.append(("ladder", name, m, length, LAYERS, (0, 3)))
            if length == 8192:
                entries.append((name, name, manifests[name][m["source_16k_id"]],
                                16384, LAYERS, (0, 3)))
    jobs, audit = [], defaultdict(list)
    for root, cohort, meta, context, layers, positions in entries:
        if meta["split"] != "evaluation":
            raise ValueError("calibration prompt in evaluation panel")
        for layer in layers:
            job = (root, cohort, meta["id"], layer, context, tuple(positions))
            jobs.append(job)
            for j in positions:
                for group in range(2):
                    audit[context, meta["workload"]].append((root, meta["id"], layer, j, group))
    if len(set(jobs)) != len(jobs):
        raise ValueError("nonunique stream identities")
    # One reproducibly chosen full integer/Decimal reference per workload and
    # context in each panel. This decision precedes loading any query arrays.
    audited = {min(rows, key=lambda x: sha256(repr(x).encode()).digest()) for rows in audit.values()}
    jobs.sort()
    if args.limit_streams:
        jobs = jobs[:args.limit_streams]
    results = []
    for root, cohort, name, layer, context, positions in jobs:
        base = getattr(args, root.replace("-", "_"))
        if base is None:
            raise ValueError("missing trace root for " + root)
        chosen = [(j, g) for j in positions for g in range(2)
                  if (root, name, layer, j, g) in audited]
        results.append((args.panel, root, cohort, base / name, manifests[root][name],
                        layer, context, positions, chosen, digests[root]))
    return results


def replay(task):
    name, source, cohort, folder, meta, layer, context, query_ids, audit, digest = task
    if source == "fresh":
        tokens = (folder / "token_ids.npy").read_bytes()
        if sha256(tokens).hexdigest() != meta["token_file_sha256"]:
            raise ValueError("fresh token file hash mismatch")
        ids = np.load(BytesIO(tokens), allow_pickle=False)
        prefill = meta["prefill_length"]
        if sha256(ids[:prefill].astype("<u4").tobytes()).hexdigest() != meta["prefill_sha256_le_u32"]:
            raise ValueError("fresh prefill hash mismatch")
        for query in meta["queries"]:
            p = query["position"]
            if sha256(ids[:p+1].astype("<u4").tobytes()).hexdigest() != query["prefix_sha256_le_u32_through_local_token"]:
                raise ValueError("fresh query prefix mismatch")
        hashes = meta["layer_file_sha256"]
        if sha256(b"".join(bytes.fromhex(hashes[k]) for k in sorted(hashes))).hexdigest() != meta["layers_sha256"]:
            raise ValueError("fresh layer manifest mismatch")
    else:
        local = json.loads((folder / "prompt.json").read_text())
        hashes = prompt_layer_hashes(folder, local, {meta["id"]: meta})
        prefill = meta["query_positions"][0]
    filename = f"layer_{layer:02d}.npz"
    with verified_layer(folder / filename, hashes) as arrays:
        q, kw, vw, positions = (arrays[key] for key in ("q", "k", "v", "query_positions"))
    if (positions.tolist() != meta["query_positions"] or q.shape != (len(positions), 12, 128)
            or kw.shape != vw.shape or kw.shape != (meta["length"], 2, 128)
            or any(x.dtype != np.uint16 for x in (q, kw, vw))):
        raise ValueError("invalid verified BF16 layer")
    rows = []
    for g in range(2):
        keys, values = expand_bf16(kw[:, g]), expand_bf16(vw[:, g])
        header = Header.build(keys, values, prefill)
        for j in query_ids:
            p = int(positions[j])
            query = expand_bf16(q[j, 6*g:6*g+6])
            k, v = keys[:p+1], values[:p+1]
            ref = dense_reference_bounds(query, k, v) if (j, g) in audit else None
            reader = Group(header, query, k, v, prefill, ref)
            methods = {}
            for mode in MODES:
                result, _ = reader.run(mode)
                methods[mode] = result
            rows.append({
                "panel": name, "source": source, "cohort": cohort, "workload": meta["workload"],
                "prompt": meta["id"], "manifest_sha256": digest, "layer_sha256": hashes[filename],
                "layer": layer, "position": p, "kv_group": g, "context": context,
                "prefill": prefill, "blocks": reader.npages, "dense_bytes": (p + 1) * 128 * 4,
                "max_wide_exponent": int(reader.exponent.max()),
                "integer_decimal_candidates": reader.directed_candidates, "methods": methods,
            })
    return rows


def write_groups(args):
    jobs = panel(args)
    if not jobs:
        raise ValueError("empty evaluation panel")
    with args.output.open("wb") as out, gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as stream:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i, rows in enumerate(pool.map(replay, jobs, chunksize=1), 1):
                for row in rows:
                    stream.write((json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n").encode())
                if i % 20 == 0 or i == len(jobs):
                    print(f"{i}/{len(jobs)} streams", file=sys.stderr, flush=True)


def quantiles(x):
    x = np.asarray(x)
    if x.size == 0:
        return None
    return {p: float(np.percentile(x, f, method="inverted_cdf"))
            for p, f in (("p50", 50), ("p95", 95), ("max", 100))}


def summarize_rows(rows):
    dense = np.array([r["dense_bytes"] for r in rows])
    out = {
        "groups": len(rows), "directed_groups": sum(r["integer_decimal_candidates"] > 0 for r in rows),
        "directed_candidates": sum(r["integer_decimal_candidates"] for r in rows),
        "direct_score_comparisons": sum(6*b["remaining"] for r in rows for m in r["methods"].values()
                                        for b in m["ranks"]),
        "max_direct_score_abs": max((b["max_direct_abs"] for r in rows for m in r["methods"].values()
                                    for b in m["ranks"]), default=0.),
        "direct_order_disagreements": sum(b["direct_order_disagreements"] for r in rows
                                          for m in r["methods"].values() for b in m["ranks"]),
        "direct_threshold_disagreements": sum(b["direct_threshold_disagreements"] for r in rows
                                              for m in r["methods"].values() for b in m["ranks"]),
        "max_binary_exponent": max(r["max_wide_exponent"] for r in rows), "methods": {},
    }
    for mode in MODES:
        methods = [r["methods"][mode] for r in rows]
        fixed = [r["methods"]["fixed"] for r in rows]
        raw = np.array([m["ledger"]["raw_bf16_bytes"] for m in methods])
        bill = np.array([m["traffic_bytes"] for m in methods])
        raw_saved = [f["ledger"]["raw_bf16_bytes"] - b for f, b in zip(fixed, raw)]
        net_saved = [f["traffic_bytes"] - b for f, b in zip(fixed, bill)]
        first_change = []
        for row, method in zip(rows, methods):
            changes = [step["at"] for step in method["ranks"] if step.get("next_batch_replacements", 0)]
            if changes:
                first_change.append(min(changes) / row["blocks"])
        result = {
            "full_raw": sum(m["opened_prompt_rows"] == r["prefill"] for r,m in zip(rows,methods)),
            "net_traffic_below_dense": int((bill < dense).sum()),
            "precision_completions": sum("precision_completion" in m for m in methods),
            "raw_fraction": quantiles(raw / dense), "traffic_fraction": quantiles(bill / dense),
            "traffic_bytes_sum": int(bill.sum()), "raw_bytes_saved_vs_fixed": int(sum(raw_saved)),
            "traffic_bytes_saved_vs_fixed": int(sum(net_saved)), "state_bytes": quantiles([m["state_bytes"] for m in methods]),
            "smaller_raw_than_fixed": int(np.count_nonzero(np.array(raw_saved) > 0)),
            "larger_raw_than_fixed": int(np.count_nonzero(np.array(raw_saved) < 0)),
            "smaller_bill_than_fixed": int(np.count_nonzero(np.array(net_saved) > 0)),
            "max_issued_bound": max(m["max_bound"] for m in methods),
            "max_dense_error": max(m["max_dense_error"] for m in methods),
            "changed_winner_groups": sum(any(b.get("next_winner_changed") for b in m["ranks"]) for m in methods),
            "changed_batch_groups": sum(any(b.get("next_batch_replacements", 0) for b in m["ranks"]) for m in methods),
            "next_batch_replacements": sum(b.get("next_batch_replacements", 0) for m in methods for b in m["ranks"]),
            "first_changed_batch_fraction": quantiles(first_change),
        }
        if mode.startswith("tau"):
            valid = [(r, m["one_shot"]) for r,m in zip(rows,methods) if m["one_shot"] is not None]
            initial = [m for _,m in valid]
            if len(initial) < len(rows):
                result["pre_fallback_diagnostic_groups"] = len(initial)
            result.update(fallbacks=int(sum(m["bound"] > np.nextafter(.05, 0.) for m in initial)),
                          raw_mean_mask_disagreements=sum(m["raw_mean_mask_disagreements"] for m in initial),
                          pre_fallback_observed_passes=sum(m["error"] <= .05 for m in initial),
                          pre_fallback_error=quantiles([m["error"] for m in initial]),
                          pre_fallback_raw_fraction=quantiles([(m["opened_prompt_rows"] + r["position"] + 1 - r["prefill"]) /
                                                               (r["position"] + 1) for r,m in valid]))
        else:
            result["prefix_checks"] = {}
            for i in ("8", "16", "24", "29"):
                valid = [(m["prefix_checks"][i], d) for m, d in zip(methods, dense) if i in m["prefix_checks"]]
                paired = [(m["prefix_checks"][i]["error"], f["prefix_checks"][i]["error"])
                          for m, f in zip(methods, fixed) if i in m["prefix_checks"] and i in f["prefix_checks"]]
                diag = [x for x, _ in valid]
                result["prefix_checks"][i] = {
                    "raw_fraction": quantiles([x["raw_bf16_bytes"] / d for x, d in valid]),
                    "error": quantiles([x["error"] for x in diag]),
                    "observed_passes": sum(x["error"] <= .05 for x in diag),
                    "certificate_passes": sum(x["bound"] <= .05 for x in diag),
                    "smaller_error_than_fixed": sum(x < f for x, f in paired),
                    "larger_error_than_fixed": sum(x > f for x, f in paired),
                }
                if len(valid) < len(rows) or len(paired) < len(rows):
                    result["prefix_checks"][i].update(diagnostic_groups=len(valid),
                                                      fixed_comparison_groups=len(paired))
        out["methods"][mode] = result
    return out


def summarize(args):
    by = defaultdict(list)
    for path in args.files:
        with gzip.open(path, "rt") as f:
            for line in f:
                row = json.loads(line)
                by[row["panel"], row["context"], row["workload"]].append(row)
    all_rows = [r for group in by.values() for r in group]
    identities = {(r["panel"],r["source"],r["prompt"],r["layer"],r["position"],r["kv_group"]) for r in all_rows}
    if len(identities) != len(all_rows):
        raise ValueError("duplicate group identity")
    report = {"source": "RefineKV v1, Eq. 4, Appendix A.7.1 and section 7",
              "panels": {}, "strata": {}}
    for panel_name in sorted({k[0] for k in by}):
        report["panels"][panel_name] = summarize_rows([r for r in all_rows if r["panel"] == panel_name])
    for (panel_name, context, workload), group in sorted(by.items()):
        report["strata"][f"{panel_name}/{context}/{workload}"] = summarize_rows(group)
    output = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    run = sub.add_parser("replay")
    run.add_argument("--panel", choices=("ladder", "census16", "fresh"), required=True)
    for name in MANIFEST:
        run.add_argument("--" + name, type=Path)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    run.add_argument("--workers", type=int, default=2)
    run.add_argument("--limit-streams", type=int)
    summary = sub.add_parser("summarize")
    summary.add_argument("files", type=Path, nargs="+")
    summary.add_argument("--output", type=Path)
    args = parser.parse_args()
    (write_groups if args.action == "replay" else summarize)(args)


if __name__ == "__main__":
    main()
