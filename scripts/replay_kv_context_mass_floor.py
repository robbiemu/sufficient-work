#!/usr/bin/env python3
"""Context-scaled oracle control for dropped mass and actual attention-output error."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import io
import json
from pathlib import Path

import numpy as np

from analyze_kv_lattice_frontier import IDENTITY, identity
from kv_cert_intervals import distance_upper, down, norm_bounds, positive_sum_bounds, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_capped_staging import ARTIFACTS, cases, fixed_rows
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_key_uncertainty import mass_headroom
from replay_kv_refined_key_scan import TARGET, Values, weight_certificate


def diagnostic(query, keys, values, audit):
    interval = scores(query, keys)
    lo, hi = shifted_weights(interval, interval[1].max(axis=1))
    table = {str(block): mass_headroom((lo, hi), block) for block in (1, 32, 128)}

    n, heads = len(keys) - 1, len(query)
    starts = np.arange(0, n, 128)
    counts = np.diff(np.r_[starts, n])
    upper = positive_sum_bounds(hi)[1]
    lower_mass = np.maximum(0., np.nextafter(np.add.reduceat(lo[:, :-1], starts, axis=1) * (1 - 2**-36), -np.inf))
    order = np.argsort(-(lower_mass / upper[:, None] / counts).max(axis=0), kind="stable")
    # Shifted attention is invariant to a common shift. Work from binary64 dot products
    # and exponentials here, independently of the mass interval panel.
    logits = query @ keys.T / np.sqrt(128.)
    logits -= logits.max(axis=1, keepdims=True)
    point = np.exp(logits)
    history, local = point[:, :n], point[:, n]
    mass = np.add.reduceat(history, starts, axis=1)
    historical = values[:n]
    local_value = values[n]
    numerator = np.empty((len(starts), heads, 128))
    for page, (start, count) in enumerate(zip(starts, counts, strict=True)):
        right = start + count
        numerator[page] = history[:, start:right] @ historical[start:right]
    running_mass = local[:, None] + np.c_[np.zeros(heads), mass[:, order].cumsum(axis=1)]
    running_num = local[None, :, None] * local_value[None, None, :] + np.concatenate(
        (np.zeros((1, heads, 128)), numerator[order].cumsum(axis=0)), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        restricted = running_num / running_mass.T[:, :, None]
    truth = independent_dense(query, keys, values)
    value_norm = float(np.linalg.norm(values, axis=1).max())
    if value_norm == 0.:
        error = np.zeros((len(restricted), heads))
    else:
        error = np.linalg.norm(restricted - truth[None, :, :], axis=-1) / value_norm
    passed = np.all(np.isfinite(error) & (error <= .05), axis=1)
    if not passed.any():
        raise ArithmeticError("the complete chronological oracle should match dense")
    candidate = int(np.flatnonzero(passed)[0])
    caps = norm_bounds(values)
    cap_lo, cap_hi = (float(a.max()) for a in caps)
    all_values = Values(values, caps[1], np.zeros(len(values)), cap_lo, cap_hi)
    dense_cert = weight_certificate(lo, hi, all_values)
    for count in range(candidate, len(restricted)):
        opened = np.zeros(len(starts), dtype=bool)
        opened[order[:count]] = True
        rows = np.r_[np.repeat(opened, counts), True]
        sub = tuple(a[:, rows] for a in interval)
        mw = shifted_weights(sub, sub[1].max(axis=1))
        v = Values(values[rows], caps[1][rows], np.zeros(np.count_nonzero(rows)), cap_lo, cap_hi)
        selected = weight_certificate(*mw, v)
        difference = (up(distance_upper(selected.output, dense_cert.output) / cap_lo)
                      if cap_lo else np.zeros(heads))
        certified = up(up(dense_cert.upper + selected.upper) + difference)
        if np.all(certified <= TARGET):
            break
    else:
        raise ArithmeticError("directed output oracle could not reproduce dense attention")
    omitted = np.maximum(0., down(positive_sum_bounds(lo[:, ~rows])[0] / upper))
    direct = None
    if audit:
        ref = dense_reference_bounds(query, keys, values)
        direct = reference_error_bounds(selected.output, ref)[1]
        if np.any(direct > certified):
            raise ArithmeticError("directed dense reference rejected a retained output bound")
        direct = direct.tolist()
    table["128_same_order_output_diagnostic"] = {
        "output_share": int(counts[order[:count]].sum()) / n,
        "certified_output_upper": certified.tolist(),
        "max_omitted_mass_lower": float(omitted.max()),
        "directed_output_upper": direct,
        "shares_over_2p5pct_on_same_output": int(np.count_nonzero(omitted > up(.025))),
        "local_max_observed_mass": float((local / running_mass[:, -1]).max()),
    }
    return table


def replay(job):
    source, rows, audited, args = job
    root, prompt, layer, group = source
    store = args.traces if root == "original" else args.follow_up if root == "follow-up" else args.ladder
    pinned = cases(args.artifacts, root)
    path = store / prompt
    meta = json.loads((path / "prompt.json").read_text())
    if meta["id"] != prompt:
        raise ValueError("wrong named prompt directory")
    layer_path = path / f"layer_{int(layer):02d}.npz"
    hashes = prompt_layer_hashes(path, meta, pinned)
    with verified_layer(layer_path, hashes) as layer_data:
        q, k, v, positions = (layer_data[x] for x in ("q", "k", "v", "query_positions"))
    if (meta["query_positions"] != positions.tolist() or k.shape != v.shape
            or k.shape != (meta["length"], 2, 128) or q.shape != (4, 12, 128)
            or any(x.dtype != np.uint16 for x in (q, k, v))):
        raise ValueError("malformed pinned capture")
    g = int(group)
    keys, values = (expand_bf16(words[:, g]) for words in (k, v))
    output = []
    for key in rows:
        n = int(key[4])
        query = expand_bf16(q[positions.tolist().index(n), 6*g:6*(g+1)])
        stats = diagnostic(query, keys[:n+1], values[:n+1], key in audited)
        output.append({**dict(zip(IDENTITY, key, strict=True)), "source_layer_sha256": hashes[layer_path.name],
                       "context": meta.get("nominal_context_length", 16384), "metrics": stats})
    return output


def quantile(values, q):
    order = sorted(values)
    return float(order[max(0, int(np.ceil(q * len(order))) - 1)])


def summary(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["context"], row["workload"])].append(row["metrics"])
    out = {}
    for (context, work), data in sorted(groups.items()):
        mass = {
            mode: {"p95_floor": quantile([r[mode]["lower_share"] for r in data], .95),
                   "p95_shared_oracle": quantile([r[mode]["oracle_share"] for r in data], .95)}
            for mode in ("1", "32", "128")
        }
        output = [r["128_same_order_output_diagnostic"] for r in data]
        out[f"{context}/{work}"] = {"groups": len(data), "mass": mass,
            "p95_output_diagnostic": quantile([r["output_share"] for r in output], .95),
            "output_diagnostic_mass_exceptions": sum(bool(r["shares_over_2p5pct_on_same_output"]) for r in output),
            "p95_local_largest_head_mass": quantile([r["local_max_observed_mass"] for r in output], .95),
            "directed_output_audits": sum(r["directed_output_upper"] is not None for r in output),
            "largest_directed_output_error": max(
                (max(r["directed_output_upper"]) for r in output if r["directed_output_upper"] is not None), default=None),
        }
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--ladder", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    args.scope = "ladder"
    jobs, audited = fixed_rows(args)
    streams = defaultdict(list)
    for key, (root, _, _) in sorted(jobs.items()):
        streams[(root, key[2], key[3], key[5])].append(key)
    tasks = [(stream, rows, audited & set(rows), args) for stream, rows in sorted(streams.items())]
    result = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, batch in enumerate(pool.map(replay, tasks)):
            result.extend(batch)
            if i % 32 == 0 or i + 1 == len(tasks):
                print(f"{len(result)}/{len(jobs)} mass and output oracle groups", flush=True)
    if {identity(row) for row in result} != jobs.keys() or len(result) != len(jobs):
        raise ArithmeticError("oracle result identities differ from the current panel")
    with args.output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as f:
            for row in result:
                f.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
    info = {"groups": len(result), "panels": summary(result)}
    args.summary.write_text(json.dumps(info, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
