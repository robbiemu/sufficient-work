#!/usr/bin/env python3
"""Replay a single causal calibration template per head and decode offset on the Qwen ladder."""

import argparse
import csv
import gzip
import io
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np
from kv_cert_intervals import (
    distance_upper,
    down,
    norm_bounds,
    scores,
    scores_shifted_exact,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_joint_unread import SCALE, WIDTH, mul, norm
from kv_joint_unread_anchor import HEADER, pack_weighted, try_anchor
from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_joint_unread import (
    MASS_LEDGER,
    MASS_SHA,
    case,
    digest,
    rank,
    source,
)
from replay_kv_refined_key_scan import (
    TARGET,
    Values,
    bf16_words,
    line_bytes,
    weight_certificate,
)
from replay_kv_region_index import phase_templates

TEMPLATE = "ruler-niah_multikey_1-seed-00"


@cache
def template(root, artifacts, layer):
    folder = root / TEMPLATE
    m = json.loads((folder / "prompt.json").read_text())
    if m["split"] != "calibration" or m["id"] != TEMPLATE:
        raise ValueError("template must be the designated original calibration prompt")
    hashes = prompt_layer_hashes(folder, m, source(artifacts, "original"))
    name = f"layer_{int(layer):02d}.npz"
    with verified_layer(folder / name, hashes) as z:
        return expand_bf16(z["q"]), z["query_positions"].copy(), hashes[name]


def width_lower(q, a, k):
    # Audit-only range lower bound for the sharp single-anchor range test.
    dx = q - a
    er = np.where(dx == 0.0, 0.0, up(np.maximum(dx - down(dx), up(dx) - dx)))
    rad = mul(mul(norm(er), SCALE), norm(k).max())
    lo, hi = scores(dx, k)
    return np.maximum(0.0, down(down(lo.max(axis=1) - rad) - up(hi.min(axis=1) + rad)))


def dense_fallback(q, k, v, cap, vm):
    lo, hi = scores(q, k)
    weights = shifted_weights((lo, hi), hi.max(axis=1))
    cert = weight_certificate(*weights, Values(v, vm, np.zeros(len(v)), *cap))
    retry = False
    if np.any(~np.isfinite(cert.upper)) or np.any(cert.upper > TARGET):
        retry = True
        lo, hi = scores_shifted_exact(q, k)
        weights = shifted_weights((lo, hi), np.zeros(len(q)))
        cert = weight_certificate(*weights, Values(v, vm, np.zeros(len(v)), *cap))
        if np.any(cert.upper > TARGET):
            raise ArithmeticError("dense retry failed")
    return cert, retry


def trial(task):
    stream, example, args = task
    cohort, work, prompt, layer, group = stream
    ctx = int(example["context"])
    root = "ladder" if ctx != 16384 else cohort
    store = args.ladder if root == "ladder" else args.original if root == "original" else args.follow_up
    folder = store / prompt
    local = json.loads((folder / "prompt.json").read_text())
    if local["id"] != prompt or local["split"] != "evaluation":
        raise ValueError("held-out prefix misidentified")
    hashes = prompt_layer_hashes(folder, local, source(args.artifacts, root))
    filename = f"layer_{int(layer):02d}.npz"
    with verified_layer(folder / filename, hashes) as z:
        qw, kw, vw, ps = (z[name] for name in ("q", "k", "v", "query_positions"))
    if (
        ps.tolist() != local["query_positions"]
        or ps.tolist() != list(range(int(ps[0]), int(ps[0]) + 4))
        or qw.shape != (4, 12, WIDTH)
        or kw.shape != (local["length"], 2, WIDTH)
        or kw.shape != vw.shape
        or any(a.dtype != np.uint16 for a in (qw, kw, vw))
    ):
        raise ValueError("invalid causal BF16 stream")
    g = int(group)
    n0 = int(ps[0])
    hs = slice(6 * g, 6 * (g + 1))
    base, pos, calhash = template(args.original, args.artifacts, int(layer))
    absolute = base[:, hs]
    anchors = {
        "absolute": absolute.copy(),
        "rephased": phase_templates(absolute.transpose(1, 0, 2), pos, n0).transpose(1, 0, 2),
    }
    kw, vw = (np.ascontiguousarray(y[:, g]) for y in (kw, vw))
    k, v = (expand_bf16(y) for y in (kw, vw))
    caps = norm_bounds(v)
    # Both 24-anchor banks, all their prefix columns and the full evaluation
    # split are fixed before inspecting ANY of the four actual queries.
    banks = {name: bf16_words(a).astype("<u2").tobytes() for name, a in anchors.items()}
    all_a = np.vstack(tuple(anchors.values()))
    states = pack_weighted(all_a, k[:n0], v[:n0])
    block = 24 * HEADER.itemsize
    slot_bytes = 6 * HEADER.itemsize
    stride = line_bytes(slot_bytes, 128)
    headers = {}
    for kind, table in (("absolute", states[:block]), ("rephased", states[block:])):
        headers[kind] = b"".join(
            table[t : t + slot_bytes] + bytes(stride - slot_bytes) for t in range(0, len(table), slot_bytes)
        )
    results = []
    for offset, n in enumerate(ps):
        n = int(n)
        q = expand_bf16(qw[offset, hs])
        # New historical rows are paid for, and the final row is the local pair.
        kt, vt = (expand_bf16(y[n0 : n + 1]) for y in (kw, vw))
        norm_bytes = np.asarray([x[: n + 1].max() for x in caps], dtype="<f8").tobytes()
        cap = tuple(np.frombuffer(norm_bytes, "<f8"))
        candidates = {}
        for kind in anchors:
            a = expand_bf16(
                np.frombuffer(banks[kind], "<u2", count=6 * WIDTH, offset=offset * 6 * WIDTH * 2).reshape(
                    6, WIDTH
                )
            )
            state = np.frombuffer(headers[kind], HEADER, count=6, offset=offset * stride)
            result = try_anchor(q, a, state, kt, vt, cap)
            candidates[kind] = (a, result)
        independent = None
        if args.audit and any(result is not None for _, result in candidates.values()):
            independent = dense_reference_bounds(q, k[: n + 1], v[: n + 1])
        dense = None
        retry = False
        if any(result is None for _, result in candidates.values()) or args.audit:
            # A miss fetches every prefill row once; the already-fetched
            # offset historical rows and local pair are reused.
            ks = np.vstack((expand_bf16(kw[:n0]), kt))
            vs = np.vstack((expand_bf16(vw[:n0]), vt))
            dense, retry = dense_fallback(q, ks, vs, cap, caps[1][: n + 1])
        output = {}
        for kind, (a, res) in candidates.items():
            hit = res is not None
            tail = offset * WIDTH * 4
            summary = 6 * HEADER.itemsize
            directions = 6 * WIDTH * 2
            streams = [directions, summary, len(norm_bytes)]
            prefix = 0 if hit else n0 * WIDTH * 4
            # If a binary64 common-shift scan is unusable, exact shifted
            # dots reread K once; decoded fallback values are still resident.
            extra = n * WIDTH * 2 if (not hit and retry) else 0
            raw = prefix + tail + extra
            if hit:
                x, upper, radius, sd = res
                actual = reference_error_bounds(x, independent)[1] if independent is not None else None
                if actual is not None and np.any(actual > upper):
                    raise ArithmeticError(f"exact dense check rejected {stream}/{offset}/{kind}")
                if dense is not None and np.any(
                    distance_upper(x, dense.output) / cap[0] > upper + dense.upper + 1e-12
                ):
                    raise ArithmeticError("independent binary64 disagrees")
                wl = width_lower(q, a, k[: n + 1])
            else:
                upper = dense.upper
                actual = radius = sd = wl = None
            output[kind] = dict(
                hit=hit,
                bit_exact_heads=np.all(q == a, axis=1).tolist(),
                max_query_distance=float(norm(q - a).max()),
                upper=upper.tolist(),
                exact_dot_upper=None if actual is None else actual.tolist(),
                residual_score_radius=None if radius is None else radius.tolist(),
                residual_score_sd_upper=None if sd is None else sd.tolist(),
                true_range_lower=None if wl is None else wl.tolist(),
                # .100084 strictly exceeds log(21/19); ignore numerically marginal ties.
                sharp_width_only_excluded=bool(wl is not None and np.max(wl) > 0.100084),
                norm_bytes=len(norm_bytes),
                anchor_bank_bytes=directions,
                header_bytes=summary,
                tail_bytes=tail,
                prefill_raw_bytes=prefix,
                retry_extra_key_bytes=extra,
                backing_bytes=sum(streams) + raw,
                cold64=sum(line_bytes(b, 64) for b in streams) + raw,
                cold128=sum(line_bytes(b, 128) for b in streams) + raw,
            )
        results.append(
            dict(
                cohort=cohort,
                workload=work,
                prompt=prompt,
                layer=str(layer),
                position=str(n),
                group=str(group),
                context=ctx,
                offset=offset,
                prefill_length=n0,
                layer_sha256=hashes[filename],
                template_layer_sha256=calhash,
                compressed_summary_sha256={name: digest_buffer(bytes_) for name, bytes_ in headers.items()},
                dense_historical_bytes=n * WIDTH * 4,
                methods=output,
            )
        )
    return results


def digest_buffer(data):
    from hashlib import sha256

    return sha256(data).hexdigest()


def stats(rows, kind):
    vals = [r["methods"][kind] for r in rows]
    hits = [(r, s) for r, s in zip(rows, vals, strict=True) if s["hit"]]
    return dict(
        groups=len(rows),
        hits=len(hits),
        offset_hits=[sum(r["offset"] == i for r, s in hits) for i in range(4)],
        exact_vertex_groups=sum(all(s["bit_exact_heads"]) for r, s in hits),
        hits_excluded_by_same_anchor_true_range=sum(s["sharp_width_only_excluded"] for r, s in hits),
        direct_audits=sum(s["exact_dot_upper"] is not None for r, s in hits),
        largest_direct_error=max(
            (max(s["exact_dot_upper"]) for r, s in hits if s["exact_dot_upper"] is not None), default=None
        ),
        p95_backing=rank(
            [s["backing_bytes"] / r["dense_historical_bytes"] for r, s in zip(rows, vals, strict=True)]
        ),
        p95_cold128=rank(
            [s["cold128"] / r["dense_historical_bytes"] for r, s in zip(rows, vals, strict=True)]
        ),
        max_served_cold128=max((s["cold128"] / r["dense_historical_bytes"] for r, s in hits), default=None),
        any_extra_key_retry=any(s["retry_extra_key_bytes"] for s in vals),
    )


def run(args):
    if args.ledger_input:
        with gzip.open(args.ledger_input, "rt") as f:
            rows = [json.loads(line) for line in f]
        if len({case(r) for r in rows}) != len(rows):
            raise ValueError("duplicate input group")
        return publish(args, rows)
    if None in (args.ladder, args.original, args.follow_up):
        raise ValueError("raw replay requires all three capture locations")
    if digest(args.artifacts / MASS_LEDGER) != MASS_SHA:
        raise ValueError("comparison panel changed")
    with gzip.open(args.artifacts / MASS_LEDGER, "rt") as f:
        sample = [json.loads(l) for l in f]
    streams = {}
    for row in sample:
        c, w, p, l, _, g = case(row)
        streams[c, w, p, l, g] = row
    if args.layer is not None:
        streams = {k: v for k, v in streams.items() if int(k[3]) in args.layer}
    if args.limit is not None:
        streams = dict(sorted(streams.items())[: args.limit])
    tasks = [(k, row, args) for k, row in sorted(streams.items())]
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for group in pool.map(trial, tasks):
            records.extend(group)
            if len(records) % 64 == 0:
                print(f"{len(records)}/{4 * len(tasks)} query groups", flush=True)
    records.sort(key=case)
    if len(records) != 4 * len(tasks) or len({case(r) for r in records}) != len(records):
        raise ValueError("unexpected context/query coverage")
    publish(args, records)


def publish(args, records):
    old_path = args.artifacts / "kv_decoder_query_lattice_refinement_groups_16k.csv.gz"
    if digest(old_path) != "156d8a729ee2f1829899454b773446491a0b86cbaeb94a4d36959fb9e1995165":
        raise ValueError("published 16K vertex/refinement decisions changed")
    with gzip.open(old_path, "rt") as f:
        old = {
            case(r): ("exact" if r["primary_hit"] == "1" else "off_grid")
            for r in csv.DictReader(f)
            if r["primary_hit"] == "1" or r["new_hit"] == "1"
        }
    if len(old) != 32:
        raise ValueError("archived six-head hits differ")
    template_ids = source(args.artifacts, "original")[TEMPLATE]["query_token_ids"]
    for row in records:
        # Retrospective lexical control; current and future evaluation tokens
        # never enter the bank, publisher, selector or acceptance condition.
        cohort = row["cohort"] if row["context"] == 16384 else "ladder"
        tokens = source(args.artifacts, cohort)[row["prompt"]]["query_token_ids"]
        row["same_template_token"] = tokens[row["offset"]] == template_ids[row["offset"]]
        # A post-hoc causal dispatch control. At replay the token ID is
        # available at the decoder input; charge a separate 4-byte ID field
        # on every layer-zero call, including a token mismatch.
        idx_bytes = 4 if row["layer"] == "0" else 0
        attempt = bool(idx_bytes and row["same_template_token"])
        raw = row["methods"]["rephased"]
        direct = row["dense_historical_bytes"] + raw["retry_extra_key_bytes"]
        row["retrospective_dispatch"] = dict(
            attempted=attempt,
            hit=attempt and raw["hit"],
            id_lookup_bytes=idx_bytes,
            backing_bytes=idx_bytes + (raw["backing_bytes"] if attempt else direct),
            cold128=line_bytes(idx_bytes, 128) + (raw["cold128"] if attempt else direct),
        )

        row["archived_16k"] = old.get(case(row), "miss") if row["context"] == 16384 else None
    matched = [r for r in records if r["context"] == 16384]
    compare = {
        kind: {
            tag: {
                "groups": sum(r["archived_16k"] == tag for r in matched),
                "current_hits": sum(r["archived_16k"] == tag and r["methods"][kind]["hit"] for r in matched),
            }
            for tag in ("exact", "off_grid", "miss")
        }
        for kind in ("absolute", "rephased")
    }
    with args.output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf8") as f:
            for row in records:
                f.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
    grouped = defaultdict(list)
    for r in records:
        grouped[r["context"], r["workload"]].append(r)
    panels = {}
    for (ctx, w), rr in sorted(grouped.items()):
        panels[f"{ctx}/{w}"] = {kind: stats(rr, kind) for kind in ("absolute", "rephased")}
        panels[f"{ctx}/{w}"]["layer0"] = (
            {kind: stats([r for r in rr if r["layer"] == "0"], kind) for kind in ("absolute", "rephased")}
            if any(r["layer"] == "0" for r in rr)
            else {}
        )
    dispatch = {}
    for label, rr in [("pooled", records)] + [
        (f"{ctx}/{work}", rr) for (ctx, work), rr in sorted(grouped.items())
    ]:
        stats_here = {
            k: [r["retrospective_dispatch"][k] / r["dense_historical_bytes"] for r in rr]
            for k in ("backing_bytes", "cold128")
        }
        dispatch[label] = {
            "attempts": sum(r["retrospective_dispatch"]["attempted"] for r in rr),
            "hits": sum(r["retrospective_dispatch"]["hit"] for r in rr),
            **{
                k: {"mean": sum(v) / len(v), "p95": rank(v), "p99": rank(v, 0.99)}
                for k, v in stats_here.items()
            },
        }
    hits = [r for r in records if r["methods"]["rephased"]["hit"]]
    best = min(
        hits, key=lambda r: r["methods"]["rephased"]["cold128"] / r["dense_historical_bytes"], default=None
    )
    out = dict(
        groups=len(records),
        panels=panels,
        matched_archived_16k=compare,
        template_token_ids=template_ids,
        retrospective_dispatch=dispatch,
        retrospective_layer0_token_match={
            f"{ctx}/{w}": {
                "groups": sum(r["layer"] == "0" for r in rr),
                "matched": sum(r["layer"] == "0" and r["same_template_token"] for r in rr),
                "matched_and_served": sum(
                    r["layer"] == "0" and r["same_template_token"] and r["methods"]["rephased"]["hit"]
                    for r in rr
                ),
                "nonmatching_served": sum(
                    r["layer"] == "0" and not r["same_template_token"] and r["methods"]["rephased"]["hit"]
                    for r in rr
                ),
            }
            for (ctx, w), rr in sorted(grouped.items())
        },
        pooled={kind: stats(records, kind) for kind in ("absolute", "rephased")},
        best_rephased=best,
        groups_sha256=digest(args.output),
        template=TEMPLATE,
        one_anchor_header_bytes=HEADER.itemsize,
        anchors_per_policy=24,
        stored_bf16_directions_bytes=24 * 2 * WIDTH,
        packed_snapshots_bytes=24 * HEADER.itemsize,
        aligned_slot_storage_128=4 * line_bytes(6 * HEADER.itemsize, 128),
        working_moment_endpoint_bytes=24 * 4 * WIDTH * 2 * 8,
        hit_layers=sorted({int(r["layer"]) for r in hits}),
    )
    args.summary.write_text(json.dumps(out, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "follow-up", "ladder", "output", "summary"):
        p.add_argument("--" + name, type=Path, required=name in ("output", "summary"))
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument(
        "--ledger-input", type=Path, help="rebuild public summaries and joins from an existing group ledger"
    )
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--layer", type=int, action="append")
    p.add_argument("--limit", type=int)
    p.add_argument("--audit", action="store_true")
    run(p.parse_args())
