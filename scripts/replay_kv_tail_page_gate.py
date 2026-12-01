#!/usr/bin/env python3
"""Replay bounded value-page gates from append-only keys and values in pinned captures."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
from hashlib import sha256
import io
import json
from math import ceil
from pathlib import Path

import numpy as np

from analyze_kv_lattice_frontier import identity, read_groups
from kv_cert_intervals import norm_bounds, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_neighborhood import refit_scale
from kv_e8_short import ShortCodec
from kv_tail_page_gate import INDEX, MEAN, SUMMARY_STATE, charge, execute, seal_key_means
from kv_trace_provenance import cohort_manifest
from replay_kv_channel_bins import ChannelBins, bin_endpoints
from replay_kv_channel_rank_suffix import RankedKeys, base_lengths
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_e8_neighborhood import read_trace
from replay_kv_page_lookahead import (
    ARTIFACTS,
    BUFFER,
    CHOICES,
    GLOBAL,
    HEADS,
    PAGE,
    SHORT_BYTES,
    STATE,
    TILE,
    WIDTH,
    WORK,
    cold_block_extra,
    execute as prefix_execute,
    line_bytes,
    pack_headers,
    read_choices,
    traffic,
)
from replay_kv_page_value_residuals import IDENTITY, page_contributions, raw_pages, seal
from replay_kv_selective_mixed_rank import mixed_keys
from replay_kv_shared_page_search import bytes_read, replay_choice


OLD = "kv_decoder_page_lookahead_groups_16k.jsonl"
FRONT = "kv_lattice_target_groups_16k.csv.gz"
MIXED = "kv_decoder_mixed_rank_suffix_groups_16k.jsonl.gz"
MINIMA = "kv_decoder_e8_neighborhood_groups_16k.jsonl.gz"
SOURCES = (
    MINIMA,
    OLD,
    FRONT,
    MIXED,
    GLOBAL,
    CHOICES,
    "kv_decoder_trace_manifest_16k.json",
    "kv_decoder_trace_manifest_16k_follow_up.json",
)
# The extra panel spans both cohorts/workloads, two other evaluation prompts,
# four layers outside the old 0/13/27 panel, both groups, and both endpoint queries.
EXTRA_LAYERS = (4, 9, 18, 24)
DIAGNOSTIC = (
    ("base", "prefix", 4, False),
    ("base", "current", 4, False),
    ("base", "tail", 1, False),
    ("base", "tail", 4, False),
    ("base", "jensen", 4, False),
    ("base", "exact", 4, False),
    ("base", "tail", 4, True),
    ("base", "tail", 16, True),
    ("scale", "tail", 4, False),
    ("scale", "tail", 4, True),
    ("scale", "tail", 16, True),
)
CONTEXT = "kv_decoder_context_ladder_manifest.json"
WIDER = (DIAGNOSTIC[0], DIAGNOSTIC[3], DIAGNOSTIC[6], DIAGNOSTIC[8], DIAGNOSTIC[10])


def digest(x):
    return sha256(x.tobytes(order="C")).hexdigest()


def jobs(artifacts, roots, panel):
    old = {identity(r): r for r in map(json.loads, (artifacts / OLD).read_text().splitlines())}
    full = read_groups(artifacts / GLOBAL)
    frontier = read_groups(artifacts / FRONT)
    prices = read_groups(artifacts / MIXED)
    if len(full) != 7168 or full.keys() != frontier.keys() or full.keys() != prices.keys():
        raise ValueError("pinned global and pricing panels differ")
    near = {k for k, row in frontier.items() if row["uncovered_48"] == "1"}
    wider, manifests = set(), {c: cohort_manifest(artifacts, c) for c in roots}
    for key in full:
        cohort, _, pid, layer, position, _ = key
        meta = manifests[cohort][pid]
        if (
            meta["split"] == "evaluation"
            and meta["split_index"] in (1, 2)
            and int(layer) in EXTRA_LAYERS
            and int(position) in (meta["query_positions"][0], meta["query_positions"][-1])
        ):
            wider.add(key)
    if len(old) != 48 or len(near) != 35 or len(wider) != 128 or old.keys() & (near | wider):
        raise ValueError("frozen, missed or wider panel identity rule changed")
    rows = defaultdict(list)
    selected = {
        "primary": old.keys() | near,
        "wider": wider,
        "all": old.keys() | near | wider,
        "pressure": near | {k for k in wider if k[3] == "9"},
    }[panel]
    for key in sorted(selected):
        if full[key]["dense_bytes"] != 512 * int(key[4]):
            raise ValueError("historical dense denominator differs")
        cohort, work, pid, layer, n, group = key
        controls = full[key]
        prices_k = prices[key]
        if (
            prices_k["ordinary_key_bytes"] != controls["key_bytes"]
            or prices_k["ordinary_key_128_bytes"] != controls["padded_key_bytes"]
        ):
            raise ValueError("ordinary exact key costs disagree")
        rows[cohort, work, pid, layer, group].append(
            (key, key in old, key in near, key in wider, old.get(key), controls, prices_k)
        )
    return [(stream, data, roots[stream[0]], artifacts) for stream, data in sorted(rows.items())]


def context_jobs(root, artifacts):
    meta = json.loads((artifacts / CONTEXT).read_text())["prompts"]
    streams = []
    for r in meta:
        if r["split"] != "evaluation" or r["split_index"] != 0:
            continue
        for layer in (0, 13, 27):
            for g in range(2):
                stream = (r["cohort"], r["workload"], r["id"], str(layer), str(g))
                rows = []
                for pos in (r["query_positions"][0], r["query_positions"][-1]):
                    key = (*stream[:4], str(pos), str(g))
                    rows.append((key, False, False, False, None, None, None))
                streams.append((stream, rows, root, artifacts))
    if len(streams) != 48:
        raise ValueError("the context ladder must cover 8 prompts x 3 layers x 2 KV groups")
    return streams


def decode_keys(words, stop):
    """Physically pack and unpack every queried sealed record in the mixed-radix format."""
    count = stop // PAGE
    packed = mixed_keys(words[: count * PAGE])
    records = words[: count * PAGE].reshape(count, PAGE, WIDTH)
    restored = np.empty_like(records)
    valid = np.flatnonzero(~packed.raw_tag)
    restored[packed.raw_tag] = packed.raw_exceptions
    if len(valid):
        lower, upper = bin_endpoints(*packed.fields.fields(slice(len(valid))), 8)
        for i, j in enumerate(valid):
            restored[j] = packed.suffix.read(j, lower[i], upper[i])
    if not np.array_equal(restored, records):
        raise ArithmeticError("mixed-radix key round trip failed")
    decoded = words[: stop + 1].copy()
    decoded[: count * PAGE] = restored.reshape(-1, WIDTH)
    return expand_bf16(decoded), packed


def key_prices(packed, n):
    count = n // PAGE
    comp = int((~packed.raw_tag[:count]).sum())
    base = base_lengths(n, count, comp, 8)
    bill = sum(base) + sum(packed.suffix.storage_cost(count))
    padded = sum(line_bytes(x, 128) for x in base) + sum(
        packed.suffix.storage_cost(count, line=128, pad_records=True)
    )
    return bill, padded


def verify_price(packed, n, prices):
    bill, padded = key_prices(packed, n)
    if (bill, padded) != (prices["mixed_key_bytes"], prices["mixed_key_128_bytes"]):
        raise ArithmeticError("physical mixed-radix payload or 128-byte page padding differs from the archive")
    return bill, padded


def certificate(result, reference):
    out, upper, numeric, residual = result
    direct = reference_error_bounds(out, reference)[1]
    if (
        upper.shape != (HEADS,)
        or not np.all((up(numeric + residual) == upper) | ((numeric == 0.0) & (residual == 0.0) & (upper == 0.0)))
        or not np.all((0.0 <= direct) & (direct <= upper) & (upper <= 0.05))
    ):
        raise ArithmeticError("returned head does not enclose the independent BF16 dense reference")
    return {
        "output_sha256": digest(out.astype("<f8", copy=False)),
        "upper": upper.tolist(),
        "numeric_upper": numeric.tolist(),
        "residual_upper": residual.tolist(),
        "dense_directed_upper": direct.tolist(),
    }


def run_stream(task):
    args, library, pressure = task
    (cohort, work, pid, layer, group), rows, root, artifacts = args
    ladder = rows[0][-1] is None
    if ladder:
        manifest = {r["id"]: r for r in json.loads((artifacts / CONTEXT).read_text())["prompts"]}
        local = json.loads((root / pid / "prompt.json").read_text())
        if any(
            local[k] != v
            for k, v in manifest[pid].items()
            if k not in ("layers_sha256", "layer_capture_seconds", "mlx_peak_active_bytes")
        ):
            raise ValueError("context ladder prompt metadata differs from its manifest")
    else:
        manifest = cohort_manifest(artifacts, cohort)
    if manifest[pid]["workload"] != work or manifest[pid]["split"] != "evaluation":
        raise ValueError("selected prompt is outside the held-out workload")
    (values, positions, qs, word_rows), file_sha = read_trace(
        root, manifest[pid], int(layer), manifest, attention=True
    )
    g = int(group)
    maximum = max(int(item[0][4]) for item in rows)
    source_words = np.ascontiguousarray(word_rows[: maximum + 1, g])
    keys, mixed = decode_keys(source_words, maximum)
    raw = np.ascontiguousarray(values[: maximum + 1, g])
    source = expand_bf16(raw)
    if ladder:
        prefix = source_words[: maximum // PAGE * PAGE]
        ordinary, valid_bounds = RankedKeys.encode(prefix, ChannelBins.encode(prefix, 8))
        ordinary.verify_words(prefix, valid_bounds)
    length = maximum // PAGE * PAGE
    means = seal_key_means(keys[:length])
    codec = ShortCodec(library)
    choice = read_choices(artifacts / CHOICES)["e8"]
    prepared = codec.transform(source[:length])
    base_payload = codec.encode_prepared(prepared, choice)
    payloads = {"base": base_payload, "scale": refit_scale(codec, prepared, base_payload, choice)}
    if any(p.shape != (length, SHORT_BYTES) or p.dtype != np.uint8 for p in payloads.values()):
        raise ValueError("wrong physical E8 payload shape")
    sealed_headers = {name: seal(source[:length], codec.decode(p, choice)) for name, p in payloads.items()}
    headers = {name: pack_headers(h) for name, h in sealed_headers.items()}
    results = []
    for key, frozen, near, wider, old, ctrl, prices in rows:
        n = int(key[4])
        query = expand_bf16(qs[positions.tolist().index(n), 6 * g : 6 * (g + 1)])
        cap = tuple(float(x.max()) for x in norm_bounds(source[: n + 1]))
        reference = dense_reference_bounds(query, keys[: n + 1], source[: n + 1])
        if ladder:
            key_price = key_prices(mixed, n)
            ordinary_price = key_prices(ordinary, n)
            prices = {"ordinary_key_bytes": ordinary_price[0], "ordinary_key_128_bytes": ordinary_price[1]}
            global_header = sealed_headers["base"].prefix(n)
            score = scores(query, keys[: n + 1])
            lo, hi = shifted_weights(score, score[1].max(axis=1))
            charges = page_contributions(lo, hi, global_header, cap[0])
            mask, _ = raw_pages(charges)
            out, residual, arith, upper, raw_bytes = replay_choice(
                lo,
                hi,
                global_header,
                *cap,
                mask,
                raw[: n + 1],
                lambda x: codec.decode(base_payload[x], choice),
                charges,
            )
            global_proof = certificate((out, upper, arith, residual), reference)
            cost = bytes_read(n, int(mask.sum()), *ordinary_price)
            if raw_bytes != cost["raw_bytes"]:
                raise ArithmeticError("ladder global raw bytes differ")
            ctrl = {
                "retention_floor": None,
                "methods": {"e8/spectral": {**cost, "key_passes": 1, "raw_pages": int(mask.sum())}},
            }
        else:
            key_price = verify_price(mixed, n, prices)
        global_old = ctrl["methods"]["e8/spectral"]
        if global_old["key_passes"] != 1:
            raise ValueError("global control required a retry")
        row = {
            **dict(zip(IDENTITY, key, strict=True)),
            "frozen": frozen,
            "near": near,
            "wider": wider,
            "source_layer_sha256": file_sha,
            "mixed_sealed_key_words_sha256": digest(source_words[: n // PAGE * PAGE]),
            "closed_key_pages": n // PAGE,
            "tail_rows": n % PAGE,
            "dense_bytes": 512 * n,
            "ordinary_key_bytes": prices["ordinary_key_bytes"],
            "ordinary_key_128_bytes": prices["ordinary_key_128_bytes"],
            "mixed_key_bytes": key_price[0],
            "mixed_key_128_bytes": key_price[1],
            "global_greedy_ordinary_bytes": global_old["backing_bytes"],
            "global_greedy_ordinary_aligned": global_old["aligned_backing_bytes"],
            "global_greedy_raw_pages": global_old["raw_pages"],
            "retention_floor": ctrl["retention_floor"],
            "methods": {},
            "payload_sha256": {name: digest(p[: n // PAGE * PAGE]) for name, p in payloads.items()},
            "value_header_sha256": {name: digest(h[: n // PAGE]) for name, h in headers.items()},
            "key_synopsis_sha256": digest(means[: n // PAGE]),
        }

        if ladder:
            row.update(context_size=manifest[pid]["nominal_context_length"], global_proof=global_proof)

        def read_k(a, b):
            if not 0 <= a < b <= n + 1 or b - a > PAGE:
                raise ValueError("key read exceeded a page or the visible prefix")
            boundary = n // PAGE * PAGE
            if a >= boundary:
                return expand_bf16(source_words[a:b])
            if b > boundary:
                raise ValueError("key block crossed from packed records to an unsealed extent")
            return keys[a:b]

        def read_mean(j):
            if not 0 <= j < n // PAGE:
                raise ValueError("attempted to read an unsealed key-mean header")
            return means[j]

        methods = DIAGNOSTIC if near or frozen else WIDER
        if ladder:
            methods = (*WIDER, DIAGNOSTIC[1])
        if frozen:
            methods = (("base", "prefix", 1, False), *methods)
        if pressure:
            methods = (("scale", "pressure", 8, True), ("scale", "pressure", 16, True))
        for name, mode, slots, retained in methods:
            label = f"{name}/{mode}/{'hold' if retained else 'window'}{slots}"
            payload, vseal = payloads[name], headers[name]

            def read_h(j):
                if not 0 <= j < n // PAGE:
                    raise ValueError("attempted to read an unsealed value header")
                h = vseal[j]
                return h["mean"], h["radius"], h["sigma"]

            def read_v(coded, a, b):
                if not 0 <= a < b <= n + 1 or b - a > TILE:
                    raise ValueError("value read exceeded a tile or the visible prefix")
                if coded:
                    if b > n // PAGE * PAGE:
                        raise ValueError("unsealed value rows have no code")
                    p = payload[a:b]
                    return codec.decode(p, choice), p.nbytes
                return expand_bf16(raw[a:b]), raw[a:b].nbytes

            if mode == "prefix":
                result, reads, retry = prefix_execute(
                    query, n, cap[0], slots, read_k, read_h, read_v, cap_hi=cap[1]
                )
                original = traffic(n, reads, slots, *key_price, retry)
                bill = {
                    "raw_pages": reads.raw_pages,
                    "raw_mask_hex": original["primary_raw_pages_hex"],
                    "key_passes": reads.key_passes,
                    "key_bytes": original["key_bytes"],
                    "value_header_bytes": reads.headers,
                    "key_synopsis_bytes": 0,
                    "raw_bytes": reads.raw,
                    "coded_bytes": reads.short,
                    "norm_bytes": original["norm_bytes"],
                    "backing_bytes": original["backing_bytes"],
                    "aligned_bytes": original["aligned_backing_bytes"],
                    "cold_aligned_bytes": original["aligned_backing_bytes"]
                    + sum(cold_block_extra(reads.headers, reads.short, slots)),
                    "state_spill_bytes": original["state_spill_bytes"],
                    "held_record_spill_bytes": 0,
                    "endpoint_spill_bytes": original["endpoint_spill_bytes"],
                    "max_commit_upper": reads.max_prefix,
                    "peak_page_slots": slots,
                    "fixed_mass_bytes": 0,
                    "fallback": retry,
                    "peak_decoded_value_bytes": reads.peak_decoded,
                    "peak_input_value_bytes": reads.peak_value_input,
                }
            else:
                result, reads, retry = execute(
                    query, n, cap, slots, mode, retained, read_k, read_h, read_v, read_mean
                )
                bill = charge(n, slots, mode, retained, reads, retry, *key_price)
                if mode == "pressure":
                    bill["flush_subsets_checked"] = reads.flush_subsets_checked
                bill["seed_mass_fraction_lower"] = reads.seed_to_final
                bill["fixed_mass_fraction_lower"] = reads.fixed_to_final
            proof = certificate(result, reference)
            passes = bill["key_passes"]
            bill["ordinary_backing_bytes"] = bill["backing_bytes"] + passes * (
                row["ordinary_key_bytes"] - key_price[0]
            )
            diff = passes * (row["ordinary_key_128_bytes"] - key_price[1])
            bill["ordinary_aligned_bytes"] = bill["aligned_bytes"] + diff
            bill["ordinary_cold_aligned_bytes"] = bill["cold_aligned_bytes"] + diff
            if old and mode == "prefix":
                ctrl_m = old["methods"][f"e8/{slots}"]
                if (
                    ctrl_m["output_sha256"] != proof["output_sha256"]
                    or ctrl_m["upper"] != proof["upper"]
                    or ctrl_m["primary_raw_pages_hex"] != bill["raw_mask_hex"]
                    or ctrl_m["backing_bytes"] != bill["ordinary_backing_bytes"]
                    or ctrl_m["aligned_backing_bytes"] != bill["ordinary_aligned_bytes"]
                    or ctrl_m["dense_directed_upper"] != proof["dense_directed_upper"]
                ):
                    raise ArithmeticError("published chronological control did not reproduce")
            row["methods"][label] = {**bill, **proof}
        results.append(row)
    return results


def replay(args):
    roots = {"original": args.original, "follow-up": args.follow_up}
    if args.panel == "ladder":
        if args.context_root is None:
            raise ValueError("ladder replay needs --context-root")
        work = context_jobs(args.context_root, args.artifacts)
    else:
        work = jobs(args.artifacts, roots, args.panel)
    if args.limit_streams:
        work = work[: args.limit_streams]
    work = [(w, args.library.resolve(), args.panel == "pressure") for w in work]
    count = sum(len(w[0][1]) for w in work)
    with ProcessPoolExecutor(max_workers=args.workers) as pool, args.raw.open("w") as stream:
        futures = [pool.submit(run_stream, t) for t in work]
        done = 0
        for future in as_completed(futures):
            part = future.result()
            for row in part:
                stream.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
            stream.flush()
            done += len(part)
            print(f"{done}/{count} directed groups", flush=True)


def stats(costs, dense):
    shares = sorted(c / d for c, d in zip(costs, dense, strict=True))
    return {
        "mean": sum(shares) / len(shares),
        "p95": shares[ceil(0.95 * len(shares)) - 1],
        **{f"at_{t}": sum(100 * c <= t * d for c, d in zip(costs, dense, strict=True)) for t in (46, 48, 50)},
    }


def panel(rows):
    dense = [r["dense_bytes"] for r in rows]
    common = set.intersection(*(set(r["methods"]) for r in rows))
    result = {
        "n": len(rows),
        "history_range": [min(dense) // 512, max(dense) // 512],
        "global_raw_pages": sum(r["global_greedy_raw_pages"] for r in rows),
        "global_ordinary": stats([r["global_greedy_ordinary_bytes"] for r in rows], dense),
        "global_mixed": stats(
            [r["global_greedy_ordinary_bytes"] - r["ordinary_key_bytes"] + r["mixed_key_bytes"] for r in rows],
            dense,
        ),
        "methods": {},
    }
    for name in sorted(common):
        ms = [r["methods"][name] for r in rows]
        columns = {
            f: stats([m[f] for m in ms], dense)
            for f in (
                "ordinary_backing_bytes",
                "ordinary_aligned_bytes",
                "ordinary_cold_aligned_bytes",
                "backing_bytes",
                "aligned_bytes",
                "cold_aligned_bytes",
            )
        }
        for f in ("state_spill_bytes", "held_record_spill_bytes", "endpoint_spill_bytes"):
            columns["with_" + f] = stats([m["backing_bytes"] + m[f] for m in ms], dense)
        columns["with_state_and_retained_spills"] = stats(
            [m["backing_bytes"] + m["state_spill_bytes"] + m["held_record_spill_bytes"] for m in ms], dense
        )
        columns["total_raw_pages"] = sum(m["raw_pages"] for m in ms)
        columns["max_upper"] = max(max(m["upper"]) for m in ms)
        columns["max_directed"] = max(max(m["dense_directed_upper"]) for m in ms)
        columns["max_numeric"] = max(max(m["numeric_upper"]) for m in ms)
        columns["fallbacks"] = sum(m["fallback"] for m in ms)
        if "/exact/" in name:
            columns["one_pass_counterfactual_ordinary"] = stats(
                [m["ordinary_backing_bytes"] - r["ordinary_key_bytes"] for r, m in zip(rows, ms, strict=True)],
                dense,
            )
        result["methods"][name] = columns
    return result


def compare_minima(rows, archive):
    report = {}
    for codec, old_name in (("base", "greedy"), ("scale", "scale")):
        old = [archive[identity(r)]["methods"][old_name] for r in rows]
        if any(
            m["search_lower"] != len(m["raw_pages"]) or m["payload_sha256"] != r["payload_sha256"][codec]
            for m, r in zip(old, rows, strict=True)
        ):
            raise ValueError("global cardinalities or encoded value digests differ")
        dense = [r["dense_bytes"] for r in rows]
        bills = [
            m["backing_bytes"] - r["ordinary_key_bytes"] + r["mixed_key_bytes"]
            for m, r in zip(old, rows, strict=True)
        ]
        padded = [
            m["aligned_backing_bytes"] - r["ordinary_key_128_bytes"] + r["mixed_key_128_bytes"]
            for m, r in zip(old, rows, strict=True)
        ]
        entry = {
            "global_minimum_raw_pages": sum(len(m["raw_pages"]) for m in old),
            "mixed_logical": stats(bills, dense),
            "mixed_aligned": stats(padded, dense),
            "methods": {},
        }
        for method in sorted(set.intersection(*(set(r["methods"]) for r in rows))):
            if not method.startswith(codec + "/"):
                continue
            ms = [r["methods"][method] for r in rows]
            entry["methods"][method] = {
                "matching_minimum": sum(
                    m["raw_pages"] == len(v["raw_pages"]) for v, m in zip(old, ms, strict=True)
                ),
                "same_logical_48_identities": all(
                    (100 * m["backing_bytes"] <= 48 * d) == (100 * c <= 48 * d)
                    for m, c, d in zip(ms, bills, dense, strict=True)
                ),
                "same_aligned_48_identities": all(
                    (100 * m["aligned_bytes"] <= 48 * d) == (100 * c <= 48 * d)
                    for m, c, d in zip(ms, padded, dense, strict=True)
                ),
            }
        report[codec] = entry
    return report


def summarize(args):
    found = {}
    for raw in args.raw:
        with raw.open() as stream:
            for row in map(json.loads, stream):
                key = identity(row)
                if key in found:
                    prev = found[key]
                    if any(prev[k] != row[k] for k in row if k != "methods"):
                        raise ValueError("matched stream provenance or key bills disagree")
                    for name, method in row["methods"].items():
                        if name in prev["methods"] and prev["methods"][name] != method:
                            raise ValueError("duplicate page methods disagree")
                        prev["methods"][name] = method
                else:
                    found[key] = row
    groups = [found[k] for k in sorted(found)]
    for r in groups:
        r["methods"] = dict(sorted(r["methods"].items()))
        for m in r["methods"].values():
            heads = [
                np.asarray(m[f]) for f in ("upper", "numeric_upper", "residual_upper", "dense_directed_upper")
            ]
            raw = int.from_bytes(bytes.fromhex(m["raw_mask_hex"]), "little")
            upper, numeric, residual, direct = heads
            if (
                any(x.shape != (HEADS,) for x in heads)
                or not np.all(
                    (up(numeric + residual) == upper) | ((numeric == 0.0) & (residual == 0.0) & (upper == 0.0))
                )
                or not np.all((0.0 <= direct) & (direct <= upper) & (upper <= 0.05))
                or raw.bit_count() != m["raw_pages"]
                or raw.bit_length() > r["closed_key_pages"]
                or m["backing_bytes"]
                != sum(
                    m[f]
                    for f in (
                        "key_bytes",
                        "norm_bytes",
                        "value_header_bytes",
                        "key_synopsis_bytes",
                        "raw_bytes",
                        "coded_bytes",
                    )
                )
            ):
                raise ArithmeticError("incomplete head certificate, page mask or physical bill")
    panels = {k: [r for r in groups if r[k]] for k in ("frozen", "near", "wider")}
    if [len(v) for v in panels.values()] != [48, 35, 128]:
        raise ValueError("the final ledger needs every selected group")
    ladder = [r for r in groups if r.get("context_size")]
    if len(ladder) != 96:
        raise ValueError("the final ledger needs the full 96-group context ladder")
    with (
        args.ledger.open("wb") as handle,
        gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as zipped,
    ):
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as out:
            for r in groups:
                out.write(json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n")
    summary = {k: panel(v) for k, v in panels.items()}
    pressure_panel = [r for r in panels["wider"] if r["layer"] == "9"]
    if len(pressure_panel) != 32 or any(
        "scale/pressure/hold16" not in r["methods"] for r in pressure_panel + panels["near"]
    ):
        raise ValueError("missing remaining-budget priority comparison")
    summary["remaining_budget_wider_layer9"] = panel(pressure_panel)
    summary["mass_floor_diagnosis"] = {}
    for key in ("frozen", "near"):
        rs = panels[key]
        tail = [r["methods"]["base/tail/window4"] for r in rs]
        current = [r["methods"]["base/current/window4"] for r in rs]
        jensen = [r["methods"]["base/jensen/window4"] for r in rs]
        summary["mass_floor_diagnosis"][key] = {
            "current_key_per_head_median_fraction_lower": float(
                np.median([m["seed_mass_fraction_lower"] for m in current])
            ),
            "tail_plus_current_per_head_median_fraction_lower": float(
                np.median([m["seed_mass_fraction_lower"] for m in tail])
            ),
            "jensen_plus_tail_per_head_median_fraction_lower": float(
                np.median([m["fixed_mass_fraction_lower"] for m in jensen])
            ),
            "jensen_changed_tail_masks": sum(
                a["raw_mask_hex"] != b["raw_mask_hex"] for a, b in zip(tail, jensen, strict=True)
            ),
        }
    summary["near_global_minima"] = compare_minima(panels["near"], read_groups(args.artifacts / MINIMA))
    summary["wider_by_workload"] = {
        w: panel([r for r in panels["wider"] if r["workload"] == w]) for w in ("ruler", "pg19")
    }
    summary["context_ladder"] = {
        str(n): panel([r for r in ladder if r["context_size"] == n]) for n in (8192, 32768)
    }
    summary["context_ladder_by_workload"] = {
        f"{n}/{w}": panel([r for r in ladder if r["context_size"] == n and r["workload"] == w])
        for n in (8192, 32768)
        for w in ("pg19", "ruler")
    }
    summary.update(
        ladder_global_audited=len(ladder),
        distinct_groups=len(groups),
        emitted_vectors=sum(len(r["methods"]) for r in groups),
        mixed_key_decode_streams=len({identity(r)[:4] + (identity(r)[5],) for r in groups}),
        layout={
            "value_header": 272,
            "key_mean_header": MEAN.itemsize,
            "page_buffer": BUFFER.itemsize,
            "page_index": INDEX.itemsize,
            "state": STATE.itemsize,
            "mass_summary": SUMMARY_STATE,
            "value_dot_workspace": WORK.itemsize,
        },
        inputs_sha256={f: sha256((args.artifacts / f).read_bytes()).hexdigest() for f in (*SOURCES, CONTEXT)},
        ledger_sha256=sha256(args.ledger.read_bytes()).hexdigest(),
    )
    args.summary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    run = sub.add_parser("replay")
    for field in ("original", "follow_up", "library", "raw"):
        run.add_argument(field, type=Path)
    run.add_argument("--workers", type=int, default=2)
    run.add_argument("--panel", choices=("primary", "wider", "all", "ladder", "pressure"), default="all")
    run.add_argument("--limit-streams", type=int)
    run.add_argument("--context-root", type=Path)
    run.set_defaults(action=replay)
    s = sub.add_parser("summarize")
    s.add_argument("ledger", type=Path)
    s.add_argument("summary", type=Path)
    s.add_argument("raw", type=Path, nargs="+")
    s.set_defaults(action=summarize)
    for p in (run, s):
        p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
