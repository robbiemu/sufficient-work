#!/usr/bin/env python3
"""Certified page residuals for exact-key scans over short value codes."""

import argparse
from collections import Counter
import csv
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import io
import json
from math import ceil
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from kv_cert_intervals import (
    down, exp_bounds, norm_bounds, positive_sum_bounds, scores,
    scores_shifted_exact, sqrt_upper, sum_bounds, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_region_tree import round_bf16
from kv_trace_provenance import LAYER_FILES, cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_coded_value_scan import NUMERIC_BUDGET, VALUE_BUDGET
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_joint_summary import EPS, FLOOR, spectral_upper
from replay_kv_lossless_exponents import prompts
from replay_kv_refined_key_scan import TARGET, Values, line_bytes, weight_certificate


PAGE = WIDTH = 128
HEADER_BYTES = 2 * WIDTH + 16
RAW_ROW_BYTES = 2 * WIDTH
NORM_BYTES = 16
IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")


@dataclass(frozen=True)
class ResidualPages:
    mean: np.ndarray
    mean_radius: np.ndarray
    sigma: np.ndarray
    gershgorin_sigma: np.ndarray

    def prefix(self, count):
        page_count = count // PAGE
        return ResidualPages(self.mean[:page_count], self.mean_radius[:page_count],
                             self.sigma[:page_count], self.gershgorin_sigma[:page_count])


def box_radius(point, lo, hi):
    exact = (point == lo) & (point == hi)
    return np.where(exact, 0., np.maximum(up(point - lo), up(hi - point)))


def seal(values, decoded, *, refine_spectrum=True):
    """Publish a BF16 mean, its error radius and a centered residual norm cap."""
    # All enclosure steps round outward in binary64, including the first difference.
    values = np.asarray(values, dtype=np.float64)
    decoded = np.asarray(decoded, dtype=np.float64)
    if values.shape != decoded.shape or values.ndim != 2 or values.shape[1] != WIDTH:
        raise ValueError("value arrays must share a token-major width-128 shape")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(decoded)):
        raise ValueError("page construction needs finite values")
    rows = len(values) // PAGE * PAGE
    shape = (-1, PAGE, WIDTH)
    values, decoded = values[:rows].reshape(shape), decoded[:rows].reshape(shape)
    if not rows:
        return ResidualPages(np.empty((0, WIDTH)), *(np.empty(0) for _ in range(3)))
    residual = values - decoded
    same = values == decoded
    lo = np.where(same, 0., down(residual))
    hi = np.where(same, 0., up(residual))
    with np.errstate(over="ignore", invalid="ignore"):
        mean = round_bf16(residual.mean(axis=1))
    # A finite mean is always possible. Its error is charged by the same bound.
    mean = np.where(np.isfinite(mean), mean, 0.)
    mean_lo = down(sum_bounds(lo, axis=1)[0] / PAGE)
    mean_hi = up(sum_bounds(hi, axis=1)[1] / PAGE)
    gamma = norm_bounds(box_radius(mean, mean_lo, mean_hi))[1]

    point = residual - mean[:, None, :]
    left = down(lo - mean[:, None, :])
    right = up(hi - mean[:, None, :])
    delta = norm_bounds(box_radius(point, left, right).reshape(-1, PAGE * WIDTH))[1]
    gram = point.transpose(0, 2, 1) @ point
    gram = 0.5 * gram + 0.5 * gram.transpose(0, 2, 1)
    magnitude = np.max(np.abs(point), axis=(1, 2))
    # PAGE products and symmetrization, including gradual underflow.
    err = up(up(16. * (PAGE + 4) * EPS * PAGE * up(magnitude * magnitude)) + FLOOR)
    row_sum = positive_sum_bounds(np.abs(gram), axis=2)[1].max(axis=1)
    gershgorin = sqrt_upper(up(row_sum + up(WIDTH * err)))
    sigma = gershgorin
    if refine_spectrum:
        tight = np.asarray([spectral_upper(h, e) for h, e in zip(gram, err, strict=True)])
        sigma = np.minimum(tight, gershgorin)
    # Orthogonal projection onto mean-zero rows is a contraction. We can
    # bound the spectral norm with any mean, plus this Frobenius error.
    zero = np.all(same, axis=(1, 2))
    return ResidualPages(mean, np.where(zero, 0., gamma),
                         np.where(zero, 0., up(sigma + delta)),
                         np.where(zero, 0., up(gershgorin + delta)))


def page_contributions(lo, hi, pages, cap_lo, *, cheap_spectrum=False):
    """Enclose each page's value error, divided by total mass and the raw value norm."""
    count = len(pages.sigma)
    lower_mass = positive_sum_bounds(lo)[0]
    if not 0. < cap_lo < np.inf or not np.all(np.isfinite(hi) & (lower_mass[:, None] > 0.)):
        raise ArithmeticError("page score or norm enclosure is unusable")
    left = lo[:, :PAGE * count].reshape(len(lo), count, PAGE)
    right = hi[:, :PAGE * count].reshape(len(lo), count, PAGE)
    low_mean, high_mean = positive_sum_bounds(left)
    low_mean, high_mean = down(low_mean / PAGE), up(high_mean / PAGE)
    spread = np.maximum(up(high_mean[..., None] - left), up(left - low_mean[..., None]))
    dev = np.where(np.all(left == left[..., :1], axis=-1), 0., norm_bounds(spread)[1])
    discrepancy = np.where(left == right, 0., up(right - left))
    # Projecting (w - left) onto mean-zero weights cannot increase its norm.
    uncertain_dev = up(dev + norm_bounds(discrepancy)[1])
    upper_mass = positive_sum_bounds(right)[1]
    sigma = pages.gershgorin_sigma if cheap_spectrum else pages.sigma
    raw = up(up(sigma * uncertain_dev) + up(upper_mass * pages.mean_radius))
    result = up(up(raw / lower_mass[:, None]) / cap_lo)
    return np.where((sigma == 0.) & (pages.mean_radius == 0.), 0., result)


def raw_pages(contributions):
    """Select one shared set before opening any value payloads."""
    if contributions.shape[1] == 0:
        return np.zeros(0, dtype=bool), np.zeros(len(contributions))
    order = np.argsort(-contributions.max(axis=0), kind="stable")
    tail = contributions[:, order][:, ::-1].cumsum(axis=1)[:, ::-1]
    slack = 16 * EPS * len(order)
    strict = np.c_[up(tail * up(1. + slack)), np.zeros(len(tail))]
    first = np.flatnonzero(np.max(strict, axis=0) <= down(VALUE_BUDGET))[0]
    chosen = np.zeros(len(order), dtype=bool)
    chosen[order[:first]] = True
    residual = positive_sum_bounds(contributions[:, ~chosen])[1]
    return chosen, residual


def estimate(lo, hi, pages, decoded_value, raw_extent, cap_lo, cap_hi, *, cheap_spectrum=False):
    """Simulate metadata first. Access original values only through raw_extent."""
    if cap_hi == 0.:
        return np.zeros((len(lo), WIDTH)), np.zeros(len(lo)), np.zeros(len(pages.sigma), dtype=bool)
    contribution = page_contributions(lo, hi, pages, cap_lo, cheap_spectrum=cheap_spectrum)
    chosen, residual_bound = raw_pages(contribution)
    represented = np.empty((lo.shape[1], WIDTH))
    round_radius = np.zeros(len(represented))
    page_rows = np.arange(PAGE * len(chosen)).reshape(-1, PAGE)
    short_rows = page_rows[~chosen]
    means = pages.mean[~chosen, None, :]
    corrected = decoded_value(short_rows) + means
    represented[short_rows] = corrected
    correction_radius = np.where(means == 0., 0., box_radius(corrected, down(corrected), up(corrected)))
    round_radius[short_rows] = norm_bounds(correction_radius)[1]
    raw_rows = np.r_[page_rows[chosen].ravel(), np.arange(PAGE * len(chosen), len(represented))]
    represented[raw_rows] = raw_extent(raw_rows)
    data = Values(represented, norm_bounds(represented)[1], round_radius, cap_lo, cap_hi)
    base = weight_certificate(lo, hi, data)
    upper = up(base.upper + residual_bound)
    if (not np.all(np.isfinite(base.output)) or not np.all((0. <= base.upper) & (base.upper <= down(NUMERIC_BUDGET)))
            or not np.all((0. <= upper) & (upper <= TARGET))):
        raise ArithmeticError("represented page output did not certify")
    return base.output, upper, chosen


def solve(query, keys, raw_values, decoded, pages, *, cheap_spectrum=False):
    caps = norm_bounds(raw_values)
    cap_lo, cap_hi = float(caps[0].max()), float(caps[1].max())
    if cap_hi == 0.:
        return estimate(np.zeros((len(query), len(keys))), np.zeros((len(query), len(keys))),
                        pages, decoded.__getitem__, raw_values.__getitem__, cap_lo, cap_hi), 0
    interval = scores(query, keys)
    weight = shifted_weights(interval, interval[1].max(axis=1))
    try:
        return estimate(*weight, pages, decoded.__getitem__, raw_values.__getitem__,
                        cap_lo, cap_hi, cheap_spectrum=cheap_spectrum), 1
    except ArithmeticError:
        weight = exp_bounds(*scores_shifted_exact(query, keys))
        # Exact shifted scoring retains all opened exact keys in this model.
        return estimate(*weight, pages, decoded.__getitem__, raw_values.__getitem__,
                        cap_lo, cap_hi, cheap_spectrum=cheap_spectrum), 2


def matched_keys(artifacts, cohort):
    def archived(name):
        with gzip.open(artifacts / name, "rt", newline="") as stream:
            rows = {tuple(row[k] for k in IDENTITY): row for row in csv.DictReader(stream)}
        if len(rows) != 7168:
            raise ValueError("expected all 7,168 archived groups")
        return rows

    rank = archived("kv_decoder_rank_value_composition_groups_16k.csv.gz")
    coverage = archived("kv_decoder_coverage_groups_16k.csv.gz")
    if rank.keys() != coverage.keys():
        raise ValueError("rank and retention archives differ")
    suffix = "_follow_up" if cohort == "follow-up" else ""
    layout = {}
    with gzip.open(artifacts / f"kv_decoder_channel_rank_suffix_groups_16k{suffix}.jsonl.gz", "rt") as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(cohort if k == "cohort" else str(row[k]) for k in IDENTITY)
            method = row["methods"]["8"]
            total = int(rank[key]["rank8_full_key_bytes"])
            aligned = method["padded_stored_key_bytes"]
            if key in layout or total != method["stored_key_bytes"] or total > aligned:
                raise ValueError(f"exact key layouts disagree at {key}")
            layout[key] = total, aligned, float(coverage[key]["retention_floor"])
    if len(layout) != 3584:
        raise ValueError("expected one full archived cohort")
    return layout


def evaluate(query, keys, values, prepared, count, key_bytes, padded_keys, *, directed):
    from kv_e8_short import SHORT_BYTES

    dense = independent_dense(query, keys, values)
    normalizer = float(np.linalg.norm(values, axis=1).max())
    caps = norm_bounds(values)
    cap_lo, cap_hi = (float(e.max()) for e in caps)

    @cache
    def reference():
        return dense_reference_bounds(query, keys, values)

    @cache
    def weight(exact):
        if exact:
            return exp_bounds(*scores_shifted_exact(query, keys))
        interval = scores(query, keys)
        return shifted_weights(interval, interval[1].max(axis=1))

    results = {}
    for name, (decoded, summaries) in prepared.items():
        pages = summaries.prefix(count)
        for kind, cheap in (("spectral", False), ("row_sum", True)):
            if not cap_hi:
                vector, upper, raw = np.zeros((len(query), WIDTH)), np.zeros(len(query)), np.zeros(count // PAGE, bool)
                passes = 0
            else:
                for passes in (1, 2):
                    try:
                        vector, upper, raw = estimate(*weight(passes == 2), pages, decoded.__getitem__,
                                                      values.__getitem__, cap_lo, cap_hi, cheap_spectrum=cheap)
                        break
                    except ArithmeticError:
                        if passes == 2:
                            raise
            error = np.linalg.norm(vector - dense, axis=1) / normalizer if normalizer else np.zeros(len(query))
            observed = float(error.max())
            mismatch = not np.all((0. <= error) & (error <= upper + 1e-12))
            checked = None
            if directed or passes == 2 or mismatch:
                actual = reference_error_bounds(vector, reference())[1]
                if not np.all((0. <= actual) & (actual <= upper)):
                    raise ArithmeticError("directed dense reference exceeds the reported bound")
                checked = float(actual.max())
                if passes == 2 or mismatch:
                    # Ordinary dense scores can lose the same common-offset
                    # differences that forced the exact-shift retry.
                    observed = checked
            headers = len(raw)*HEADER_BYTES if passes else 0
            short_rows = (len(raw) - int(raw.sum()))*PAGE if passes else 0
            read_raw = count - short_rows if passes else 0
            values_read = short_rows * SHORT_BYTES + read_raw * RAW_ROW_BYTES
            # Two attempts can open different value sets. Conservatively
            # charge one full raw-sized value scan and the reread of the headers.
            retry_charge = (passes == 2) * (key_bytes + headers + count * RAW_ROW_BYTES)
            backing = (key_bytes if passes else 0) + headers + values_read + NORM_BYTES + retry_charge
            # Short pages (8448 bytes) and raw rows are exact line multiples.
            # Header rows share a sequential separate stream.
            padded_retry = (passes == 2) * (padded_keys + line_bytes(headers, 128) + count * RAW_ROW_BYTES)
            padded = (padded_keys if passes else 0) + line_bytes(headers, 128) + values_read + 128 + padded_retry
            spill = passes * 2 * 2 * 8 * len(query) * count
            results[f"{name}/{kind}"] = {
                "backing_bytes": backing, "aligned_backing_bytes": padded, "score_spill_bytes": spill,
                "value_payload_bytes": values_read, "header_bytes": headers, "raw_rows": read_raw,
                "raw_pages": int(raw.sum()), "short_rows": short_rows, "key_passes": passes,
                "max_error": observed, "upper": float(upper.max()), "directed_upper": checked,
            }
    return results


def replay(args):
    from kv_e8_short import ShortChoice, ShortCodec

    choices = {name: ShortChoice(**cfg) for name, cfg in json.loads(args.choices.read_text()).items()}
    if set(choices) != {"scalar", "e8"} or choices["scalar"].codec != "scalar4" or choices["e8"].codec == "scalar4":
        raise ValueError("provide one scalar and one E8 short-code choice")
    codec = ShortCodec(args.library.resolve())
    control = matched_keys(args.artifacts, args.cohort)
    manifest = cohort_manifest(args.artifacts, args.cohort)
    selected = Counter()
    layers = sorted(set(args.layer if args.layer else range(28)))
    named_audits = {tuple(row) for row in args.directed_group}
    with args.output.open("w", encoding="utf-8") as stream:
        for folder, meta in prompts(args.traces, "evaluation"):
            workload, prompt = meta["workload"], meta["id"]
            if args.workload and workload != args.workload:
                continue
            if args.prompt:
                if prompt not in args.prompt:
                    continue
            elif selected[workload] >= args.prompt_count:
                continue
            selected[workload] += 1
            hashes = prompt_layer_hashes(folder, meta, manifest)
            for layer in layers:
                path = folder / f"layer_{layer:02d}.npz"
                with verified_layer(path, hashes) as data:
                    words, raw, q, positions = (data[k] for k in ("k", "v", "q", "query_positions"))
                positions = positions.tolist()
                if positions != meta["query_positions"] or words.shape != raw.shape or q.shape != (4, 12, WIDTH):
                    raise ValueError(f"trace shape or query metadata differs at {path}")
                stop = max(positions)
                for group in range(2):
                    keys = expand_bf16(np.ascontiguousarray(words[:stop + 1, group]))
                    values = expand_bf16(np.ascontiguousarray(raw[:stop + 1, group]))
                    prepared = {}
                    for name, choice in choices.items():
                        packed = codec.encode(values[:stop], choice)
                        decoded = codec.decode(packed, choice)
                        prepared[name] = (decoded, seal(values[:stop], decoded))
                    for slot, count in enumerate(positions):
                        q_group = expand_bf16(q[slot, 6 * group:6 * (group + 1)])
                        key = args.cohort, workload, prompt, str(layer), str(count), str(group)
                        key_bytes, padded_keys, floor = control[key]
                        directed = ((args.directed and layer == layers[0] and group == slot == 0)
                                    or key[2:] in named_audits)
                        named_audits.discard(key[2:])
                        results = evaluate(q_group, keys[:count + 1], values[:count + 1], prepared,
                                           count, key_bytes, padded_keys, directed=directed)
                        row = {**dict(zip(IDENTITY, key)), "dense_bytes": 512*count,
                               "key_bytes": key_bytes, "padded_key_bytes": padded_keys,
                               "retention_floor": floor, "methods": results}
                        stream.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
                stream.flush()
            print(f"Finished {args.cohort}/{prompt}", flush=True)
    if not selected:
        raise ValueError("no prompts matched this replay")
    if named_audits:
        raise ValueError(f"directed audit groups were not visited: {sorted(named_audits)}")


def report(args):
    from kv_e8_short import SHORT_BYTES

    rows = []
    for path in args.inputs:
        open_rows = gzip.open if path.suffix == ".gz" else open
        with open_rows(path, "rt", encoding="utf-8") as stream:
            rows.extend(json.loads(line) for line in stream)
    ordered = sorted(rows, key=lambda row: tuple(row[k] for k in IDENTITY))
    if not ordered or len({tuple(row[k] for k in IDENTITY) for row in ordered}) != len(ordered):
        raise ValueError("empty or duplicate replay identities")
    methods = tuple(ordered[0]["methods"])
    for r in ordered:
        count = int(r["position"])
        if tuple(r["methods"]) != methods or r["dense_bytes"] != 512*count:
            raise ValueError("policy fields or dense denominator differ")
        for v in r["methods"].values():
            passes = v["key_passes"]
            headers = count // PAGE * HEADER_BYTES if passes else 0
            if (not 0. <= v["max_error"] <= v["upper"] + 1e-12 or not 0. <= v["upper"] <= TARGET
                    or v["directed_upper"] is not None and not 0. <= v["directed_upper"] <= v["upper"]
                    or not passes in (0, 1, 2) or v["header_bytes"] != headers
                    or v["short_rows"] + v["raw_rows"] != (count if passes else 0)
                    or v["raw_rows"] != v["raw_pages"]*PAGE + (count % PAGE if passes else 0)
                    or v["value_payload_bytes"] != SHORT_BYTES*v["short_rows"] + RAW_ROW_BYTES*v["raw_rows"]
                    or not v["value_payload_bytes"] <= v["backing_bytes"] <= v["aligned_backing_bytes"]):
                raise ValueError(f"invalid replay row at {[r[k] for k in IDENTITY]}")
    if args.ledger is not None:
        with args.ledger.open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
                with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
                    for r in ordered:
                        stream.write(json.dumps(r, allow_nan=False, separators=(",", ":")) + "\n")
    strata = {f"{r['cohort']}/{r['workload']}" for r in ordered}
    slices = {"all": ordered, "high_floor": [r for r in ordered if r["retention_floor"] > .8]}
    for name in sorted(strata):
        slices[name] = [r for r in ordered if name == f"{r['cohort']}/{r['workload']}"]
        slices[f"{name}/high_floor"] = [r for r in slices[name] if r["retention_floor"] > .8]

    def panel(items, method):
        shares, aligned, spill = [], [], []
        for row in items:
            entry, dense = row["methods"][method], row["dense_bytes"]
            shares.append(entry["backing_bytes"] / dense)
            aligned.append(entry["aligned_backing_bytes"] / dense)
            spill.append((entry["backing_bytes"] + entry["score_spill_bytes"]) / dense)
        raw = sorted(r["methods"][method]["raw_rows"] / int(r["position"]) for r in items)
        entries = [r["methods"][method] for r in items]
        p95 = ceil(.95*len(shares)) - 1
        return {"groups": len(items), "p95_backing_share": sorted(shares)[p95],
                "p95_aligned_share": sorted(aligned)[p95], "p95_score_spill_share": sorted(spill)[p95],
                "p95_raw_value_share": raw[p95],
                "at_budget": {b: sum(100*r["methods"][method]["backing_bytes"] <= b*r["dense_bytes"] for r in items)
                              for b in range(46, 51)},
                "aligned_at_half": sum(a <= .5 for a in aligned), "spill_at_half": sum(x <= .5 for x in spill),
                "no_raw_sealed_pages": sum(e["raw_pages"] == 0 for e in entries),
                "mean_raw_sealed_pages": sum(e["raw_pages"] for e in entries) / len(entries),
                "max_certified_upper": max(e["upper"] for e in entries),
                "max_observed_error": max(e["max_error"] for e in entries),
                "directed": sum(e["directed_upper"] is not None for e in entries),
                "numerical_retries": sum(e["key_passes"] == 2 for e in entries)}

    def compare(items, spectrum):
        delta = [r["methods"][f"scalar/{spectrum}"]["backing_bytes"] - r["methods"][f"e8/{spectrum}"]["backing_bytes"]
                 for r in items]
        return {"lower_e8_bytes": sum(d > 0 for d in delta), "equal_bytes": sum(d == 0 for d in delta),
                "higher_e8_bytes": sum(d < 0 for d in delta),
                "mean_backing_delta_percentage_points": 100 * sum(d/r["dense_bytes"] for d, r in zip(delta, items))/len(items)}

    ledger = args.ledger if args.ledger else args.inputs[0] if len(args.inputs) == 1 else None
    summary = {"policy": "exact rank keys, short-coded sealed values, raw tail and elected pages",
               "header_bytes": HEADER_BYTES,
               "ledger_sha256": sha256(ledger.read_bytes()).hexdigest() if ledger else None,
               "panels": {name: {method: panel(items, method) for method in methods}
                          for name, items in slices.items() if items},
               "rate_matched_e8_vs_scalar": {name: {kind: compare(items, kind) for kind in ("spectral", "row_sum")}
                                             for name, items in slices.items() if items}}
    args.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def check_trace_provenance():
    with TemporaryDirectory() as temporary:
        folder = Path(temporary)
        first, second = (folder / name for name in LAYER_FILES[:2])
        np.savez(first, v=np.zeros((2, WIDTH), dtype=np.uint16))
        np.savez(second, v=np.ones((2, WIDTH), dtype=np.uint16))
        hashes = dict.fromkeys(LAYER_FILES, sha256(b"").hexdigest())
        for path in (first, second):
            hashes[path.name] = sha256(path.read_bytes()).hexdigest()
        meta = {"id": "prompt", "split": "evaluation", "workload": "pg19",
                "length": 2, "query_positions": [1]}
        manifest = {meta["id"]: {
            **meta, "layers_sha256": sha256(b"".join(bytes.fromhex(x) for x in hashes.values())).hexdigest(),
        }}
        complete = folder / "complete.json"
        complete.write_text(json.dumps({"prompt_id": meta["id"], "layer_file_sha256": hashes}))
        expected = prompt_layer_hashes(folder, meta, manifest)
        with verified_layer(first, expected) as archive:
            assert not np.any(archive["v"])
        first.write_bytes(second.read_bytes())
        try:
            verified_layer(first, expected)
        except ValueError as exc:
            assert "layer bytes differ" in str(exc)
        else:
            raise AssertionError("same-shaped substituted layer passed the pinned file check")
        hashes[first.name] = hashes[second.name]
        complete.write_text(json.dumps({"prompt_id": meta["id"], "layer_file_sha256": hashes}))
        try:
            prompt_layer_hashes(folder, meta, manifest)
        except ValueError as exc:
            assert "layer hash list differs" in str(exc)
        else:
            raise AssertionError("substituted local hash list passed the published manifest check")


def self_check():
    # Each page has a large alternating residual whose exact mean is small.
    # Uniform attention recovers that mean even though every row fails the
    # usual append-time row-error rule.
    values, decoded, keys = (np.zeros((2 * PAGE + 1, WIDTH)) for _ in range(3))
    values[:PAGE:2, 0], values[1:PAGE:2, 0] = 1., -0.5
    values[PAGE:-1:2, 0], values[PAGE+1:-1:2, 0] = 1., -0.5
    modes = {}
    for power in (-133, 0, 120, 127):
        scaled = values * 2.**power
        # At the smallest BF16 exponent use exactly opposite stored values.
        if power == -133:
            scaled[:, 0] = np.sign(values[:, 0]) * 2.**power
        pages = seal(scaled[:-1], decoded[:-1])
        for k in ("uniform", "concentrated"):
            keys.fill(0.)
            if k == "concentrated":
                keys[0, 0], keys[PAGE, 0] = 100., 100.
            query = np.zeros((6, WIDTH))
            query[:, 0] = 4.
            want_raw = 0 if k == "uniform" else 2
            for cheap in (False, True):
                (out, bound, selected), scans = solve(query, keys, scaled, decoded, pages, cheap_spectrum=cheap)
                reference = dense_reference_bounds(query, keys, scaled)
                audit = reference_error_bounds(out, reference)[1]
                assert np.all(audit <= bound) and np.all(bound <= TARGET)
                assert int(selected.sum()) == want_raw and scans == 1
                modes[f"{power}/{k}/{cheap}"] = float(audit.max())
    zero = np.zeros((PAGE+1, WIDTH))
    heads = np.zeros((6, WIDTH))
    result, scans = solve(heads, zero, zero, zero, seal(zero, zero))
    assert not np.any(result[0]) and not np.any(result[1]) and not np.any(result[2]) and scans == 0
    # With binary32 subtraction the difference 1 - 2**26 rounds to -2**26.
    low_precision = np.zeros((PAGE + 1, WIDTH), dtype=np.float32)
    low_precision[:, 0] = 1.
    low_decoded = np.zeros((PAGE, WIDTH), dtype=np.float32)
    low_decoded[:, 0] = 2.**26
    page = seal(low_precision[:-1], low_decoded)
    low_reference = dense_reference_bounds(heads, zero, low_precision)
    for cheap in (False, True):
        (result, upper, selected), scans = solve(
            heads, zero, low_precision, low_decoded, page, cheap_spectrum=cheap)
        assert scans == 1 and np.all(selected)
        assert np.all(reference_error_bounds(result, low_reference)[1] <= upper)
    bf16_max = float.fromhex("0x1.fep+127")
    large = np.full_like(zero, bf16_max)
    overflowed_mean = seal(large, -large)
    assert not np.any(overflowed_mean.mean)
    (result, upper, selected), scans = solve(heads, zero, large, -large, overflowed_mean)
    assert scans == 1 and np.all(selected)
    assert np.all(reference_error_bounds(result, dense_reference_bounds(heads, zero, large))[1] <= upper)
    heads[:, :2] = [2.**60, 1.]
    keys[:, 0], keys[::2, 1] = 2.**60, 80.
    keys[1::2, 1] = 0.
    sealed = seal(values, decoded)
    (result, upper, _), scans = solve(heads, keys, values, decoded, sealed)
    assert scans == 2
    assert np.all(reference_error_bounds(result, dense_reference_bounds(heads, keys, values))[1] <= upper)
    retry = evaluate(heads, keys, values, {"test": (decoded, sealed)}, len(keys) - 1, 32_768, 32_768,
                     directed=False)
    for outcome in retry.values():
        assert outcome["key_passes"] == 2
        assert 0. <= outcome["max_error"] == outcome["directed_upper"] <= outcome["upper"]
    # Independent dyadic check for the exact mean of the emitted page metadata.
    for row, center, radius in zip(values[:-1].reshape(2, PAGE, WIDTH),
                                    sealed.mean, sealed.mean_radius, strict=True):
        diff = sum((sum((Fraction(float(v)) for v in column)) / PAGE - Fraction(float(c)))**2
                   for column, c in zip(row.T, center, strict=True))
        assert diff <= Fraction(float(radius))**2
    check_trace_provenance()
    print(json.dumps({"exact_mean_pages": 2, "zero_cache": True, "bf16_mean_overflow": True,
                      "binary32_page_inputs": True, "pinned_trace_layers": True,
                      "common_logit_shift_retry": True, "directed_cases": modes}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    commands.add_parser("self-check").set_defaults(func=lambda _: self_check())
    run = commands.add_parser("replay")
    run.set_defaults(func=replay)
    run.add_argument("traces", type=Path)
    run.add_argument("cohort", choices=("original", "follow-up"))
    run.add_argument("library", type=Path)
    run.add_argument("choices", type=Path)
    run.add_argument("output", type=Path)
    run.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    run.add_argument("--layer", type=int, action="append")
    run.add_argument("--prompt", action="append")
    run.add_argument("--workload", choices=("pg19", "ruler"))
    run.add_argument("--prompt-count", type=int, default=2)
    run.add_argument("--directed", action="store_true")
    run.add_argument("--directed-group", nargs=4, action="append", default=[],
                     metavar=("PROMPT", "LAYER", "POSITION", "GROUP"))
    summarize = commands.add_parser("summarize")
    summarize.set_defaults(func=report)
    summarize.add_argument("output", type=Path)
    summarize.add_argument("inputs", type=Path, nargs="+")
    summarize.add_argument("--ledger", type=Path, help="write the deterministic gzip group ledger")
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
