#!/usr/bin/env python3
"""Check slot-matched four-anchor mixtures on the survivors of the 32-anchor hull control."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from decimal import Context, Decimal
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.optimize import linprog

from kv_cert_intervals import down, exp_bounds, norm_bounds, scores, sum_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import bound_retained, reduction_slack, widen_positive
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_query_lattice import (
    HULL_CUTOFF, PRIMARY_STATE_BYTES, VERTEX_STATE, box_width, quantiles,
    read_primary_rows, replay_layer, summarize_group, tilt_radius_upper, unsigned_difference,
)
from replay_kv_region_index import calibration_libraries, phase_templates


PAGE = 128
CALCULUS = Context(prec=80)
EDGE_STATE = 3 * 8


def probe_indices(root):
    return np.unique(np.r_[np.linspace(0, root - 1, 128, dtype=int), np.arange(16),
                           np.arange(root - 16, root)])


def fit_weights(anchor_scores, query_scores):
    """Fit on accessed probes, then return nonnegative dyadic coefficients."""
    # Subtract an anchor and a row offset to condition the choice of weights.
    y = anchor_scores.T - anchor_scores[0, :, None]
    d = query_scores - anchor_scores[0]
    y -= y[0].copy()
    d -= d[0]
    n, a = y.shape
    upper = np.column_stack((-y, -np.ones(n), np.zeros(n)))
    lower = np.column_stack((y, np.zeros(n), np.ones(n)))
    result = linprog(np.r_[np.zeros(a), 1., -1.], np.vstack((upper, lower)), np.r_[-d, d],
                     A_eq=[np.r_[np.ones(a), 0., 0.]], b_eq=[1.],
                     bounds=[(0., None)] * a + [(None, None)] * 2, method="highs")
    if not result.success:
        return None
    coeff = np.maximum(result.x[:a], 0.)
    target = coeff / coeff.sum() * 2**20
    integer = np.floor(target).astype(int)
    missing = 2**20 - integer.sum()
    integer[np.argsort(-(target - integer), kind="stable")[:missing]] += 1
    if np.any(integer < 0) or integer.sum() != 2**20:
        raise ArithmeticError("invalid dyadic mixture")
    return integer * 2.**-20


def residual_geometry(query, anchors, keys, probes, sides):
    logits = (anchors.reshape(-1, 128) @ keys[probes].T / np.sqrt(128)).reshape(6, 4, -1)
    query_logits = query @ keys[probes].T / np.sqrt(128)
    fit = [fit_weights(x, y) for x, y in zip(logits, query_logits)]
    if any(w is None for w in fit):
        return None
    weights = np.asarray(fit)
    terms = weights[:, :, None] * anchors
    approx = query - terms.sum(axis=1)
    lo, hi = sum_bounds(terms.transpose(0, 2, 1))
    lo, hi = down(query - hi), up(query - lo)
    error = np.maximum(up(hi - approx), up(approx - lo))
    unknown_width = box_width(error, sides, 128)
    probe_lo, probe_hi = scores(approx, keys[probes])
    lower = down(down(probe_lo.max(axis=1) - probe_hi.min(axis=1)) - unknown_width)
    return weights, approx, unknown_width, lower


def best_vertex_obstruction(query, library, keys):
    """For each vertex, certify a width lower bound using two witnessed rows."""
    result = []
    for q, bank in zip(query, library):
        witness_logits = (q - bank) @ keys.T
        all_ids = np.r_[witness_logits.argmax(axis=1), witness_logits.argmin(axis=1)]
        lower, upper = scores(np.vstack((q[None], bank)), keys[all_ids])
        j = np.arange(len(bank))
        hi = down(lower[0, j] - upper[j + 1, j])
        lo = up(upper[0, j + len(j)] - lower[j + 1, j + len(j)])
        result.append(float(down(hi - lo).min()))
    return max(0., max(result))


def bits(x):
    return (x.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)


def decode(words, low, high):
    lo, hi = expand_bf16(low), expand_bf16(high)
    return lo[:, None] + words * ((hi - lo) / 255.)[:, None]


def build_support(keys):
    """Encode actual uint8 rows, BF16 endpoints, and outward FP32 residual caps."""
    pages = keys.reshape(-1, PAGE, keys.shape[1])
    low, high = bits(pages.min(axis=1)), bits(pages.max(axis=1))
    lo, hi = expand_bf16(low), expand_bf16(high)
    step = (hi - lo) / 255.
    words = np.rint((pages - lo[:, None]) / np.where(step == 0., 1., step)[:, None])
    words = words.clip(0, 255).astype(np.uint8)
    center = decode(words, low, high)
    residual = unsigned_difference(pages, center).max(axis=1)
    residual = np.where(residual == 0., np.float32(0),
                        np.nextafter(residual.astype(np.float32), np.float32(np.inf)))
    if not np.all(residual >= unsigned_difference(pages, center).max(axis=1)):
        raise ArithmeticError("stored key-support residual rounded inward")
    return words, low, high, residual


def support_width(approx, unknown_width, packed, tail):
    words, low, high, radius = packed
    center = decode(words, low, high)
    lo, hi = scores(approx, center.reshape(-1, center.shape[-1]))
    err = box_width(np.abs(approx)[:, None], radius.astype(np.float64)[None], 128)
    low_page = down(lo.reshape(6, len(words), PAGE).min(axis=2) - err)
    high_page = up(hi.reshape(6, len(words), PAGE).max(axis=2) + err)
    tail_lo, tail_hi = scores(approx, tail)
    a = np.minimum(low_page.min(axis=1), tail_lo.min(axis=1))
    b = np.maximum(high_page.max(axis=1), tail_hi.max(axis=1))
    return up(up(b - a) + unknown_width)


def log_endpoint(x, upper):
    value = CALCULUS.ln(Decimal.from_float(float(x)))
    value = CALCULUS.next_plus(value) if upper else CALCULUS.next_minus(value)
    return float(up(float(value)) if upper else down(float(value)))


def mean_state(wl, wh, values, start, cap):
    n, width = values.shape
    lower, upper = wl[:, :start].sum(axis=1), wh[:, :start].sum(axis=1)
    num = wl[:, :start] @ values[:start]
    for i in range(start, n):
        lower += wl[:, i]
        upper += wh[:, i]
        num += wl[:, i, None] * values[i]
    slack, floor = reduction_slack(n, n - start, width)
    zlo = widen_positive(lower, slack, floor)[0]
    zhi = widen_positive(upper, slack, floor)[1]
    scale = down(zlo * cap[0])
    if (not np.all((scale > 0.) & np.isfinite(scale) & np.isfinite(zhi))
            or not np.all(np.isfinite(num)) or not np.all(np.isfinite(num / lower[:, None]))):
        return None
    cert = bound_retained(num, lower, zlo, zhi, cap[1], slack, floor)
    return cert.output, up(cert.residual_upper / scale), zlo, zhi


def edge_lower(anchor_lo, anchor_hi, wl, wh, zlo, zhi, start):
    """Lower endpoints of the three projected derivatives at each vertex."""
    count = len(wl)
    lower = np.zeros((count, count))
    for j in range(count):
        d = down(anchor_lo - anchor_hi[j])
        terms = down(np.where(d >= 0., wl[j], wh[j]) * d)
        if not np.all(np.isfinite(terms)):
            return None
        num = sum_bounds(terms[:, :start])[0]
        for i in range(start, terms.shape[1]):
            num = down(num + terms[:, i])
        lower[j] = down(num / np.where(num >= 0., zhi[j], zlo[j]))
        lower[j, j] = 0.
    return lower


def certified_mixture(query, bank, weights, width, keys, values, start):
    """Form the outward chord, best tangent and represented unscaled-tilt return."""
    cap = [float(x.max()) for x in norm_bounds(values)]
    if not 0. < cap[0] <= cap[1] < np.inf:
        return None
    outputs, errors, gaps = [], [], []
    for a, w, span in zip(bank, weights, width):
        lo, hi = scores(a, keys)
        pivot = hi[:, 0]
        wl, wh = exp_bounds(down(lo - pivot[:, None]), up(hi - pivot[:, None]))
        if not np.all(np.isfinite(wh)):
            return None
        state = mean_state(wl, wh, values, start, cap)
        if state is None:
            return None
        y, numerical, zlo, zhi = state
        f_lo = down(pivot + [log_endpoint(z, False) for z in zlo])
        f_hi = up(pivot + [log_endpoint(z, True) for z in zhi])
        delta = edge_lower(lo, hi, wl, wh, zlo, zhi, start)
        if delta is None or not np.all(np.isfinite(delta)):
            return None
        chord = sum_bounds(up(w * f_hi))[1]
        tangent = down(f_lo + sum_bounds(down(w[None] * delta))[0]).max()
        gap = max(0., float(up(chord - tangent)))
        c = float(exp_bounds(gap, gap)[1])
        if not np.isfinite(c) or c > 1.05:
            return None
        out = c * (w @ y)
        terms = w[:, None] * y
        lower = down(c * sum_bounds(down(terms).T)[0])
        upper = up(c * sum_bounds(up(terms).T)[1])
        rounding = norm_bounds(np.maximum(up(out - lower), up(upper - out)))[1]
        weighted = sum_bounds(up(w * numerical))[1]
        err = up(up(up(up(c - 1.) + tilt_radius_upper(span)) + up(c * weighted))
                 + up(rounding / cap[0]))
        if not np.isfinite(err) or up(20. * err) > 1.:
            return None
        outputs.append(out)
        errors.append(float(err))
        gaps.append(gap)
    ref = dense_reference_bounds(query, keys, values)
    independent = reference_error_bounds(np.asarray(outputs), ref)[1]
    if np.any(independent > errors):
        raise ArithmeticError("independent dense error exceeds a head's certificate")
    return max(errors), float(independent.max()), max(gaps)


def group_fields(row):
    return row["cohort"], row["prompt"], int(row["layer"])


def detail(folder, layer, bank, rows):
    with np.load(folder / f"layer_{layer:02}.npz", allow_pickle=False) as data:
        qs, all_keys, pos = expand_bf16(data["q"]), expand_bf16(data["k"]), data["query_positions"]
        start = int(pos[0])
        probes = probe_indices(start)
        values = None
        cached = {}
        for row in rows:
            p, group = int(row["position"]), int(row["group"])
            slot = p - start
            heads = slice(6 * group, 6 * group + 6)
            q, lib = qs[slot, heads], bank[heads]
            keys = np.ascontiguousarray(all_keys[:p + 1, group])
            record = dict(cohort=row["cohort"], workload=row["workload"], prompt=row["prompt"],
                          layer=layer, position=p, group=group, primary_hit=int(row["served"]),
                          pure_vertex_width_lower=best_vertex_obstruction(q, lib, keys),
                          probe_width_lower=None, support_bytes=0, historical_tail_bytes=0,
                          support_width=None, state_bytes=0, new_hit=0, certified=None,
                          independent=None, gap_upper=None)
            if record["primary_hit"]:
                yield record
                continue
            # Four same-slot calibration RULER prompts occupy columns 16..31.
            local = lib[:, 16 + slot::4]
            kl, kh = keys.min(axis=0), keys.max(axis=0)
            sides = np.where(kh == kl, 0., up(kh - kl))
            geom = residual_geometry(q, local, keys, probes, sides)
            if geom is None:
                yield record
                continue
            weights, approx, unknown, lower = geom
            record["probe_width_lower"] = float(lower.max())
            if record["probe_width_lower"] <= HULL_CUTOFF:
                seal = p // PAGE * PAGE
                if (group, seal) not in cached:
                    cached[group, seal] = build_support(keys[:seal])
                packed = cached[group, seal]
                record["support_bytes"] = sum(field.nbytes for field in packed)
                record["historical_tail_bytes"] = (p - seal) * 256
                upper = support_width(approx, unknown, packed, keys[seal:])
                record["support_width"] = float(upper.max())
                if record["support_width"] <= HULL_CUTOFF:
                    record["state_bytes"] = 6 * 4 * (VERTEX_STATE + EDGE_STATE) + 16
                    if values is None:
                        values = expand_bf16(data["v"])
                    result = certified_mixture(q, local, weights, upper, keys,
                                               np.ascontiguousarray(values[:p + 1, group]), start)
                    if result is not None:
                        record["new_hit"] = 1
                        record["certified"], record["independent"], record["gap_upper"] = result
            yield record


def key(r):
    return r["cohort"], r["prompt"], int(r["layer"]), int(r["position"]), int(r["group"])


def panel(rows, records):
    selected = [records[key(r)] for r in rows if key(r) in records]
    new = [x for x in selected if x["new_hit"]]
    feasible_vertices = [x for x in selected if x["pure_vertex_width_lower"] <= HULL_CUTOFF]
    ratios, new_ratios, append_ratios, all_append = [], [], [], []
    primary_hits = 0
    for row in rows:
        p = int(row["position"])
        dense = 512 * p
        x = records.get(key(row), {})
        read = 49152 + 512 + int(row["state_attempted"]) * PRIMARY_STATE_BYTES
        if int(row["served"]):
            primary_hits += 1
        else:
            # Each prefix's fixed 158 probes are fetched for the hull witness.
            # A later scan or fallback rereads any overlapping addresses.
            read += 158 * 256
            read += sum(x.get(field, 0) for field in
                        ("support_bytes", "historical_tail_bytes", "state_bytes"))
            if not x.get("new_hit"):
                read += dense
        ratios.append(read / dense)
        # Cold read-modify-write: read shift, masses, numerator and lower
        # edge fields; rewrite the mutable fields. Charge amortized
        # support/geometry writes separately in the record.
        spill = 192 * (VERTEX_STATE + VERTEX_STATE - 8) + 96 * 2 * EDGE_STATE
        append_ratios.append((read + spill) / dense)
        # One level's BF16 page stays staged during seal; the rest is cold.
        # Original pair storage is common to both sides of the comparison.
        all_append.append((read + spill + 49152 + 2 * (512 + 16) + 256 + 136) / dense)
        if x.get("new_hit"):
            new_ratios.append(read / dense)
    return dict(groups=len(rows), hull_survivors=len(selected), primary_hits=primary_hits,
                primary_state_attempts=sum(int(r["state_attempted"]) for r in rows),
                possible_individual_vertices=len(feasible_vertices),
                support_scans=sum(x["support_bytes"] > 0 for x in selected),
                state_reads=sum(x["state_bytes"] > 0 for x in selected),
                new_hits=len(new), total_hits=primary_hits + len(new),
                new_hit_cold_bytes_over_dense=quantiles(new_ratios) if new else None,
                max_new_hit_certified=max((x["certified"] for x in new), default=None),
                max_new_hit_independent=max((x["independent"] for x in new), default=None),
                cold_bytes_over_dense=quantiles(ratios),
                cold_with_anchor_state_append_spill_over_dense=quantiles(append_ratios),
                cold_with_modeled_append_over_dense=quantiles(all_append))


def replay(args, rows, expected_prompts):
    eligible = sorted((r for r in rows if int(r["hull32_possible"]) == 6), key=group_fields)
    layers = sorted({int(r["layer"]) for r in eligible})
    libraries, positions, prompts = calibration_libraries(args.original, layers)
    if prompts != expected_prompts or not all(p.startswith("ruler-") for p in prompts[4:]):
        raise ValueError("unexpected calibration layout")
    summaries = []
    for (cohort, prompt, layer), chunk in groupby(eligible, key=group_fields):
        root = args.original if cohort == "original" else args.follow_up
        folder = root / prompt
        start = json.loads((folder / "prompt.json").read_text())["query_positions"][0]
        bank = phase_templates(libraries[layer], positions, start)
        summaries.extend(detail(folder, layer, bank, chunk))
    with args.detail.open("wb") as f, gzip.GzipFile(fileobj=f, filename="", mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as encoded:
            writer = csv.DictWriter(encoded, fieldnames=list(summaries[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(summaries)


def self_test():
    # Identical queries and anchors give width zero. After the first zero
    # key the fixed-shift exponent exceeds binary64 range at a later key.
    p = 2049
    query = np.zeros((1, 6, 128))
    query[:, :, 0] = 1.
    bank = np.repeat(query.transpose(1, 0, 2), 32, axis=1)
    keys = np.zeros((p + 1, 1, 128))
    keys[1, 0, 0] = 8192.
    values = np.ones_like(keys)
    meta = dict(id="synthetic", workload="overflow", query_positions=[p])
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        np.savez(folder / "layer_00.npz", q=bits(query), k=bits(keys), v=bits(values),
                 query_positions=[p])
        row, = replay_layer(folder, meta, 0, bank, False)
        assert row["bank32_box_width_max"] == 0.
        assert (row["bank32_vertex"], row["state_attempted"], row["served"]) == (6, 1, 0)
        row = dict(cohort="synthetic", **row)
        ledger = folder / "primary.csv"
        with ledger.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(row))
            writer.writeheader()
            writer.writerow(row)
        rows = list(read_primary_rows(ledger))
        refined, = detail(folder, 0, bank, rows)
    historical = p * 512
    state_and_norm = 6 * 1048 + 16
    cold = historical + 49152 + 512 + state_and_norm
    primary = summarize_group(rows)
    assert primary["cold_bytes_over_dense"]["p95"] == cold / historical
    assert primary["resident_directions_bytes_over_dense"]["p95"] == (cold - 49152) / historical
    # The refinement also reaches its state read and dense fallback.
    assert refined["new_hit"] == 0 and refined["state_bytes"] == 25744
    combined_cost = cold + 158 * 256 + (p // 128) * 17408 + (p % 128) * 256 + 25744
    combined = panel(rows, {key(refined): refined})
    assert combined["cold_bytes_over_dense"]["p95"] == combined_cost / historical
    print(f"overflow fallback: {cold} primary bytes, {combined_cost} combined bytes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    modes.add_parser("self-test")
    run = modes.add_parser("run")
    for name in ("original", "follow_up"):
        run.add_argument(name, type=Path)
    pack = modes.add_parser("summarize")
    for mode in (run, pack):
        for name in ("primary", "detail", "summary"):
            mode.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.mode == "self-test":
        self_test()
        return
    rows = list(read_primary_rows(args.primary))
    manifest = json.loads(Path("artifacts/kv_decoder_trace_manifest_16k.json").read_text())
    prompts = sorted(p["id"] for p in manifest["prompts"] if p["split"] == "calibration")
    if args.mode == "run":
        replay(args, rows, prompts)
    records = {}
    strings = {"prompt", "workload", "cohort"}
    integers = {"layer", "position", "group", "primary_hit", "support_bytes",
                "historical_tail_bytes", "state_bytes", "new_hit"}
    with gzip.open(args.detail, "rt") as handle:
        for r in csv.DictReader(handle):
            rec = r.copy()
            for field, value in r.items():
                if field in integers:
                    rec[field] = int(value)
                elif field not in strings:
                    rec[field] = float(value) if value else None
            if key(rec) in records:
                raise ValueError("duplicate refinement group")
            records[key(rec)] = rec
    if set(records) != {key(r) for r in rows if int(r["hull32_possible"]) == 6}:
        raise ValueError("refinement ledger must cover each surviving group")
    panels = {f"{c}/{w}": panel([r for r in rows if (r["cohort"], r["workload"]) == (c, w)], records)
              for c, w in sorted({(r["cohort"], r["workload"]) for r in rows})}
    result = dict(numpy=np.__version__, scipy=scipy.__version__, calibration=prompts,
                  input_sha256=hashlib.sha256(args.primary.read_bytes()).hexdigest(),
                  detail_sha256=hashlib.sha256(args.detail.read_bytes()).hexdigest(),
                  total=panel(rows, records), panels=panels)
    coverage_file = Path("artifacts/kv_decoder_coverage_groups_16k.csv.gz")
    with gzip.open(coverage_file, "rt") as handle:
        hard = {key(r) for r in csv.DictReader(handle) if float(r["retention_floor"]) > .8}
    result["hard_band"] = dict(groups=len(hard),
                               vertex_hits=sum(key(r) in hard and int(r["served"]) for r in rows),
                               mixed_hits=sum(k in hard and r["new_hit"] for k, r in records.items()),
                               coverage_sha256=hashlib.sha256(coverage_file.read_bytes()).hexdigest())
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
