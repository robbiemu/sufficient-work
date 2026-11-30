#!/usr/bin/env python3
"""Replay whole-prefix query interpolation, a finite vertex return, and a hull obstruction."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    _inverse_sqrt_bounds, down, exp_bounds, norm_bounds, positive_sum_bounds,
    scores, sum_bounds, up,
)
from replay_kv_anchor_sampling import choose_bank
from replay_kv_decoder_certificates import bound_retained, reduction_slack, widen_positive
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import prompts
from replay_kv_region_index import calibration_libraries, mixture, phase_templates


# This binary64 cutoff is slightly *above* log(21/19), giving the favorable
# obstruction every point that might pass the exact 1/20 test.
HULL_CUTOFF = 0.1001
VERTEX_STATE = (128 + 3) * 8
PRIMARY_STATE_BYTES = 6 * VERTEX_STATE + 16
NAMES = (
    "bank32_vertex", "four_chord", "four_chord_oracle_width", "four_chord_box",
    "hull32_possible",
)


def exact_example():
    a = np.array([-.2, .2])
    q = .05
    weights = np.array([.375, .625])
    f = np.logaddexp(a, -a)
    y = np.tanh(a)
    gap = weights @ f - np.max(f + (q - a) * y)
    output = math.exp(gap) * (weights @ y)
    return dict(gap=float(gap), radius=math.expm1(gap), output=float(output),
                dense=math.tanh(q), error=abs(float(output) - math.tanh(q)))


def box_width(diff_abs_hi, sides, width):
    """Upper bound the oscillation; the common offset never enters."""
    prod = up(diff_abs_hi * sides)
    prod = np.where((diff_abs_hi == 0) | (sides == 0), 0., prod)
    total = positive_sum_bounds(prod)[1]
    return np.where(total == 0, 0., up(total * _inverse_sqrt_bounds(width)[1]))


def unsigned_difference(x, y):
    return np.where(x == y, 0., up(np.abs(x - y)))


def tilt_radius_upper(width):
    """Bound 2*tanh(width/4) for the unscaled, represented vertex output."""
    factor = exp_bounds(down(-width / 2), up(-width / 2))[0]
    return np.where(width == 0., 0., up(up(2. * up(1. - factor)) / down(1. + factor)))


def geom_radius(gap, width):
    """Real-arithmetic diagnostic; never used for a serving acceptance."""
    eps = np.expm1(np.clip(gap, 0., np.log(2.)))
    t = np.tanh(np.maximum(0., width) / 2)
    return (eps + t) / (1. + eps * t)


def witness_lower(z, query_interval, anchor_interval):
    """A zero-sum integer witness lower-bounds every convex combination's range."""
    peak = np.max(np.abs(z))
    if not np.isfinite(peak) or peak == 0:
        return 0.
    weight = np.rint(z / peak * 65536).astype(np.int64)
    weight[int(np.argmax(np.abs(weight)))] -= weight.sum()
    l1 = int(np.abs(weight).sum())
    if not l1:
        return 0.
    if weight.sum() != 0 or l1 >= 2**52:
        raise ArithmeticError("witness failed exact centering")
    qlo, qhi = query_interval
    alo, ahi = anchor_interval
    q = sum_bounds(down(weight * np.where(weight < 0, qhi, qlo)))[0]
    a = sum_bounds(up(weight * np.where(weight < 0, alo, ahi)))[1].max()
    return max(0., float(down(down(2. * down(q - a)) / l1)))


def hull_lower(bank, qs, keys):
    """Use only a fixed subset of the historical prefix for this offline dual."""
    stop = len(keys)
    fixed = np.unique(np.r_[np.linspace(0, stop - 1, 128, dtype=int),
                            np.arange(min(16, stop)), np.arange(max(0, stop - 16), stop)])
    packed = np.vstack((bank.reshape(-1, bank.shape[-1]), qs.reshape(-1, bank.shape[-1])))
    lo, hi = scores(packed, keys[fixed])
    count = bank.shape[0] * bank.shape[1]
    n = len(fixed)
    al, ah = (x[:count].reshape(*bank.shape[:2], n) for x in (lo, hi))
    ql, qh = (x[count:].reshape(*qs.shape[:2], n) for x in (lo, hi))
    out = np.empty(qs.shape[:2])
    for h in range(bank.shape[0]):
        a = .5 * (al[h] + ah[h])
        q = .5 * (ql[:, h] + qh[:, h])
        a -= a.mean(axis=1, keepdims=True)
        q -= q.mean(axis=1, keepdims=True)
        # One unrestricted affine least-squares residual and one constrained
        # approximate residual give candidate witnesses. Only their outward
        # evaluations below determine the reported lower bound.
        q -= a[0]
        a = a - a[0]
        sol = np.linalg.lstsq(a[1:].T, q.T, rcond=1e-11)[0]
        affine_residual = q - sol.T @ a[1:]
        gram = a @ a.T
        corr = q @ a.T
        diag = np.diag(gram)
        coeff = np.zeros_like(corr)
        slot = np.arange(len(q))
        coeff[slot, (diag - 2 * corr).argmin(axis=1)] = 1.
        for _ in range(48):
            grad = coeff @ gram - corr
            to = grad.argmin(axis=1)
            away = np.where(coeff > 0., grad, -np.inf).argmax(axis=1)
            curvature = diag[to] + diag[away] - 2 * gram[to, away]
            step = np.divide(grad[slot, away] - grad[slot, to], curvature,
                             out=np.zeros(len(q)), where=curvature > 0)
            step = np.clip(step, 0., coeff[slot, away])
            coeff[slot, away] -= step
            coeff[slot, to] += step
        convex_residual = q - coeff @ a
        for s in slot:
            out[s, h] = max(witness_lower(z, (ql[s, h], qh[s, h]), (al[h], ah[h]))
                            for z in (affine_residual[s], convex_residual[s]))
    return out


def four_geometry(q, bank, logits, true, sides):
    """Binary64 geometry for a frozen four-vertex rule, including all four tangents."""
    probs = np.exp(logits - logits.max(axis=-1, keepdims=True))
    den = probs.sum(axis=-1, keepdims=True)
    probs /= den
    f = np.log(den[:, :, 0]) + logits.max(axis=-1)
    gap, oracle, box = (np.empty(len(q)) for _ in range(3))
    for h in range(len(q)):
        ids, weight, _ = mixture(q[h], bank[h])
        mixed_scores = weight @ logits[h, ids]
        chord = weight @ f[h, ids]
        tangent = f[h] + np.einsum("ji,ji->j", probs[h], mixed_scores - logits[h])
        gap[h] = max(0., chord - tangent.max())
        oracle[h] = np.ptp(true[h] - mixed_scores)
        # Each BF16 coefficient times a dyadic weight is exact in binary64.
        if len(ids) == 1:
            diff = unsigned_difference(q[h], bank[h, ids[0]])
        else:
            low, high = sum_bounds((weight[:, None] * bank[h, ids]).T)
            diff = np.maximum(np.abs(down(q[h] - high)), np.abs(up(q[h] - low)))
        box[h] = box_width(diff, sides, q.shape[1])
    return gap, oracle, box


def represented_return(anchors, q, keys, values, start, width_bound, directed):
    """Build the fixed-shift anchor state at prefill and append the local rows.

    Evaluating just the selected six columns in this offline audit gives the
    same stored fields as independent eager construction of every column.
    The resident accounting charges all columns. Avoid data-dependent rebasing.
    """
    n, width = values.shape
    low, high = scores(anchors, keys)
    # Fix one binary64 shift at the first historical token. It stays in
    # the column for every append. Absolute logits can exceed 23,000 here.
    shift = high[:, :1]
    wl, wh = exp_bounds(down(low - shift), up(high - shift))
    cap_lo, cap_hi = (float(x.max()) for x in norm_bounds(values))
    if not (0 < cap_lo <= cap_hi < np.inf) or not np.all(np.isfinite(wh)):
        if cap_lo == cap_hi == 0:
            return 0., 0., 0. if directed else None
        return None
    lower = wl[:, :start].sum(axis=1)
    upper = wh[:, :start].sum(axis=1)
    num = wl[:, :start] @ values[:start]
    for i in range(start, n):
        lower += wl[:, i]
        upper += wh[:, i]
        num += wl[:, i, None] * values[i]
    slack, floor = reduction_slack(n, n - start, width)
    zlo = widen_positive(lower, slack, floor)[0]
    zhi = widen_positive(upper, slack, floor)[1]
    scale = down(zlo * cap_lo)
    if (not np.all(np.isfinite(scale) & (scale > 0.) & np.isfinite(zhi))
            or not np.all(np.isfinite(num)) or not np.all(np.isfinite(num / lower[:, None]))):
        return None
    cert = bound_retained(num, lower, zlo, zhi, cap_hi, slack, floor)
    arithmetic = up(cert.residual_upper / scale)
    error = up(tilt_radius_upper(width_bound) + arithmetic)
    if not np.all(np.isfinite(error) & (up(20. * error) <= 1.)):
        return None
    dense_score = q @ keys.T / np.sqrt(width)
    p = np.exp(dense_score - dense_score.max(axis=1, keepdims=True))
    p /= p.sum(axis=1, keepdims=True)
    empirical = float(np.linalg.norm(cert.output - p @ values, axis=1).max()
                      / np.linalg.norm(values, axis=1).max())
    independent = None
    if directed:
        from kv_cert_reference import dense_reference_bounds, reference_error_bounds
        ref = dense_reference_bounds(q, keys, values)
        independent = float(reference_error_bounds(cert.output, ref)[1].max())
        if independent > error.max():
            raise ArithmeticError("independent dense audit exceeds prospective bound")
    return float(error.max()), empirical, independent


def replay_layer(folder, meta, layer, bank, directed):
    path = folder / f"layer_{layer:02}.npz"
    with np.load(path, allow_pickle=False) as data:
        q = expand_bf16(data["q"])
        k = expand_bf16(data["k"])
        positions = data["query_positions"]
        if list(positions) != meta["query_positions"] or list(positions) != list(
                range(int(positions[0]), int(positions[0]) + len(positions))):
            raise ValueError("unexpected query positions")
        values = None
        for group in range(k.shape[1]):
            h = slice(6 * group, 6 * group + 6)
            root = int(positions[0])
            keys = np.ascontiguousarray(k[:, group])
            qs = q[:, h]
            lib = bank[h]
            four = np.stack([a[choose_bank(a, 4)] for a in lib])
            dual = hull_lower(lib, qs, keys[:root])
            scale = np.sqrt(keys.shape[1])
            anchors = (four.reshape(-1, four.shape[-1]) @ keys.T / scale).reshape(6, 4, -1)
            true = (qs.reshape(-1, qs.shape[-1]) @ keys.T / scale).reshape(len(qs), 6, -1)
            lo, hi = keys[:root].min(axis=0), keys[:root].max(axis=0)
            for s, p in enumerate(map(int, positions)):
                # A boundary anchor stays fixed at all four calls. The local
                # pair is folded into both the summaries and the score box.
                lo = np.minimum(lo, keys[p])
                hi = np.maximum(hi, keys[p])
                sides = np.where(hi == lo, 0., up(hi - lo))
                widths = box_width(unsigned_difference(qs[s, :, None], lib),
                                   sides, keys.shape[1])
                chosen = widths.argmin(axis=1)
                width = np.min(widths, axis=1)
                vertex = tilt_radius_upper(width)
                gap, oracle, box = four_geometry(qs[s], four, anchors[:, :, :p+1],
                                                  true[s, :, :p+1], sides)
                diag = (geom_radius(gap, 0.), geom_radius(gap, oracle), geom_radius(gap, box))
                count = [int(np.count_nonzero(up(20. * vertex) <= 1.))]
                count += [int(np.count_nonzero(x <= .05)) for x in diag]
                count.append(int(np.count_nonzero(dual[s] <= HULL_CUTOFF)))
                if np.any(dual[s] > oracle + 1e-7):
                    raise ArithmeticError("a hull lower bound exceeds an explicit mixture")
                cert = None
                state_attempted = count[0] == 6
                if state_attempted:
                    if values is None:
                        values = expand_bf16(data["v"])
                    cert = represented_return(lib[np.arange(6), chosen], qs[s], keys[:p+1],
                                              np.ascontiguousarray(values[:p+1, group]), root,
                                              width, directed and s == group == 0)
                record = dict(prompt=meta["id"], workload=meta["workload"], layer=layer,
                              position=p, group=group, **dict(zip(NAMES, count)),
                              four_gap_max=float(gap.max()), four_oracle_width_max=float(oracle.max()),
                              four_box_width_max=float(box.max()), bank32_box_width_max=float(width.max()),
                              hull32_width_lower_max=float(dual[s].max()),
                              exact_vertex_heads=int(np.count_nonzero(width == 0.)),
                              served=int(cert is not None), certified=None, observed=None,
                              independent=None, state_attempted=int(state_attempted))
                if cert is not None:
                    record["certified"], record["observed"], record["independent"] = cert
                yield record


def run(args):
    layers = args.layer or list(range(28))
    libraries, origins, calibration = calibration_libraries(args.original, layers)
    if len(calibration) != 8 or any(lib.shape != (12, 32, 128) for lib in libraries.values()):
        raise ValueError("the pinned original 8-prompt calibration bank is required")
    writer = None
    with args.output.open("w", newline="") as handle:
        for folder, meta in prompts(args.traces, "evaluation"):
            if args.prompt and meta["id"] not in args.prompt:
                continue
            original = int(meta["query_positions"][0])
            for layer in layers:
                bank = phase_templates(libraries[layer], origins, original)
                for row in replay_layer(folder, meta, layer, bank,
                                        (meta["id"], layer) == (args.directed_prompt, 0)):
                    row = dict(cohort=args.cohort, **row)
                    if writer is None:
                        writer = csv.DictWriter(handle, fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
            handle.flush()
            print(meta["id"], flush=True)
    if writer is None:
        raise ValueError("no matching evaluation groups")


def quantiles(values):
    x = np.asarray(values)
    return {k: float(np.sort(x)[math.ceil(f * len(x)) - 1])
            for k, f in (("min", 1 / len(x)), ("p50", .5), ("p95", .95), ("max", 1.))}


def read_primary_rows(filename):
    handle = (gzip.open(filename, "rt", newline="") if filename.suffix == ".gz"
              else filename.open(newline=""))
    with handle:
        for row in csv.DictReader(handle):
            # In the original ledger bank32_vertex counted geometry passes,
            # and all six passing unconditionally dispatched the state read.
            passes = int(row["bank32_vertex"])
            expected = str(int(passes == 6))
            attempted = row.setdefault("state_attempted", expected)
            if (not 0 <= passes <= 6 or attempted != expected
                    or row["served"] not in ("0", "1") or int(row["served"]) > int(attempted)):
                raise ValueError("inconsistent vertex geometry, state attempt or service outcome")
            yield row


def summarize_group(rows):
    stats = dict(groups=len(rows), heads=6 * len(rows), prompts=len({r["prompt"] for r in rows}))
    for name in NAMES:
        counts = [int(r[name]) for r in rows]
        stats[name] = dict(heads=sum(counts), six_head_groups=counts.count(6),
                           passing_head_histogram=np.bincount(counts, minlength=7).tolist())
    stats["exact_vertex"] = dict(heads=sum(int(r["exact_vertex_heads"]) for r in rows),
                                 groups=sum(r["exact_vertex_heads"] == "6" for r in rows))
    served = [r for r in rows if r["served"] == "1"]
    stats["state_attempts"] = sum(int(r["state_attempted"]) for r in rows)
    stats["served"] = len(served)
    stats["served_by_layer"] = {k: sum(r["layer"] == k for r in served)
                                for k in sorted({r["layer"] for r in served}, key=int)}
    possible = [r for r in rows if r["hull32_possible"] == "6"]
    stats["hull32_possible_by_layer"] = {k: sum(r["layer"] == k for r in possible)
                                         for k in sorted({r["layer"] for r in possible}, key=int)}
    for key in ("certified", "observed", "independent"):
        values = [float(r[key]) for r in served if r[key]]
        stats[key] = dict(count=len(values), max=max(values)) if values else dict(count=0)
    for key in ("four_gap_max", "four_oracle_width_max", "four_box_width_max",
                "bank32_box_width_max", "hull32_width_lower_max"):
        stats[key] = quantiles([float(r[key]) for r in rows])
    cold, warm, hits = [], [], []
    for row in rows:
        historical = 512 * int(row["position"])
        served = int(row["served"])
        extra = int(row["state_attempted"]) * PRIMARY_STATE_BYTES + (1 - served) * historical
        cold.append((49152 + 512 + extra) / historical)
        warm.append((512 + extra) / historical)
        if served:
            hits.append((49152 + 512 + extra) / historical)
    stats["cold_bytes_over_dense"] = quantiles(cold)
    stats["resident_directions_bytes_over_dense"] = quantiles(warm)
    stats["hits_cold_bytes_over_dense"] = quantiles(hits) if hits else None
    return stats


def summarize(args):
    rows = []
    for filename in args.input:
        rows.extend(read_primary_rows(filename))
    rows.sort(key=lambda r: (r["cohort"], r["workload"], r["prompt"], int(r["layer"]),
                             int(r["position"]), int(r["group"])))
    if len(rows) != len({(r["cohort"], r["prompt"], r["layer"], r["position"], r["group"])
                         for r in rows}):
        raise ValueError("duplicate evaluation group")
    with args.ledger.open("wb") as fh, gzip.GzipFile(filename="", fileobj=fh, mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf-8", newline="") as encoded:
            writer = csv.DictWriter(encoded, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    result = dict(schema=2, numpy=np.__version__, example=exact_example(), hull_cutoff=HULL_CUTOFF,
                  ledger_sha256=hashlib.sha256(args.ledger.read_bytes()).hexdigest(),
                  manifest_sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in (
                      Path("artifacts/kv_decoder_trace_manifest_16k.json"),
                      Path("artifacts/kv_decoder_trace_manifest_16k_follow_up.json"))},
                  calibration_bank="original eight prompts, 32 rephased vectors per query head",
                  global_stats=summarize_group(rows), panels={})
    for c, w in sorted({(r["cohort"], r["workload"]) for r in rows}):
        result["panels"][f"{c}/{w}"] = summarize_group([r for r in rows
                                                        if (r["cohort"], r["workload"]) == (c, w)])
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def self_test():
    example = exact_example()
    assert .03004 < example["radius"] < .03006 and .00086 < example["error"] < .00088
    for width in (.001, .2, 1., 3.):
        ratio, tilt = np.exp(width), np.tanh(width / 2)
        for error in (0., .03, .4):
            factor = (1. - tilt**2) / (1. + tilt * error)**2
            lowest = np.sqrt(factor / ratio)
            likelihood = np.array([lowest, ratio * lowest])
            p = (likelihood[1] - 1.) / np.ptp(likelihood)
            attained = np.array([p, 1. - p]) @ np.abs(likelihood - factor) + factor * error
            np.testing.assert_allclose(attained, (tilt + error) / (1. + tilt * error), atol=1e-12)
    # The local pair changes the geometry even with a constant historical key.
    a = np.array([[0., 0.]])
    q = np.array([[0., .0625]])
    v = np.array([[1., 0.], [-1., 0.], [0., 1.]])
    k = np.array([[2., 0.], [2., 0.], [2., 1.]])
    width = box_width(unsigned_difference(q, a), np.ptp(k, axis=0), 2)
    checked = represented_return(a, q, k, v, 2, width, True)
    assert checked and 0 < checked[2] < checked[0] < .05
    # Constant score offsets allow exact transfer of the unscaled mean.
    np.testing.assert_array_equal(box_width(unsigned_difference(q, a), np.zeros(2), 2), 0.)
    # A signed separating witness yields a lower bound for a full segment.
    ks = np.array([[0., 0.], [1., 0.], [0., 1.], [-1., 0.], [0., -1.]])
    anchors = np.array([[[0., -1.], [0., 1.]]])
    qs = np.array([[[1., 0.]], [[0., 0.]]])
    obstruction = hull_lower(anchors, qs, ks)
    assert 1.41 < obstruction[0, 0] <= np.sqrt(2.) and obstruction[1, 0] == 0.
    print(json.dumps(dict(example=example, finite_return=checked, hull=obstruction.tolist())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("self-test")
    run_p = sub.add_parser("run")
    run_p.add_argument("original", type=Path)
    run_p.add_argument("traces", type=Path)
    run_p.add_argument("cohort", choices=["original", "follow-up"])
    run_p.add_argument("output", type=Path)
    run_p.add_argument("--prompt", action="append")
    run_p.add_argument("--layer", action="append", type=int)
    run_p.add_argument("--directed-prompt")
    pack = sub.add_parser("summarize")
    pack.add_argument("input", type=Path, nargs="+")
    pack.add_argument("--ledger", type=Path, required=True)
    pack.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "self-test":
        self_test()
    elif args.mode == "run":
        run(args)
    else:
        summarize(args)


if __name__ == "__main__":
    main()
