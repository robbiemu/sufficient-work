#!/usr/bin/env python3
"""Test two cheap diagonal directional metrics and causal lexical-anchor availability."""

import argparse
import gzip
import json
from pathlib import Path
from collections import defaultdict

import numpy as np

import kv_cert_intervals as cert
from replay_kv_decoder_headroom import expand_bf16
from replay_leaf_width import build_index, read_operands, digest, array_digest
from replay_kv_decoder_certificates import f32_endpoint
from temporal_bound import Snapshot, geometry, intersect, positive_scale, residual
from temporal_bound import residual_interval, transport
from replay_temporal import distribution, summarize_scores, partition, measure


WIDTHS = (8, 32, 128, 1024, 16384)
HERE = Path(__file__).resolve().parent


def metric_setup(first_seal):
    # Quantize RMS-relative scales to exact powers of two before use.
    # The first completed 128-row seal is available before every evaluated q.
    dev = np.std(first_seal, axis=0)
    ref = np.median(dev)
    if ref <= 0.:
        raise ValueError("expected positive median standard deviation")
    x = np.log2(np.maximum(dev, ref / 256.) / ref)
    return {str(z): np.clip(np.rint(z * x), -8, 8).astype(np.int8) for z in (0.5, 1.0)}


def directional_residual(q, error, geo, exponent, scaled_radius):
    # Power-of-two rescaling preserves exact BF16 and its dyadic difference.
    lo, hi = cert.scores(q, geo.centers)
    err_lo, err_hi = cert.scores(error, geo.centers)
    mag = cert.up(np.abs(q) + np.abs(error)) if np.any(error) else np.abs(q)
    scaled_norm = cert.norm_bounds(np.ldexp(mag, exponent))[1]
    rad = cert.up(cert.up(scaled_norm[:, None] * scaled_radius) * cert._inverse_sqrt_bounds(128)[1])
    return cert.down(cert.down(lo + err_lo) - rad), cert.up(cert.up(hi + err_hi) + rad)


def metric_interval(multiple, geo, metrics, radii, exponents):
    geo_lo, geo_hi = residual_interval(*multiple, geo)
    for m in metrics:
        lo, hi = directional_residual(*multiple, geo, exponents[m], radii[m])
        geo_lo, geo_hi = np.maximum(lo, geo_lo), np.minimum(hi, geo_hi)
    return geo_lo, geo_hi


def mix_width(ordered_k, geo, exponent):
    transformed = np.ldexp(ordered_k, -exponent)
    centers = np.ldexp(geo.centers, -exponent)
    radius = cert.distance_upper(transformed, centers[:, None, :]).max(axis=1)
    return f32_endpoint(radius, upper=True)


def rowwise(q, static, both, geo, width, snaps, qs, j, prev, metrics, radii, exponents):
    if prev is None:
        return static
    assert prev < j
    alpha = positive_scale(q, qs[prev])
    d = residual(q, qs[prev], alpha)
    if both:
        caps = metric_interval(d, geo, metrics, radii, exponents)
    else:
        caps = residual_interval(*d, geo)
    moved = transport(snaps[prev], caps, alpha)
    moved.mean_hi[:] = np.minimum(moved.mean_hi, moved.maximum)
    return intersect(static, moved)


def group_rows(keys, qs, pools, primary, tokens, identity):
    # Compare the directional refinements on the immutable prefix visible
    # at every capture offset. New seals are separately tested in the core replay.
    m = int(pools.min())
    key_max = np.max(np.abs(keys[:m]), axis=1)
    perm, _ = build_index(keys[:m])
    stamps = {}
    latest = {}
    for step, tok in enumerate(tokens):
        if step in primary:
            stamps[step] = latest.get(int(tok))
        latest[int(tok)] = step
    needed = (set(primary) | {j - 1 for j in primary if j}
              | {p for p in stamps.values() if p is not None})
    score = {j: summarize_scores(qs[j], keys[:m], key_max) for j in needed}
    exponents = metric_setup(keys[:128])
    for name, order, widths in (("spatial", perm, WIDTHS),
                                 ("chronological_seals", np.arange(m), (128,))):
        for width in widths:
            region_count = len(order) // width
            blocks = keys[order[:region_count * width]].reshape(region_count, width, 128)
            geo = geometry(blocks)
            radii = {label: mix_width(blocks, geo, e) for label, e in exponents.items()}
            snapshots = {j: partition(score[j], order, width, True) for j in needed}
            snaps = {key: val[0] for key, val in snapshots.items()}
            for j in primary:
                q, error = qs[j], np.zeros_like(qs[j])
                _, max_observed, lm_observed = snapshots[j]
                lb, ub = residual_interval(q, error, geo)
                ball = Snapshot(ub, lb, ub.copy())
                fields = {"static": measure(ball, ball, max_observed, lm_observed)}
                variants = ("0.5", "1.0", "both")
                for metric in variants:
                    use = tuple(exponents) if metric == "both" else (metric,)
                    ll, uu = metric_interval((q, error), geo, use, radii, exponents)
                    static = Snapshot(uu, ll, uu.copy())
                    fields[f"static_diag{metric}"] = measure(static, ball, max_observed, lm_observed)
                    if not j:
                        continue
                    plain = rowwise(q, ball, False, geo, width, snaps, qs, j, j-1, use, radii, exponents)
                    fields["lag1_scaled_ball"] = measure(plain, ball, max_observed, lm_observed)
                    moved = rowwise(q, static, True, geo, width, snaps, qs, j, j-1, use, radii, exponents)
                    fields[f"lag1_scaled_diag{metric}"] = measure(moved, static, max_observed, lm_observed)
                    if metric == "0.5" and stamps[j] is not None:
                        anchor = stamps[j]
                        lexical = rowwise(q, static, True, geo, width, snaps, qs, j, anchor, use, radii, exponents)
                        fields["past_same_token"] = measure(lexical, static, max_observed, lm_observed)
                row = dict(**identity, layout=name, width=width, offset=j, measures=fields,
                           common_pool=m, current_pool=int(pools[j]))
                if stamps[j] is not None:
                    a = stamps[j]
                    row["same_token_lag"] = j - a
                    row["same_token_anchor_is_primary"] = a in primary
                    row["same_token_query_norm_ratio"] = distribution(
                        np.linalg.norm(q - qs[a], axis=1) / np.linalg.norm(q, axis=1))
                yield row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--group", type=int)
    ap.add_argument("--layer", type=int)
    a = ap.parse_args()
    manifest = json.loads(a.manifest.read_bytes())
    rows = []
    for p in manifest["prompts"][:a.limit]:
        words = np.load(a.captures / p["id"] / "token_ids.npy", allow_pickle=False)
        assert array_digest(words) == p["token_ids_sha256_le_u32"]
        qs = p["query_positions"]
        pools = (np.asarray(qs) + 1 - 64) // 128 * 128
        for fname, hash_ in p["layer_file_sha256"].items():
            layer = int(Path(fname).stem.split("_")[-1])
            if a.layer is not None and a.layer != layer:
                continue
            q, k, _ = read_operands(a.captures, p, fname, hash_)
            for g in range(2):
                if a.group is not None and a.group != g:
                    continue
                ident = dict(prompt=p["id"], workload=p["workload"], layer=layer, group=g)
                rows.extend(group_rows(expand_bf16(k[:,g]), expand_bf16(q[:,6*g:6*(g+1)]),
                                       pools, manifest["primary_offsets"], words[qs], ident))
                print(p["id"], layer, g, flush=True)
    out = dict(rows=rows, sha256=dict(source=digest(Path(__file__)), manifest=digest(a.manifest),
            transport=digest(HERE / "temporal_bound.py"), replay=digest(HERE / "replay_temporal.py")),
               diagonal_metric_bytes_per_node=4, diagonal_exponent_bytes_per_group=128,
               diagonal_weights_calibration_seal_rows=128)
    with a.output.open("wb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as stream:
            stream.write(json.dumps(out, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


if __name__ == "__main__":
    main()
