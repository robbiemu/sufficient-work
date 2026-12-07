#!/usr/bin/env python3
"""Directed chronology audit of temporal query transport on the seventh panel."""

import argparse
import gzip
import json
from pathlib import Path
from collections import defaultdict

import numpy as np

import kv_cert_intervals as cert
from replay_leaf_width import build_index, read_operands, digest, array_digest
from replay_kv_decoder_headroom import expand_bf16

from temporal_bound import (
    Snapshot,
    choose,
    geometry,
    intersect,
    mass_snapshot,
    positive_scale,
    residual,
    residual_interval,
    transport,
)


LAGS = (1, 2, 4, 8, 16)
WIDTHS = (8, 32, 128, 512, 1024, 4096, 16384)
PERIOD = (8, 16)
SCALE = np.sqrt(128.)
HERE = Path(__file__).resolve().parent


def distribution(value):
    arr = np.sort(np.asarray(value, dtype=float).ravel())
    n = arr.size
    return [float(arr[(n + 1) // 2 - 1]), float(arr[(95 * n - 1) // 100]), float(arr[-1])]


def logsum(x):
    maximum = x.max(axis=-1)
    return maximum + np.log(np.exp(x - maximum[..., None]).sum(axis=-1))


def summarize_scores(q, keys, absolute_key_maxima):
    est = (q @ keys.T) / SCALE
    lo, hi = cert._score_enclosure(q @ keys.T, np.max(np.abs(q), axis=1), absolute_key_maxima, 128)
    # Each anchor is scored only on this query's sealed immutable prefix.
    pivot = hi.max(axis=-1)
    wlo, whi = cert.exp_bounds(cert.down(lo - pivot[:, None]), cert.up(hi - pivot[:, None]))
    return est, lo, hi, wlo, whi, pivot


def region_rows(scores, end, width):
    return scores[:, :end].reshape(scores.shape[0], -1, width)


def partition(scores, perm, width, nominal):
    est, lo, hi, wlo, whi, pivot = scores
    end = len(perm) // width * width
    idx = perm[:end]
    arrays = [region_rows(a[:, idx], end, width) for a in (lo, hi, wlo, whi)]
    snap = mass_snapshot(*arrays, pivot)
    if not nominal:
        return snap
    x = region_rows(est[:, idx], end, width)
    return snap, x.max(axis=-1), logsum(x) - np.log(width)


def measure(candidate, static, true_max, true_logmean):
    if not (np.all(true_max <= candidate.maximum)
            and np.all(candidate.mean_lo <= true_logmean)
            and np.all(true_logmean <= candidate.mean_hi)):
        raise AssertionError("transport did not enclose dense regional values")
    return {
        "max_slack": distribution(candidate.maximum - true_max),
        "logmean_upper_slack": distribution(candidate.mean_hi - true_logmean),
        "logmean_lower_slack": distribution(true_logmean - candidate.mean_lo),
        "logmean_interval_width": distribution(candidate.mean_hi - candidate.mean_lo),
        "max_envelope_total_log_factor": distribution(logsum(candidate.maximum) - logsum(true_logmean)),
        "mass_total_upper_log_factor": distribution(logsum(candidate.mean_hi) - logsum(true_logmean)),
        "mass_total_lower_log_factor": distribution(logsum(true_logmean) - logsum(candidate.mean_lo)),
        "strictly_tighter_max": float(np.mean(candidate.maximum + 1e-8 < static.maximum)),
        "strictly_tighter_mass_upper": float(np.mean(candidate.mean_hi + 1e-8 < static.mean_hi)),
        "strictly_tighter_mass_lower": float(np.mean(candidate.mean_lo > static.mean_lo + 1e-8)),
    }


def use_old(snap, static, geo, q, previous, old_count, alpha, blocks):
    # Publication must follow an actual anchor query and can only cover regions
    # for which the complete immutable membership was present at that query.
    changed = residual(q, previous, alpha)
    interval = residual_interval(*changed, geo, blocks=blocks)
    moved = transport(snap, tuple(a[:, :old_count] for a in interval), alpha)
    current = Snapshot(static.maximum.copy(), static.mean_lo.copy(), static.mean_hi.copy())
    idx = slice(0, old_count)
    current.maximum[:, idx] = np.minimum(current.maximum[:, idx], moved.maximum)
    current.mean_lo[:, idx] = np.maximum(current.mean_lo[:, idx], moved.mean_lo)
    current.mean_hi[:, idx] = np.minimum(current.mean_hi[:, idx], moved.mean_hi)
    current.mean_hi[:] = np.minimum(current.mean_hi, current.maximum)
    return current, interval


def pair(q, qs, scored, mats, snap, static, geo, perm, width, j, a, arms,
         max_truth, logmean_truth):
    old_count = len(mats[a].maximum.T)
    common = len(perm) // width * width
    old_end = old_count * width
    membership = perm[:old_end]
    assert a < j and (not len(membership) or membership.max() < pools_length(scored[a]))
    alpha = np.ones(q.shape[0])
    moves = {}
    units = np.arange(0, len(alpha))
    qnorm = np.linalg.norm(q, axis=-1)
    for name in arms:
        if name.startswith("scaled"):
            scale = positive_scale(q, qs[a])
        else:
            scale = alpha
        blocks = name.endswith("blocks")
        moved, interval = use_old(mats[a], static, geo, q, qs[a], old_count, scale, blocks)
        moves[name] = moved
        if name == "ball":
            ball = interval
    # Offline exact-current and exact-residual statistics never feed a live method.
    if "ball" in arms and old_count:
        cur, clo, chi = (v[:, membership] for v in scored[j][:3])
        prev, plo, phi = (v[:, membership] for v in scored[a][:3])
        exact_delta = region_rows(cur - prev, old_end, width)
        delta_lo = region_rows(cert.down(clo - phi), old_end, width).min(axis=-1)
        delta_hi = region_rows(cert.up(chi - plo), old_end, width).max(axis=-1)
        oracle = transport(mats[a], (delta_lo, delta_hi), alpha)
        whole = intersect(choose(static, slice(0, old_count)), oracle)
        full = Snapshot(static.maximum.copy(), static.mean_lo.copy(), static.mean_hi.copy())
        full.maximum[:, :old_count] = whole.maximum
        full.mean_lo[:, :old_count] = whole.mean_lo
        full.mean_hi[:, :old_count] = np.minimum(whole.mean_hi, whole.maximum)
        moves["oracle_delta"] = full
        residual_info = {
            "query_norm_ratio": distribution(np.linalg.norm(q - qs[a], axis=-1) / qnorm),
            "scaled_query_norm_ratio": distribution(
                np.linalg.norm(q - positive_scale(q, qs[a])[:, None] * qs[a], axis=-1) / qnorm),
            "exact_spread": distribution(np.ptp(exact_delta, axis=-1)),
            "exact_maximum": distribution(exact_delta.max(axis=-1)),
            "ball_spread": distribution(ball[1][:, :old_count] - ball[0][:, :old_count]),
            "ball_excess_upper": distribution(ball[1][:, :old_count] - exact_delta.max(axis=-1)),
        }
    else:
        residual_info = {}
    row = {nm: measure(m, static, max_truth, logmean_truth) for nm, m in moves.items()}
    row["eligible_regions"] = old_count
    row["residual"] = residual_info
    return row


def pools_length(scored):
    return scored[0].shape[1]


def offsets_needed(primary):
    previous = (
        {j - lag for j in primary for lag in LAGS if 0 <= j - lag}
        | {j - k for j in primary for k in range(1, 5) if 0 <= j - k}
        | {(j - 1) // p * p for p in PERIOD for j in primary if j > 0}
    )
    return sorted(set(primary) | previous)


def paid_mask(row, name):
    item = row["sample"] if name == "sample" else row["arms"]["40"]["joint"]
    live = np.unpackbits(np.frombuffer(bytes.fromhex(item["opened_hex"]), dtype=np.uint8),
                         bitorder="little", count=row["pool"] // 2).astype(bool)
    assert int((~live).sum()) * 2 == item["omitted_rows"]
    return np.repeat(live, 2)


def snapshot_update(latest, masks, perm, width, pool, step):
    for name in latest:
        if step not in masks[name]:
            continue
        membership = perm.reshape(-1, width)
        # The row permutation is immutable and chronological in its seal.
        if masks[name][step].shape != (pool,):
            raise AssertionError("source mask has wrong pool")
        can = np.zeros_like(membership, dtype=bool)
        eligible = membership < pool
        can[eligible] = masks[name][step][membership[eligible]]
        complete = can.all(axis=-1)
        latest[name][complete] = step


def apply_harvest(latest, snaps, static, geo, q, qs, max_truth, logmean_truth, now):
    ret = {}
    for name, versions in latest.items():
        current = Snapshot(static.maximum.copy(), static.mean_lo.copy(), static.mean_hi.copy())
        for anchor in np.unique(versions[versions >= 0]):
            assert anchor < now
            region = np.flatnonzero(versions == anchor)
            sub = type(geo)(geo.centers[region], geo.radius[region], geo.block_radii[region])
            a = positive_scale(q, qs[anchor])
            cap = residual_interval(*residual(q, qs[anchor], a), sub, blocks=True)
            moved = transport(choose(snaps[anchor], region), cap, a)
            current.maximum[:, region] = np.minimum(current.maximum[:, region], moved.maximum)
            current.mean_lo[:, region] = np.maximum(current.mean_lo[:, region], moved.mean_lo)
            current.mean_hi[:, region] = np.minimum(current.mean_hi[:, region], moved.mean_hi)
        current.mean_hi[:] = np.minimum(current.mean_hi, current.maximum)
        ages = now - versions[versions >= 0]
        ret[name] = measure(current, static, max_truth, logmean_truth)
        ret[name].update(
            regions_with_snapshot=int(len(ages)),
            total_regions=len(versions),
            mean_version_age=float(np.mean(ages)) if len(ages) else None,
            oldest_version_age=int(np.max(ages)) if len(ages) else None,
            distinct_versions=len(np.unique(versions[versions >= 0])),
        )
    return ret


def metric_control(q, geo):
    arr = []
    for blocks in (False, True):
        lo, hi = residual_interval(q, np.zeros_like(q), geo, blocks=blocks)
        arr.append(Snapshot(hi, lo, hi.copy()))
    return arr


def group_replay(pair_rows, prompt, layer, group, keys, qs, offsets, paid):
    positions = np.asarray(prompt["query_positions"])
    n = positions + 1
    pools = (n - 64) // 128 * 128
    needed = offsets_needed(offsets)
    max_pool = int(pools[needed].max())
    key_abs = np.max(np.abs(keys[:max_pool]), axis=1)
    scored = {j: summarize_scores(qs[j], keys[:pools[j]], key_abs[:pools[j]]) for j in needed}
    perm, _ = build_index(keys[:max_pool])
    for m in np.unique(pools[needed]):
        if m == max_pool:
            continue
        # Permutations built at the final capture must preserve membership
        # (and region order inside complete old 1,024-row chunks). Historical
        # partial spatial chunks require independent reads of their own layout.
        prior, _ = build_index(keys[:m])
        if not np.array_equal(perm[:m], prior):
            raise ValueError("freeze 1,024-row chunks before temporal profile reuse")
    for label, order, widths in (("spatial", perm, WIDTHS),
                                 ("chronological_seals", np.arange(max_pool), (128,))):
        for width in widths:
            end_max = max_pool // width * width
            geo_all = geometry(keys[order[:end_max]].reshape(-1, width, 128))
            mats = {
                j: partition(scored[j], order[:pools[j]], width, j in offsets)
                for j in needed
            }
            snaps = {j: val[0] if j in offsets else val for j, val in mats.items()}
            latest = {k: np.full(end_max // width, -1, dtype=int) for k in paid}
            for j in offsets:
                q = qs[j]
                pool = int(pools[j])
                end = pool // width * width
                regions = end // width
                current_order = order[:end]
                geo = type(geo_all)(geo_all.centers[:regions], geo_all.radius[:regions],
                                    geo_all.block_radii[:regions])
                current, max_truth, logmean_truth = mats[j]
                static, static_blocks = metric_control(q, geo)
                row = {
                    "prompt": prompt["id"], "workload": prompt["workload"],
                    "layer": layer, "group": group, "width": width, "order": label,
                    "offset": j, "position": int(positions[j]), "n": int(n[j]), "pool": pool,
                    "regions": regions, "prefix_rows_at_width": end,
                    "static": measure(static, static, max_truth, logmean_truth),
                    "static_blocks": measure(static_blocks, static, max_truth, logmean_truth),
                    "oracle_current": measure(current, static, max_truth, logmean_truth),
                    "lag": {}, "periodic": {},
                }
                for lag in LAGS:
                    if j < lag:
                        continue
                    methods = ("ball", "scaled_blocks")
                    if lag == 1:
                        methods += ("blocks", "scaled_ball")
                    row["lag"][str(lag)] = pair(
                        q, qs, scored, snaps, current, static, geo, current_order, width, j,
                        j - lag, methods, max_truth, logmean_truth)
                if j:
                    recent = Snapshot(static.maximum.copy(), static.mean_lo.copy(),
                                      static.mean_hi.copy())
                    for a in range(max(0, j - 4), j):
                        assert a < j
                        size = snaps[a].maximum.shape[1]
                        assert current_order[:size * width].max() < pools[a]
                        scale = positive_scale(q, qs[a])
                        moved, _ = use_old(snaps[a], static, geo, q, qs[a], size, scale, True)
                        recent = intersect(recent, moved)
                    row["recent4_ideal"] = measure(recent, static, max_truth, logmean_truth)
                    for p in PERIOD:
                        a = (j - 1) // p * p
                        row["periodic"][str(p)] = pair(
                            q, qs, scored, snaps, current, static, geo, current_order, width, j,
                            a, ("scaled_blocks",), max_truth, logmean_truth)
                        row["periodic"][str(p)]["age"] = j - a
                row["harvest"] = apply_harvest(
                    {name: value[:regions] for name, value in latest.items()},
                    snaps, static, geo, q, qs, max_truth, logmean_truth, j)
                snapshot_update(latest, paid, order[:end_max], width, pool, j)
                pair_rows.append(row)
    return {
        "pool": [int(i) for i in sorted(set(pools))],
        "anchors_examined": needed,
        "all_group_offsets": list(range(len(positions))),
        "dense_periodic": {
            str(p): {
                "n_refreshes": len(range(0, len(positions), p)),
                "forced_scan_bytes_over_all_64_steps": int(sum(n[::p]) * 256),
                "dense_key_bytes_over_all_64_steps": int(sum(n) * 256),
            } for p in (1, *PERIOD)
        },
    }


def group_summary(rows):
    data = {}
    for name, seq in (
        ("static", [r["static"] for r in rows]),
        ("static_blocks", [r["static_blocks"] for r in rows]),
        ("oracle_current", [r["oracle_current"] for r in rows]),
        ("lag1_ball", [r["lag"]["1"]["ball"] for r in rows if "1" in r["lag"]]),
        ("lag1_blocks", [r["lag"]["1"]["blocks"] for r in rows if "1" in r["lag"]]),
        ("lag1_scaled_ball", [r["lag"]["1"]["scaled_ball"] for r in rows if "1" in r["lag"]]),
        ("lag1_scaled_blocks", [r["lag"]["1"]["scaled_blocks"] for r in rows if "1" in r["lag"]]),
        ("lag1_oracle_delta", [r["lag"]["1"]["oracle_delta"] for r in rows if "1" in r["lag"]]),
        ("lag2_scaled_blocks", [r["lag"]["2"]["scaled_blocks"] for r in rows if "2" in r["lag"]]),
        ("lag4_scaled_blocks", [r["lag"]["4"]["scaled_blocks"] for r in rows if "4" in r["lag"]]),
        ("lag8_scaled_blocks", [r["lag"]["8"]["scaled_blocks"] for r in rows if "8" in r["lag"]]),
        ("lag16_scaled_blocks", [r["lag"]["16"]["scaled_blocks"] for r in rows if "16" in r["lag"]]),
        ("periodic8", [r["periodic"]["8"]["scaled_blocks"] for r in rows if "8" in r["periodic"]]),
        ("periodic16", [r["periodic"]["16"]["scaled_blocks"] for r in rows if "16" in r["periodic"]]),
        ("recent4_ideal", [r["recent4_ideal"] for r in rows if "recent4_ideal" in r]),
        *[(name + "_harvest", [r["harvest"][name] for r in rows if r["offset"] and name in r["harvest"]])
          for name in ("sample", "joint")],
    ):
        if not seq:
            continue
        agg = {
            key: {
                "median_group_median": distribution([r[key][0] for r in seq])[0],
                "p95_group_p95": distribution([r[key][1] for r in seq])[1],
                "maximum": max(r[key][2] for r in seq),
            } for key in ("max_slack", "logmean_upper_slack", "logmean_interval_width",
                          "max_envelope_total_log_factor", "mass_total_upper_log_factor",
                          "mass_total_lower_log_factor")
        }
        agg["groups"] = len(seq)
        for key in ("strictly_tighter_max", "strictly_tighter_mass_upper", "strictly_tighter_mass_lower"):
            agg[key] = distribution([r[key] for r in seq])
        if "regions_with_snapshot" in seq[0]:
            agg["region_coverage"] = distribution([
                r["regions_with_snapshot"] / r["total_regions"] for r in seq
            ])
            agg["groups_with_any"] = sum(r["regions_with_snapshot"] > 0 for r in seq)
        data[name] = agg
    return data


def boundary_cases():
    # Same current n=320 before and after one 128-row seal ages out of the
    # exact window. Earlier summary only covers rows [0,128).
    old_n, new_n = 319, 320
    old_pool, new_pool = [(n - 64) // 128 * 128 for n in (old_n, new_n)]
    assert (old_pool, new_pool) == (128, 256)
    # An aggregate root formed at the new seal cannot load a profile from an
    # earlier cache version even though its first child can.
    eligible = {f"{start}+{width}": start + width <= old_pool
                for start, width in ((0, 128), (128, 128), (0, 256))}
    assert list(eligible.values()) == [True, False, False]
    return dict(old_n=old_n, new_n=new_n, old_pool=old_pool, new_pool=new_pool,
                eligible=eligible)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "paid", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--layer", type=int)
    ap.add_argument("--group", type=int)
    args = ap.parse_args()
    panel = json.loads(args.manifest.read_bytes())
    with gzip.open(args.paid, "rt") as source:
        prior = json.load(source)["rows"]
    paid = {(r["prompt"], r["layer"], r["group"], r["offset"]): r for r in prior}
    assert len(paid) == 256
    pair_rows, context = [], []
    for p in panel["prompts"][:args.limit]:
        positions = p["query_positions"]
        assert positions == list(range(positions[0], positions[0] + 64))
        tokens = np.load(args.captures / p["id"] / "token_ids.npy", allow_pickle=False)
        assert tokens.dtype == np.dtype("<u4") and len(tokens) == p["rows"]
        assert array_digest(tokens) == p["token_ids_sha256_le_u32"]
        for name, expected in p["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            if args.layer is not None and layer != args.layer:
                continue
            q, k, _ = read_operands(args.captures, p, name, expected)
            for g in range(2):
                if args.group is not None and g != args.group:
                    continue
                history = defaultdict(dict)
                for j in panel["primary_offsets"]:
                    member = paid[p["id"], layer, g, j]
                    assert member["position"] == positions[j]
                    assert member["pool"] == (positions[j] + 1 - 64) // 128 * 128
                    for arm in ("sample", "joint"):
                        history[arm][j] = paid_mask(member, arm)
                group = group_replay(
                    pair_rows, p, layer, g, expand_bf16(k[:, g]),
                    expand_bf16(q[:, g * 6:(g + 1) * 6]), panel["primary_offsets"], history)
                context.append(dict(prompt=p["id"], layer=layer, group=g, **group))
                print(f"{p['id']} layer {layer:02d} group {g}", flush=True)
    groups = defaultdict(list)
    for r in pair_rows:
        for layer, group in ((r["layer"], r["group"]), ("all", "all")):
            key = "/".join(map(str, (r["workload"], layer, group, r["order"], r["width"])))
            groups[key].append(r)
    summary = {k: group_summary(value) for k, value in groups.items()}
    metadata = {
        "numpy": np.__version__,
        "sha256": {"source": digest(Path(__file__)), "bounds": digest(HERE / "temporal_bound.py"),
                   "manifest": digest(args.manifest), "paid": digest(args.paid),
                   "directed_arithmetic": digest(Path(cert.__file__))},
        "per_version_fp32_bytes_per_six_head_region": 72,
        "per_version_BF16_direction_bytes_per_group": 1536,
        "per_version_group_id_and_position_bytes": 8,
        "sparse_latest_version_timestamp_bytes_per_region": 4,
        "BF16_center_radius_bytes_per_region": 260,
        "extra_geometry_bytes_for_four_blocks": 16,
        "first_selected_offset_is_cold": True,
        "boundary_control": boundary_cases(),
        "contexts": context,
    }
    result = dict(metadata=metadata, summary=summary, rows=pair_rows)
    with args.output.open("wb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as zipped:
            zipped.write(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


if __name__ == "__main__":
    main()
