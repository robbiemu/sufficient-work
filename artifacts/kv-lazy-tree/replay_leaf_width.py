#!/usr/bin/env python3
"""Paired conditional candidate retrieval with pinned Li stopping levels.

The offline replay provides dense pivots and thresholds free. An oracle arm
also supplies a live-query maximum for each spatial leaf. A geometric arm
stores only an outward FP32 radius and a BF16 centroid from the sealed keys.
All reported traffic is logical requested bytes, with separate ledgers for
the flat cut and a 32-root binary refinement.
"""
import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

import replay_li_levels as li
from kv_cert_intervals import _inverse_sqrt_bounds, distance_upper, down, exp_bounds, norm_bounds, scores, up
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import f32_endpoint
from replay_kv_region_index import CHUNK, LEAF, LLOYD_STEPS, spatial_members


REVISION = "b8cfa9896a969b7dba3adb365ce7827de0de1aee"
ROOT = Path(__file__).resolve().parent
LEAVES = (32, 16, 8, 4)
KEY_BYTES = 256
MAP_BYTES_PER_ROW = 2
PACKED_HEADER = 260
ALIGNED_HEADER = 320
PACKED_BASELINE_PER_POOL_ROW = 84
OLD_HEADER = 384
PHYSICAL_TILE = 128


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def array_digest(array):
    return hashlib.sha256(array.tobytes()).hexdigest()


def split_once(keys, members):
    # Continue the historical 32-row spatial partition using the same split.
    points = keys[members]
    mean = points.mean(axis=1)
    diff = points - mean[:, None, :]
    farthest = np.einsum("nkd,nkd->nk", diff, diff).argmax(axis=1)
    direction = diff[np.arange(len(members)), farthest]
    half = members.shape[1] // 2
    for step in range(LLOYD_STEPS + 1):
        projection = np.einsum("nkd,nd->nk", points, direction)
        order = np.argsort(projection, axis=1, kind="stable")
        if step < LLOYD_STEPS:
            lower = np.take_along_axis(points, order[:, :half, None], axis=1)
            direction = mean - lower.mean(axis=1)
    return np.take_along_axis(members, order, axis=1).reshape(-1, half)


def build_index(keys):
    m = len(keys)
    assert LEAF == LEAVES[0] and m % LEAF == 0
    end = m // CHUNK * CHUNK
    tiled = np.arange(m).reshape(-1, LEAF)
    tiled[:end // LEAF] = spatial_members(keys[:end])
    partitions = {LEAF: tiled}
    for width in LEAVES[1:]:
        partitions[width] = split_once(keys, partitions[width * 2])
        ancestor = partitions[width].reshape(-1, 2 * width)
        assert np.array_equal(np.sort(ancestor, axis=1), np.sort(partitions[width * 2], axis=1))
    perm = partitions[LEAVES[-1]].ravel()
    assert np.array_equal(np.sort(perm), np.arange(m))
    index = {}
    for width in LEAVES:
        # Retain original member order for rounding centers, then use the
        # contiguous persistent order for query-independent addressing.
        blocks = keys[partitions[width]]
        centers = round_bf16(blocks.mean(axis=1))
        radii = f32_endpoint(distance_upper(blocks, centers[:, None, :]).max(1), upper=True)
        index[width] = centers, radii
    return perm, index


def ball_scores(q, centers, radii, q_norm):
    center_upper = scores(q, centers)[1]
    scale = _inverse_sqrt_bounds(q.shape[1])[1]
    radius_upper = up(up(q_norm[:, None] * radii) * scale)
    return up(center_upper + radius_upper)


def cost_snapshot(candidate, visited, sample, n, m):
    false_keys = KEY_BYTES * (int(candidate.sum()) - sample)
    sampled_keys = KEY_BYTES * sample
    tail_keys = KEY_BYTES * (n - m)
    maps = MAP_BYTES_PER_ROW * m
    packed_headers = PACKED_HEADER * visited
    aligned_headers = ALIGNED_HEADER * visited
    return {
        "candidate_rows": int(candidate.sum()),
        "headers_read": visited,
        "false_keys": false_keys,
        "sampled_keys": sampled_keys,
        "tail_keys": tail_keys,
        "map_bytes": maps,
        "packed_headers": packed_headers,
        "aligned_headers": aligned_headers,
        "packed_key_bytes": false_keys + sampled_keys + tail_keys + maps + packed_headers,
        "aligned_key_bytes": false_keys + sampled_keys + tail_keys + maps + aligned_headers,
    }


def at_level(log_w, uniforms, levels, perm, geometric_weights, n, m):
    log_u = np.log(uniforms[perm])
    shifted = (log_w[:, perm] - np.log(li.GRID[levels])[:, None]).max(0)
    sample = shifted >= log_u
    count = int(sample.sum())
    tolerance = down(li.GRID[levels, None] * uniforms[perm][None, :])
    results = {}
    visited = 0
    parent_mask = None
    ancestor_upper = None
    for width in LEAVES:
        shape = (-1, width)
        grouped = shifted.reshape(shape)
        oracle = grouped.max(1)[:, None] >= log_u.reshape(shape)
        oracle_whole = np.broadcast_to(oracle.any(1)[:, None], oracle.shape)
        sample_whole = np.broadcast_to(sample.reshape(shape).any(1)[:, None], oracle.shape)
        assert np.all(oracle.ravel() | ~sample)
        rows = {}
        oracle_count = int(oracle.sum())
        oracle_excess = KEY_BYTES * (oracle_count - count)
        rows["oracle"] = {
            "candidate_rows": oracle_count,
            "whole_leaf_rows": int(oracle_whole.sum()),
            "necessary_whole_leaf_rows": int(sample_whole.sum()),
            "false_keys": oracle_excess,
            "free_max_key_bytes": KEY_BYTES * (n - m + oracle_count),
            "max_index_bytes_for_84x_pool_budget": PACKED_BASELINE_PER_POOL_ROW * m - oracle_excess,
        }
        descendants = geometric_weights[width]
        if ancestor_upper is None:
            ancestor_upper = descendants
        else:
            ancestor_upper = np.minimum(np.repeat(ancestor_upper, 2, axis=1), descendants)
        flat = (descendants[:, :, None] >= tolerance.reshape(6, -1, width)).any(0)
        nested = (ancestor_upper[:, :, None] >= tolerance.reshape(6, -1, width)).any(0)
        headers = np.ones(len(flat), dtype=bool) if parent_mask is None else np.repeat(parent_mask, 2)
        visited += int(headers.sum())
        assert np.all(oracle <= nested) and np.all(nested <= flat)
        assert np.all(~nested | headers[:, None])
        parent_mask = nested.any(1)
        rows["flat_ball"] = cost_snapshot(flat, len(flat), count, n, m)
        rows["tree_ball"] = cost_snapshot(nested, visited, count, n, m)
        # A fully opened leaf is an optional control with its own raw read count.
        rows["flat_ball"]["whole_leaf_rows"] = int(flat.any(1).sum()) * width
        rows["tree_ball"]["whole_leaf_rows"] = int(parent_mask.sum()) * width
        results[str(width)] = rows
    for wider, narrower in zip(LEAVES, LEAVES[1:]):
        for column in ("candidate_rows", "whole_leaf_rows", "necessary_whole_leaf_rows"):
            assert results[str(narrower)]["oracle"][column] <= results[str(wider)]["oracle"][column]
    return sample, results


def read_operands(root, prompt, name, expected):
    file = root / prompt["id"] / name
    assert digest(file) == expected, file
    with np.load(file, allow_pickle=False) as f:
        assert f["query_positions"].tolist() == prompt["query_positions"]
        q, k, v = (f[key] for key in ("q", "k", "v"))
    assert q.shape == (len(prompt["query_positions"]), 12, 128)
    assert k.shape == v.shape == (prompt.get("rows", prompt.get("length")), 2, 128)
    for value in (q, k, v):
        assert value.dtype == np.dtype("<u2")
        assert np.all((value & 0x7f80) != 0x7f80)
    if "operand_sha256_le_u16" in prompt:
        layer = str(int(Path(name).stem.split("_")[-1]))
        assert {key: array_digest(value) for key, value in zip(("q", "k", "v"), (q, k, v))} == (
            prompt["operand_sha256_le_u16"][layer]
        )
    return q, k, v


def replay_query(q, keys, values, v2, n, m, seed, index):
    perm, geometry_index = index
    logits = q @ keys[:n].T / math.sqrt(128)
    pivot = logits.max(1)
    log_w = logits - pivot[:, None]
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
    uniforms = 1. - rng.random(m)
    rules = [li.stop(np.exp(row), values[:n], v2[:n], m, uniforms) for row in log_w]
    norm = norm_bounds(q)[1]
    geometry = {}
    for width, (centers, radii) in geometry_index.items():
        upper = ball_scores(q, centers, radii, norm)
        assert np.all(logits[:, perm].reshape(6, -1, width).max(2) <= upper)
        upper = up(upper - pivot[:, None])
        geometry[width] = exp_bounds(-np.inf, upper)[1]
    for epsilon in li.EPS:
        levels = np.array([rule[epsilon][0] for rule in rules])
        ordered_sample, widths = at_level(log_w, uniforms, levels, perm, geometry, n, m)
        # Match the six-head union in the pinned per-row replay.
        samples = (np.exp(log_w[:, :m]) >= li.GRID[levels, None] * uniforms).any(0)
        assert np.array_equal(samples[perm], ordered_sample)
        tile_rows = {
            layout: PHYSICAL_TILE * int(mask.reshape(-1, PHYSICAL_TILE).any(1).sum())
            for layout, mask in (("chronological", samples), ("spatial", ordered_sample))
        }
        sample = int(samples.sum())
        nodes = 0
        for width in LEAVES:
            nodes += m // width
            row = widths[str(width)]
            row["flat_index_space_aligned"] = ALIGNED_HEADER * (m // width) + MAP_BYTES_PER_ROW * m
            row["tree_index_space_aligned"] = ALIGNED_HEADER * nodes + MAP_BYTES_PER_ROW * m
        yield dict(
            n=n, pool=m, epsilon=epsilon, shifts=pivot.tolist(), levels=levels.tolist(), sampled_rows=sample,
            worst_rms_error=max(rule[epsilon][1] for rule in rules), widths=widths,
            sampled_physical_tile_rows=tile_rows,
        )


def replay(root, manifest, offsets, limit):
    for pidx, p in enumerate(manifest["prompts"][:limit]):
        tokens = np.load(root / p["id"] / "token_ids.npy", allow_pickle=False)
        assert tokens.dtype == np.dtype("<u4") and len(tokens) == p.get("rows", p.get("length"))
        if "token_ids_sha256_le_u32" in p:
            assert p["token_ids_sha256_le_u32"] == array_digest(tokens)
        else:
            assert p["token_file_sha256"] == digest(root / p["id"] / "token_ids.npy")
        print(f"verified tokens for {p['id']}", flush=True)
        for name, expected in p["layer_file_sha256"].items():
            qq, kk, vv = read_operands(root, p, name, expected)
            layer = int(Path(name).stem.split("_")[-1])
            print(f"verified operands for layer {layer:02d}", flush=True)
            for g in range(2):
                keys = li.decode(kk[:, g])
                values = li.decode(vv[:, g])
                v2 = np.einsum("ij,ij->i", values, values)
                previous_pool = -1
                for j, pos in enumerate(p["query_positions"]):
                    offset = pos - p["query_positions"][0]
                    if offset not in offsets:
                        continue
                    n = pos + 1
                    m = (n - 64) // 128 * 128
                    if m != previous_pool:
                        perm, index = build_index(keys[:m])
                        previous_pool = m
                    q = li.decode(qq[j, g * 6:g * 6 + 6])
                    seed = [7, pidx, layer, g, pos]
                    for row in replay_query(q, keys, values, v2, n, m, seed, (perm, index)):
                        yield dict(
                            workload=p["workload"], prompt=p["id"], layer=layer,
                            group=g, offset=offset, position=pos, **row,
                        )


def stats(values):
    x = np.sort(np.asarray(list(values)))
    return {
        "p50": float(x[(len(x) + 1) // 2 - 1]),
        "p95": float(x[(95 * len(x) - 1) // 100]),
        "max": float(x[-1]),
    }


def summary(rows):
    output = []
    for workload in sorted({r["workload"] for r in rows}):
        for epsilon in li.EPS:
            panel = [r for r in rows if r["workload"] == workload and r["epsilon"] == epsilon]
            caps = {}
            for width in map(str, LEAVES):
                values = [r["widths"][width] for r in panel]
                control = [v["oracle"] for v in values]
                budget_by_header = sorted(
                    (c["max_index_bytes_for_84x_pool_budget"] - MAP_BYTES_PER_ROW * r["pool"])
                    / (r["pool"] // int(width))
                    for r, c in zip(panel, control)
                )
                rank95 = (95 * len(panel) - 1) // 100
                cost = {
                    "oracle_strict_header_price_ceiling_for_95pct_below_84x_pool":
                        budget_by_header[-1 - rank95],
                    "oracle_excess_over_dense_kv": stats(c["false_keys"] / (512 * r["n"]) for r, c in zip(panel, control)),
                    "oracle_excess_with_aligned_flat_index_over_dense_kv": stats(
                        (c["false_keys"] + v["flat_index_space_aligned"]) / (512 * r["n"])
                        for r, c, v in zip(panel, control, values)
                    ),
                    "oracle_whole_leaf_excess_over_dense_kv": stats(
                        KEY_BYTES * (c["whole_leaf_rows"] - r["sampled_rows"]) / (512 * r["n"])
                        for r, c in zip(panel, control)
                    ),
                    "oracle_free_max_key_over_dense_key": stats(
                        c["free_max_key_bytes"] / (KEY_BYTES * r["n"]) for r, c in zip(panel, control)
                    ),
                    "oracle_below_scan_excess_with_aligned_flat_index": sum(
                        c["max_index_bytes_for_84x_pool_budget"] > v["flat_index_space_aligned"]
                        for c, v in zip(control, values)
                    ),
                    "oracle_reaches_scan_excess_even_with_free_side_info": sum(
                        c["max_index_bytes_for_84x_pool_budget"] <= 0 for c in control
                    ),
                    "flat_index_space_over_dense_key": stats(
                        v["flat_index_space_aligned"] / (KEY_BYTES * r["n"]) for r, v in zip(panel, values)
                    ),
                    "tree_index_space_over_dense_key": stats(
                        v["tree_index_space_aligned"] / (KEY_BYTES * r["n"]) for r, v in zip(panel, values)
                    ),
                }
                for arm in ("flat_ball", "tree_ball"):
                    costs = [v[arm] for v in values]
                    keys = ("false_keys", "sampled_keys", "tail_keys", "map_bytes", "packed_headers",
                            "aligned_headers", "packed_key_bytes", "aligned_key_bytes")
                    cost[arm + "_over_dense_key"] = {
                        k: stats(c[k] / (KEY_BYTES * r["n"]) for r, c in zip(panel, costs)) for k in keys
                    }
                caps[width] = cost
            exact_sample_key_bytes = stats(
                KEY_BYTES * (r["n"] - r["pool"] + r["sampled_rows"]) / (KEY_BYTES * r["n"])
                for r in panel
            )
            physical_tile_key_bytes = {
                layout: stats(KEY_BYTES * (r["n"] - r["pool"] + r["sampled_physical_tile_rows"][layout])
                              / (KEY_BYTES * r["n"]) for r in panel)
                for layout in ("chronological", "spatial")
            }
            output.append(dict(workload=workload, epsilon=epsilon, groups=len(panel), widths=caps,
                               exact_sample_key_bytes_over_dense_key=exact_sample_key_bytes,
                               physical_128_tile_key_bytes_over_dense_key=physical_tile_key_bytes))
    return output


def archived_summary(path):
    with gzip.open(path, "rt") as f:
        receipt = json.load(f)
    assert receipt["spatial"]
    assert receipt["manifest_sha256"] == digest(ROOT / "artifacts/kv_decoder_fresh_continuation_manifest.json")
    output = []
    for row in receipt["rows"]:
        n, m, sample_count = row["n"], row["pool"], row["sampled_rows"]
        header = OLD_HEADER * (m // LEAF)
        counts = {}
        for field in ("whole_necessary_over", "whole_maximum_over", "row_maximum_over", "ball_over"):
            additional = (row[field] * (2 * KEY_BYTES * n) - header) / KEY_BYTES
            assert abs(additional - round(additional)) < 1.e-8
            counts[field] = round(additional) + sample_count
        assert counts["ball_over"] == row["ball_rows"]
        assert sample_count <= counts["row_maximum_over"] <= counts["whole_maximum_over"]
        assert counts["whole_necessary_over"] <= counts["whole_maximum_over"] <= m
        archive = {**row, "reconstructed_candidate_rows": counts}
        output.append(archive)
    return output


def append_work():
    result = {}
    tree_nodes = 0
    for width in LEAVES:
        flat_nodes = CHUNK // width
        tree_nodes += flat_nodes
        result[str(width)] = {
            "complete_chunk_rows": CHUNK,
            "bf16_key_bytes_per_input_chunk": KEY_BYTES * CHUNK,
            "row_mapping_bytes_written": MAP_BYTES_PER_ROW * CHUNK,
            "flat_packed_headers_written_bytes": PACKED_HEADER * flat_nodes,
            "tree_packed_headers_written_bytes": PACKED_HEADER * tree_nodes,
            "flat_aligned_headers_written_bytes": ALIGNED_HEADER * flat_nodes,
            "tree_aligned_headers_written_bytes": ALIGNED_HEADER * tree_nodes,
            "split_depth": int(math.log2(CHUNK // width)),
        }
    return result


def write_receipt(path, receipt):
    with path.open("wb") as file:
        with gzip.GzipFile(filename="", fileobj=file, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as f:
                json.dump(receipt, f, separators=(",", ":"))
                f.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--manifest", type=Path, default=ROOT / "artifacts/rekv-engineering/panel/pins/manifest.json")
    parser.add_argument("--offsets", type=int, nargs="+")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    offsets = args.offsets or manifest.get("primary_offsets") or manifest["generated_query_offsets"]
    pinned = ROOT / "artifacts/kv-summary-sprint/li-spatial.json.gz"
    archived = archived_summary(pinned)
    rows = list(replay(args.captures, manifest, offsets, args.limit))
    receipt = dict(
        revision=REVISION, manifest_sha256=digest(args.manifest), pinned_li_archive_sha256=digest(pinned),
        numpy=np.__version__, offsets=offsets, summary=summary(rows), rows=rows,
        append_work_per_complete_spatial_chunk=append_work(), pinned_archive_rows=archived,
    )
    write_receipt(args.output, receipt)


if __name__ == "__main__":
    main()
