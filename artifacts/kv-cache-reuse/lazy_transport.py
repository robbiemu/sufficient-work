#!/usr/bin/env python3
"""Paired dyadic hierarchy ledger for static and previous-query score bounds."""
import argparse
from dataclasses import dataclass
import gzip
import io
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import _inverse_sqrt_bounds, box_scores, distance_upper, down, exp_bounds, norm_bounds, scores, up
from kv_region_tree import parent_balls, round_bf16
from replay_kv_decoder_certificates import f32_endpoint
from replay_leaf_width import read_operands, stats
from replay_join import key_order, sha
import replay_li_levels as li


KEY_BYTES = 256
LINE = 128
TILE = 128
HEADS = 6
WINDOW = 64


@dataclass(frozen=True)
class Layer:
    width: int
    center: np.ndarray
    radius: np.ndarray
    last_member: np.ndarray
    corner_lo: np.ndarray
    corner_hi: np.ndarray


def geometry(keys, order, width):
    ordered = keys[order]
    tiles = ordered.reshape(-1, width, ordered.shape[-1])
    centers = round_bf16(tiles.mean(1))
    radius = f32_endpoint(distance_upper(tiles, centers[:, None, :]).max(1), upper=True)
    last_member = order.reshape(-1, width).max(1)
    layers = []
    while len(ordered) >= width:
        n = len(ordered) // width
        tiles = ordered[:n * width].reshape(n, width, ordered.shape[-1])
        layers.append(Layer(width, centers, radius, last_member, tiles.min(1), tiles.max(1)))
        parents = (n // 2) * 2
        if not parents:
            break
        centers, radius = parent_balls(centers[:parents].reshape(-1, 2, ordered.shape[-1]),
                                       radius[:parents].reshape(-1, 2))
        last_member = last_member[:parents].reshape(-1, 2).max(1)
        width *= 2
    return layers


def ball_scores(q, layer, rounding):
    scale = _inverse_sqrt_bounds(q.shape[-1])[1]
    center_error = up(up(rounding[:, None] * norm_bounds(layer.center)[1]) * scale)
    center = up(scores(q, layer.center)[1] + center_error)
    rad = up(up(up(norm_bounds(q)[1] + rounding)[:, None] * layer.radius) * scale)
    return up(center + rad)


def max_by_region(values, layer):
    n, width = len(layer.center), layer.width
    return values[:, :n * width].reshape(HEADS, n, width).max(2)


def inherits(raw):
    out = [a.copy() for a in raw]
    for level in range(len(out) - 1, 0, -1):
        n = 2 * out[level].shape[1]
        out[level - 1][:, :n] = np.minimum(out[level - 1][:, :n], out[level].repeat(2, axis=1))
    return out


def bounds(q, layers, exact, anchors, boxes):
    static = [ball_scores(q, p, np.zeros(HEADS)) for p in layers]
    results = {"static_ball": inherits(static),
               "exact_max": inherits([max_by_region(exact, layer) for layer in layers])}
    if boxes:
        results["static_box"] = inherits([
            np.minimum(s, box_scores(q, layer.corner_lo, layer.corner_hi)[1][1])
            for s, layer in zip(static, layers)
        ])
    for name, (old_q, old_upper) in anchors.items():
        delta = q - old_q
        error = np.where(q == old_q, 0., up(np.maximum(delta - down(delta), up(delta) - delta)))
        rounding = norm_bounds(error)[1]
        ball, boxed = [], []
        for s, layer in zip(static, layers):
            perturbation = ball_scores(delta, layer, rounding)
            previous = max_by_region(old_upper, layer)
            ball.append(np.minimum(s, up(previous + perturbation)))
            if boxes:
                corner_norm = norm_bounds(np.maximum(np.abs(layer.corner_lo), np.abs(layer.corner_hi)))[1]
                box = box_scores(delta, layer.corner_lo, layer.corner_hi)[1][1]
                scale = _inverse_sqrt_bounds(q.shape[1])[1]
                box = up(box + up(up(rounding[:, None] * corner_norm) * scale))
                box_cap = box_scores(q, layer.corner_lo, layer.corner_hi)[1][1]
                boxed.append(np.minimum(np.minimum(s, box_cap), up(previous + np.minimum(perturbation, box))))
        results[name] = inherits(ball)
        if boxes:
            results[name + "_box"] = inherits(boxed)
    return results


def roots(layers):
    result = {}
    for level, layer in enumerate(layers):
        count = len(layer.center)
        covered = (2 * len(layers[level + 1].center)) if level + 1 < len(layers) else 0
        result[level] = np.arange(count) >= covered
    return result


def gate(hits, roots_of_level):
    """Return paid headers and passed nodes for a dyadic predicate."""
    blank = np.zeros((0,), dtype=bool)
    fetched, passed = [blank] * len(hits), [blank] * len(hits)
    for level in range(len(hits) - 1, -1, -1):
        needed = roots_of_level[level].copy()
        if level + 1 < len(hits):
            children = passed[level + 1].repeat(2)
            needed[:len(children)] |= children
        fetched[level] = needed
        passed[level] = needed & hits[level]
    return fetched, passed


def sample_attempts(layers, caps, draw, tau, pivot_lo, root_nodes):
    denomin = down(tau[:, None])
    cutoff = []
    for cap in caps:
        # Weights normalized by the exact maximum never exceed one.
        top = np.minimum(0., up(cap - pivot_lo[:, None]))
        upper = exp_bounds(top, top)[1]
        cutoff.append(np.minimum(1., up(upper / denomin)).max(0))
    hits = [draw[:len(p.center) * p.width].reshape(-1, p.width).min(1) <= cutoff[i]
            for i, p in enumerate(layers)]
    return gate(hits, root_nodes), cutoff


def prices(layers, caps, u, tau, pivot_lo, truth, tail, ordered, transport, boxes):
    root_nodes = roots(layers)
    pivot_gate, pivot_expand = gate([(cap >= pivot_lo[:, None]).any(0) for cap in caps], root_nodes)
    (sample_gate, sample_expand), limits = sample_attempts(layers, caps, u, tau, pivot_lo, root_nodes)
    paid_headers = [a | b for a, b in zip(pivot_gate, sample_gate)]
    visited = int(sum(np.count_nonzero(p) for p in paid_headers))
    split_nodes = int(sum(np.count_nonzero(p) for p in sample_expand[1:]))
    width = layers[0].width
    sample_raw = (u <= limits[0].repeat(width)) & sample_expand[0].repeat(width)
    pivot_raw = pivot_expand[0].repeat(width)
    needed = sample_raw | pivot_raw
    assert np.all(needed | ~truth)
    rows = int(needed.sum())
    tiles = int(needed.reshape(-1, TILE).any(1).sum())
    truth_tiles = int(truth.reshape(-1, TILE).any(1).sum())
    requested_leaf = int((sample_expand[0] | pivot_expand[0]).sum())
    # Model either logical records or distinct line reads over one aligned
    # header per node. Member maps are paid only for opened spatial leaves.
    size = 260 + (24 if transport else 0) + (512 if boxes else 0)
    per_header = LINE * math.ceil(size / LINE)
    map_bytes = 2 * requested_leaf * width if ordered else 0
    anchor_vector = 2 * 128 * HEADS if transport else 0
    logical_header = visited * size + map_bytes + anchor_vector
    aligned_header = visited * per_header + (LINE * requested_leaf if ordered else 0) + anchor_vector
    oracle_header_floor = visited * 4 * HEADS + map_bytes
    state_nodes = int(sum(np.count_nonzero(p) for p in sample_gate))
    return {
        "headers_read": visited, "split_nodes": split_nodes, "lazy_node_states": state_nodes,
        "root_clocks": int(sum(np.count_nonzero(p) for p in root_nodes.values())),
        "individual_marks_exposed": int(sample_raw.sum()), "rows_exact": rows,
        "false_candidates": int((needed & ~truth).sum()), "raw_pivot_rows": int(pivot_raw.sum()),
        "true_value_rows": int(truth.sum()), "tiles_exact": tiles, "oracle_true_sample_tiles": truth_tiles,
        "tail_rows": tail, "pool_rows": len(u), "query_header_mac_lower": visited * HEADS * 128 * (2 if transport else 1),
        "key_logical": KEY_BYTES * (rows + tail) + logical_header,
        "key_aligned": KEY_BYTES * (rows + tail) + aligned_header,
        "full_tile_key_aligned": KEY_BYTES * (tiles * TILE + tail) + aligned_header,
        "oracle_scale_ideal_header_key": KEY_BYTES * (rows + tail) + oracle_header_floor,
        "packed_exp_sign_tiles_skipped": len(u)//TILE - tiles,
        "header_bytes_logical": logical_header, "header_bytes_aligned": aligned_header,
        "max_possible_ancestor_bytes_per_pool_row": max(0., (84 * len(u) -
            KEY_BYTES * (rows - int(truth.sum()))) / max(1, visited)),
    }


def exact_old(q, keys, old_n):
    k = min(old_n, len(keys))
    out = np.full((HEADS, len(keys)), np.inf)
    out[:, :k] = scores(q, keys[:k])[1]
    return out


def replay(args, old):
    manifest = json.loads(args.manifest.read_bytes())
    wanted_offsets = args.offset if args.offset is not None else manifest["primary_offsets"]
    rows = []
    for pidx, prompt in enumerate(manifest["prompts"]):
        if args.prompt and prompt["id"] not in args.prompt:
            continue
        for name, digest in prompt["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            if args.layer is not None and layer not in args.layer:
                continue
            qq, kk, _ = read_operands(args.captures, prompt, name, digest)
            for g in range(2):
                keys = li.decode(kk[:, g])
                heads = li.decode(qq[:, HEADS * g:HEADS * (g + 1)])
                prepared, anchored = {}, {}
                for offset in wanted_offsets:
                    pos = prompt["query_positions"][offset]
                    key = (prompt["id"], layer, g, pos)
                    r = old[key]
                    n, m = r["n"], r["pool"]
                    stage = r["methods"]["first_entry"]
                    assert not stage["fallback"]
                    q = heads[offset]
                    tau = li.GRID[stage["levels"]]
                    exact_score = q @ keys[:n].T / math.sqrt(q.shape[1])
                    weight = np.exp(exact_score - exact_score.max(1, keepdims=True))
                    exact_up = scores(q, keys[:n])
                    marks = 1. - np.random.default_rng(np.random.SeedSequence([7, pidx, layer, g, pos])).random(m)
                    truth = (weight[:, :m] >= tau[:, None] * marks).any(0)
                    assert int(truth.sum()) == stage["sampled_rows"]
                    modes = {}
                    for ordering in args.orders:
                        order_key = (m, ordering, "order")
                        if order_key not in prepared:
                            prepared[order_key] = key_order(keys[:m]) if ordering == "spatial" else np.arange(m)
                        perm = prepared[order_key]
                        anchors = {}
                        for tag, a in (("lag1", offset - 1), ("frozen_first", 0 if offset > 0 else -1)):
                            if a < 0:
                                continue
                            identity = (m, a)
                            if identity not in anchored:
                                anchored[identity] = exact_old(heads[a], keys[:m], prompt["query_positions"][a] + 1)
                            anchors[tag] = heads[a], anchored[identity][:, perm]
                        for width in args.width:
                            index_key = (m, ordering, width)
                            if index_key not in prepared:
                                prepared[index_key] = geometry(keys[:m], perm, width)
                            indexes = prepared[index_key]
                            for name_of, bound in bounds(q, indexes, exact_up[1][:, perm], anchors, args.boxes).items():
                                mode = f"{ordering}/{width}/{name_of}"
                                modes[mode] = prices(indexes, bound, marks[perm], tau, exact_up[0].max(1),
                                    truth[perm], n-m, ordering == "spatial", name_of.removesuffix("_box") in anchors,
                                    name_of.endswith("_box"))
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                                     group=g, offset=offset, position=pos, n=n, pool=m, modes=modes))
            print(prompt["id"], layer, flush=True)
    return rows


def summarize(rows):
    out = {}
    modes = sorted({name for r in rows for name in r["modes"]})
    for workload in sorted({r["workload"] for r in rows}):
        out[workload] = {}
        for name in modes:
            curr = [r for r in rows if r["workload"] == workload and name in r["modes"]]
            if not curr:
                continue
            summary = {"calls": len(curr)}
            for key in ("headers_read", "rows_exact", "false_candidates", "tiles_exact", "oracle_true_sample_tiles",
                        "packed_exp_sign_tiles_skipped", "individual_marks_exposed", "lazy_node_states",
                        "key_logical", "key_aligned", "full_tile_key_aligned", "oracle_scale_ideal_header_key"):
                vals = [r["modes"][name][key] for r in curr]
                summary[key] = stats(vals)
            summary["cold_key_ratio_to_dense"] = stats(r["modes"][name]["key_aligned"]/(KEY_BYTES*r["n"]) for r in curr)
            summary["cold_tile_ratio_to_dense"] = stats(r["modes"][name]["full_tile_key_aligned"]/(KEY_BYTES*r["n"]) for r in curr)
            summary["excess_B_per_pool_row"] = stats((r["modes"][name]["key_aligned"] -
                KEY_BYTES*(r["modes"][name]["true_value_rows"] + r["n"] - r["pool"]))/r["pool"] for r in curr)
            out[workload][name] = summary
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "stops", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--prompt", nargs="+")
    p.add_argument("--layer", nargs="+", type=int)
    p.add_argument("--offset", nargs="+", type=int)
    p.add_argument("--width", nargs="+", type=int, default=[32, 128])
    p.add_argument("--orders", nargs="+", choices=["chronological", "spatial"], default=["chronological", "spatial"])
    p.add_argument("--boxes", action="store_true")
    args = p.parse_args()
    with gzip.open(args.stops, "rt") as stream:
        old = {(r["prompt"], r["layer"], r["group"], r["position"]): r for r in json.load(stream)["rows"]}
    rows = replay(args, old)
    body = {"source": sha(Path(__file__)), "manifest": sha(args.manifest), "stops": sha(args.stops),
            "claims": ["fixed-stop coupled minima", "oracle old query read availability", "charged pivot",
                       "logical and aligned persistent reads; working state counts priced separately"],
            "summary": summarize(rows), "rows": rows}
    with args.output.open("wb") as f:
        with gzip.GzipFile(fileobj=f, filename="", mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8") as stream:
                json.dump(body, stream, separators=(",", ":"), allow_nan=False)
                stream.write("\n")


if __name__ == "__main__":
    main()
