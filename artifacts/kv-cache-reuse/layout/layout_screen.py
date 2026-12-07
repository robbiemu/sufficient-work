"""Tile saturation at matched first-entry events and an append-sealed projection order."""
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

from kv_cert_intervals import down, exp_bounds, scores, up
from replay_join import CHUNK, KEY_BYTES, key_order, li, read_operands, sha, stats

# The replay driver sets these paths before loading the layout experiments.
WB = Path(__file__).resolve().parents[3]
SCRATCH = Path(".")
CAPTURE = Path("captures")
MANIFEST = Path("seventh-manifest.json")
DONOR = Path("middle-manifest.json")
FROZEN = WB / "artifacts/kv-bridge/stops_first_entry.json.gz"
SIGNED = WB / "artifacts/kv-key-discovery/signed-panel.json.gz"
METHOD = "row/signed/0-1-2-3-7"
WIDTHS = (8, 16, 32, 64, 128)
HEADS = 6
D = 128
LINE = 128


def gzjson(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def digest(array):
    return hashlib.sha256(array.tobytes()).hexdigest()


def all_donors(manifest, root):
    prompt = json.loads(manifest.read_bytes())["prompts"][0]
    for file, expected in prompt["layer_file_sha256"].items():
        queries, _, _ = read_operands(root, prompt, file, expected)
        yield file, li.decode(queries[0]).reshape(2, HEADS, D)


def matched_rows():
    frozen = gzjson(FROZEN)
    signed = gzjson(SIGNED)
    assert sha(MANIFEST) == frozen["manifest_sha256"] == signed["sha256"]["manifest"]
    def identity(row):
        return tuple(row[key] for key in ("prompt", "layer", "group", "position"))
    return (
        {identity(row): row["methods"]["first_entry"] for row in frozen["rows"]},
        {identity(row): row for row in signed["rows"]},
    )


def orders(keys, donor, spatial=True):
    # The final incomplete 1,024-row chunk stays chronological. The donor is
    # fixed before this prompt; the seal computes scores only on keys it owns.
    m = len(keys)
    end = m // CHUNK * CHUNK
    chronological = np.arange(m)
    projection = chronological.copy()
    blocks = keys[:end].reshape(-1, CHUNK, D)
    if len(blocks):
        projected = blocks @ donor.T / math.sqrt(D)
        quality = np.exp(projected - projected.max(axis=1, keepdims=True))
        quality = (quality / quality.sum(axis=1, keepdims=True)).max(axis=2)
        projection[:end] = (
            np.argsort(-quality, axis=1, kind="stable")
            + np.arange(0, end, CHUNK)[:, None]
        ).ravel()
    layouts = {"chronological": chronological, "projection": projection}
    if spatial:
        layouts["spatial"] = np.r_[key_order(keys[:end]), chronological[end:]]
    for value in layouts.values():
        assert np.array_equal(np.sort(value), chronological)
        assert np.array_equal(value[:end] // CHUNK, chronological[:end] // CHUNK)
        assert np.array_equal(value[end:], chronological[end:])
    return layouts


def score_state(q, keys, n, m, u, levels):
    raw_lo, raw_hi = scores(q, keys[:n])
    pivot_lower = raw_lo.max(axis=1)[:, None]
    pivot_upper = raw_hi.max(axis=1)[:, None]
    logits = q @ keys[:n].T / math.sqrt(D)
    all_weights = np.exp(logits - logits.max(axis=1)[:, None])
    weights = all_weights[:, :m]
    event = np.searchsorted(-li.GRID, -weights / u, side="left")
    truth = np.where(event <= levels[:, None], event, len(li.GRID))
    sampled = (truth < len(li.GRID)).any(0)
    heavy = weights >= li.GRID[levels, None]
    assert np.array_equal(truth < len(li.GRID), weights >= li.GRID[levels, None] * u)
    exact_pivot = (raw_hi[:, :m] >= pivot_lower).any(axis=0)
    return dict(
        raw_hi=raw_hi[:, :m],
        pivot_lower=pivot_lower,
        pivot_upper=pivot_upper,
        u=u,
        levels=levels,
        sampled=sampled,
        exact_pivot=exact_pivot,
        heavy=heavy,
        truth=truth,
        all_weights=all_weights,
    )


def pressure(state, order, width):
    ntile = len(order) // width
    candidates = state["raw_hi"][:, order].reshape(HEADS, ntile, width).max(axis=2)
    weights = np.minimum(1., exp_bounds(-np.inf, up(candidates - state["pivot_lower"]))[1])
    threshold = li.GRID[state["levels"], None] * state["u"][order]
    possible_samples = (weights[:, :, None] >= down(threshold).reshape(HEADS, ntile, width))
    possible = possible_samples.any(0)
    potential_pivot = (candidates >= state["pivot_lower"]).any(0)
    cap_rows = possible | potential_pivot[:, None]
    necessary = (state["sampled"] | state["exact_pivot"])[order].reshape(ntile, width)
    assert np.all(cap_rows | ~necessary)
    assert np.all(possible.ravel() | ~state["sampled"][order])
    return necessary, cap_rows, int(potential_pivot.sum())


def oracle_reorder(target):
    # Only used to bound tile counts for any layout with immutable 1,024-row
    # chunks. This evaluated query's truth may never drive an actual layout.
    end = len(target) // CHUNK * CHUNK
    sorted_rows = (
        np.argsort(~target[:end].reshape(-1, CHUNK), axis=1, kind="stable")
        + np.arange(0, end, CHUNK)[:, None]
    )
    return np.r_[sorted_rows.ravel(), np.arange(end, len(target))]


def raw_bills(necessary, cap, width, n, m, maps, floor, signed, value_bytes):
    found = {
        "needed_rows": int(necessary.sum()),
        "needed_whole_tile_rows": int(necessary.any(axis=1).sum()) * width,
        "cap_rows": int(cap.sum()),
        "cap_whole_tile_rows": int(cap.any(axis=1).sum()) * width,
    }
    # Baseline data-dependent byte ceiling, before any cost of cap evaluation.
    # To isolate traffic, price a whole sealed map for nontrivial layouts.
    for key_count, rows in list(found.items()):
        reads = KEY_BYTES * (rows + n - m) + maps
        label = key_count.removesuffix("_rows")
        found[label + "_raw_key_bytes"] = reads
        found[label + "_raw_excess_per_pool"] = (reads - floor) / m
        found[label + "_raw_kv_fraction"] = (reads + value_bytes + LINE) / (2 * KEY_BYTES * n)
        found[label + "_signed_ceiling_per_pool"] = (signed - reads) / m
    return found


def replay():
    manifest = json.loads(MANIFEST.read_bytes())
    stop, baseline = matched_rows()
    donors = dict(all_donors(DONOR, CAPTURE / "middle-bf16"))
    for pidx, prompt in enumerate(manifest["prompts"]):
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, _ = read_operands(CAPTURE / "seventh-bf16", prompt, file, expected)
            for group in range(2):
                keys = li.decode(kwords[:, group])
                layouts = {}
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    n, m = pos + 1, (pos + 1 - 64) // LINE * LINE
                    row_id = (prompt["id"], layer, group, pos)
                    stage = stop[row_id]
                    baseline_row = baseline[row_id]
                    signed = baseline_row["methods"][METHOD]
                    assert not stage["fallback"]
                    assert stage["levels"] == baseline_row["levels"]
                    assert baseline_row["n"] == n and baseline_row["pool"] == m
                    if m not in layouts:
                        layouts[m] = orders(keys[:m], donors[file][group])
                    q = li.decode(qwords[offset, group * HEADS:(group + 1) * HEADS])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, pos])))
                    u = 1. - rng.random(m)
                    state = score_state(q, keys, n, m, u, np.asarray(stage["levels"]))
                    sampled = state["sampled"]
                    assert int(sampled.sum()) == stage["sampled_rows"] == baseline_row["samples"]
                    assert digest(sampled) == baseline_row["exact_sample_sha256"]
                    assert digest(state["truth"].astype("<u2")) == baseline_row["censored_first_entry_sha256"]
                    assert digest(state["heavy"]) == baseline_row["exact_heavy_sha256"]
                    floor = signed["sample_key_floor_bytes"]
                    values = signed["exact_value_bytes"]
                    assert floor == values == KEY_BYTES * (int(sampled.sum()) + n - m)
                    result = {}
                    eval_orders = dict(layouts[m])
                    eval_orders["posthoc_chunk_minimum"] = oracle_reorder(sampled | state["exact_pivot"])
                    for name, order in eval_orders.items():
                        maps = 0 if name == "chronological" else 2 * (m // CHUNK * CHUNK)
                        result[name] = {}
                        for width in WIDTHS:
                            necessary, cap, pivots = pressure(state, order, width)
                            fees = raw_bills(necessary, cap, width, n, m, maps, floor, signed["paid_key_bytes"], values)
                            result[name][str(width)] = dict(pivots=pivots, **fees)
                    yield dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                               group=group, position=pos, n=n, m=m, sample_rows=int(sampled.sum()),
                               pivot_rows=int(state["exact_pivot"].sum()), floor_bytes=floor,
                               signed_key_bytes=signed["paid_key_bytes"], matched_value_bytes=values,
                               signed_excess=(signed["paid_key_bytes"] - floor) / m, layouts=result)
            print(prompt["id"], layer, "complete", flush=True)


def summarize(rows):
    result = {}
    for workload in sorted({row["workload"] for row in rows}):
        cohort = [row for row in rows if row["workload"] == workload]
        result[workload] = dict(
            calls=len(cohort),
            sample_fraction=stats(row["sample_rows"] / row["m"] for row in cohort),
            signed_excess=stats(row["signed_excess"] for row in cohort),
            signed_kv_fraction=stats((row["signed_key_bytes"] + row["matched_value_bytes"] + LINE)
                                     / (2 * KEY_BYTES * row["n"]) for row in cohort),
            layouts={},
        )
        for layout in cohort[0]["layouts"]:
            report = {}
            for width in map(str, WIDTHS):
                calls = [(row, row["layouts"][layout][width]) for row in cohort]
                report[width] = {}
                for metric in calls[0][1]:
                    report[width][metric] = stats(
                        value[metric] / row["m"] if metric.endswith("_rows") else value[metric]
                        for row, value in calls
                    )
                for family in ("needed_whole_tile", "cap", "cap_whole_tile"):
                    delta = [value[family + "_signed_ceiling_per_pool"] for _, value in calls]
                    report[width][family + "_calls_positive_ceiling"] = sum(x > 0 for x in delta)
                    report[width][family + "_signed_ceiling_per_pool"]["p05"] = sorted(delta)[(5 * len(delta) - 1) // 100]
            result[workload]["layouts"][layout] = report
    return result


def main():
    rows = list(replay())
    assert len(rows) == 256
    out = SCRATCH / "layout-screen.json.gz"
    provenance = {name: sha(file) for name, file in (
        ("source", Path(__file__)), ("manifest", MANIFEST), ("donor", DONOR),
        ("frozen", FROZEN), ("signed", SIGNED),
    )}
    summary = summarize(rows)
    with gzip.open(out, "wt") as handle:
        json.dump(dict(provenance=provenance, summary=summary, rows=rows), handle, separators=(",", ":"))
    print(out, flush=True)


if __name__ == "__main__":
    main()
