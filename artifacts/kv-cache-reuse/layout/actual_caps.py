"""Price existing ball and fixed-donor caps on independent signed prefix pages."""
import gzip
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import _inverse_sqrt_bounds, distance_upper, down, exp_bounds, norm_bounds, scores, up
from kv_region_tree import round_bf16
from replay_join import enclosing_f16_upper
from replay_kv_decoder_certificates import f32_endpoint
from small_prefix import aligned, base, byte_tally, plans
from layout_screen import (
    CAPTURE, CHUNK, D, DONOR, HEADS, KEY_BYTES, LINE, MANIFEST, METHOD, SCRATCH,
    SIGNED, all_donors, digest, li, matched_rows, orders, read_operands, score_state,
    sha, stats,
)


def capsules(keys, order, donor, width):
    points = keys[order].reshape(-1, width, D)
    center = round_bf16(points.mean(1))
    radius = f32_endpoint(distance_upper(points, center[:, None, :]).max(1), upper=True)
    direction = scores(donor, keys)[1][:, order].reshape(HEADS, -1, width).max(2)
    donor_cap = enclosing_f16_upper(direction)
    max_norm = f32_endpoint(norm_bounds(points)[1].max(1), upper=True)
    return center, radius, donor_cap, max_norm


def cap_query(q, donor, capsule):
    center, radius, donor_upper, max_norm = capsule
    scale = _inverse_sqrt_bounds(D)[1]
    ball = up(scores(q, center)[1] + up(up(norm_bounds(q)[1][:, None] * radius) * scale))
    fixed = up(donor_upper + up(up(distance_upper(q, donor)[:, None] * max_norm) * scale))
    return ball, fixed


def eligible(upper, state, order, width, pivot_lower):
    weights = np.minimum(1., exp_bounds(-np.inf, up(upper - pivot_lower))[1])
    threshold = li.GRID[state["levels"], None] * state["u"][order]
    possible = weights[:, :, None] >= down(threshold).reshape(HEADS, -1, width)
    pivot = (upper >= pivot_lower).any(0)
    open_rows = (possible.any(0) | pivot[:, None]).ravel()
    assert np.all(open_rows | ~(state["sampled"] | state["exact_pivot"])[order])
    return open_rows


def run():
    manifest = json.loads(MANIFEST.read_bytes())
    stop, baseline = matched_rows()
    donors = dict(all_donors(DONOR, CAPTURE / "middle-bf16"))
    for pidx, prompt in enumerate(manifest["prompts"]):
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, _ = read_operands(CAPTURE / "seventh-bf16", prompt, file, expected)
            for group in range(2):
                raw = kwords[:, group]
                keys = li.decode(raw)
                donor = donors[file][group]
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    n, m = pos + 1, (pos + 1 - 64) // LINE * LINE
                    stage = stop[prompt["id"], layer, group, pos]
                    signed = baseline[prompt["id"], layer, group, pos]["methods"][METHOD]
                    if m not in compiled:
                        words = raw[:m]
                        exponent = ((words >> 7) & 255).astype(np.uint8)
                        widths = base.exact_widths(exponent, (0, 1, 2, 3, 7), "row")
                        order = orders(keys[:m], donor)["spatial"]
                        geometry = [(plan, capsules(keys[:m], plan.order, donor, plan.width))
                                    for _, width, mode, plan in plans(words, {"spatial": order})
                                    if width in ("8", "16") and mode == "raw_tail"]
                        compiled[m] = widths, geometry
                    widths, geometry = compiled[m]
                    q = li.decode(qwords[offset, group * HEADS:(group + 1) * HEADS])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, pos])))
                    u = 1. - rng.random(m)
                    levels = np.asarray(stage["levels"])
                    state = score_state(q, keys, n, m, u, levels)
                    cuts, _, _, _, _ = base.make_cuts(q, raw[:m], keys, n, levels, u, widths, state["truth"])
                    floor = signed["sample_key_floor_bytes"]
                    assert floor == signed["exact_value_bytes"] == KEY_BYTES * (int(state["sampled"].sum()) + n - m)
                    result = {}
                    for plan, capsule in geometry:
                        ball, fixed = cap_query(q, donor, capsule)
                        exact_upper_control = state["raw_hi"][:, plan.order].reshape(HEADS, -1, plan.width).max(axis=2)
                        chooser = {
                            "oracle": (exact_upper_control, 0),
                            "ball": (ball, int(aligned(len(capsule[0]) * 260))),
                            "fixed": (fixed, int(aligned(len(capsule[0]) * 16 + HEADS * D * 2))),
                        }
                        for lane, (upper, quote) in chooser.items():
                            for witness, pivot_lower in (
                                ("free_exact_pivot", state["pivot_lower"]),
                                ("paid_tail_pivot_lower", scores(q, keys[plan.count:n])[0].max(1)[:, None]),
                            ):
                                active = eligible(upper, state, plan.order, plan.width, pivot_lower)
                                tally = byte_tally(plan, active, cuts, state, n, floor)
                                tally["selected_rows"] = int(active.sum())
                                tally["prefix_tile_fraction"] = tally["opened_tiles"] / len(plan.head)
                                tally["cap_bytes"] = quote
                                tally["key_bytes"] += quote
                                tally["excess"] += quote
                                tally["signed_ceiling"] = signed["paid_key_bytes"] - tally["key_bytes"]
                                result[f"{plan.width}_{lane}_{witness}"] = tally
                    yield dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer, group=group,
                               position=pos, n=n, m=m, floor=floor, layouts=result)
            print(prompt["id"], layer, "complete", flush=True)


def summarize(rows):
    result = {}
    for workload in ("pg19", "ruler"):
        cohort = [row for row in rows if row["workload"] == workload]
        result[workload] = {}
        for label in cohort[0]["layouts"]:
            calls = [(row, row["layouts"][label]) for row in cohort]
            result[workload][label] = dict(
                prefix_tiles=stats(v["prefix_tile_fraction"] for _, v in calls),
                rows=stats(v["selected_rows"] / (r["m"] // CHUNK * CHUNK) for r, v in calls),
                excess=stats(v["excess"] / r["m"] for r, v in calls),
                allowance=stats(v["signed_ceiling"] / r["m"] for r, v in calls),
                below_signed=sum(v["signed_ceiling"] > 0 for _, v in calls),
            )
    return result


if __name__ == "__main__":
    rows = list(run())
    out = SCRATCH / "actual-caps.json.gz"
    with gzip.open(out, "wt") as handle:
        json.dump(dict(source=sha(Path(__file__)), small_prefix_source=sha(SCRATCH / "small_prefix.py"),
                       layout_source=sha(SCRATCH / "layout_screen.py"), manifest=sha(MANIFEST),
                       signed=sha(SIGNED), rows=rows, summary=summarize(rows)), handle, separators=(",", ":"))
    print(out, flush=True)
