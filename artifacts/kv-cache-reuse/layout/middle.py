"""A context-length cross-check of the baseline and smaller prefix ceiling."""
import gzip
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import down
from lower_stop import predict
from replay_signed_prefix import SignedPlan
from small_prefix import LEVELS, Plan, base, byte_tally, plans
from layout_screen import (
    CAPTURE, DONOR, HEADS, KEY_BYTES, LINE, SCRATCH, li, read_operands, score_state,
    pressure, sha, stats,
)
from replay_join import CHUNK, key_order


def select_levels(q, keys, vals, u, n, m):
    logits = q @ keys[:n].T / math.sqrt(keys.shape[1])
    weights = np.exp(logits - logits.max(axis=1, keepdims=True))
    events = np.searchsorted(-li.GRID, -weights[:, :m] / u, side="left")
    entries = np.where(events < len(li.GRID), down(li.GRID[np.minimum(events, len(li.GRID) - 1)] * u), 0.)
    assert np.all(entries <= weights[:, :m])
    v2 = np.einsum("ij,ij->i", vals, vals)
    levels = [predict(w, vals[:n], v2[:n], m, u, entry) for w, entry in zip(weights, entries)]
    assert all(level is not None for level in levels)
    return np.asarray(levels)


def run():
    manifest = json.loads(DONOR.read_bytes())
    for pidx, prompt in enumerate(manifest["prompts"]):
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, vwords = read_operands(CAPTURE / "middle-bf16", prompt, file, expected)
            for group in range(2):
                keys = li.decode(kwords[:, group])
                vals = li.decode(vwords[:, group])
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    position = prompt["query_positions"][offset]
                    n, m = position + 1, (position + 1 - 64) // LINE * LINE
                    end = m // CHUNK * CHUNK
                    words = kwords[:m, group]
                    if m not in compiled:
                        e = ((words >> 7) & 255).astype(np.uint8)
                        widths = base.exact_widths(e, LEVELS, "row")
                        orders = {"chronological": np.arange(m),
                                  "spatial": np.r_[key_order(keys[:end]), np.arange(end, m)]}
                        geometry = [spec for spec in plans(words, orders)
                                    if spec[1] in ("8", "16", "32") and spec[2] == "raw_tail"]
                        canonical = SignedPlan.encode(words)
                        signed_plan = Plan(orders["chronological"], canonical.bytes_by_page,
                                           canonical.raw_pages, LINE, 0, False)
                        compiled[m] = orders, geometry, signed_plan, widths
                    orders, geometry, signed_plan, widths = compiled[m]
                    q = li.decode(qwords[offset, group * HEADS:(group + 1) * HEADS])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, position])))
                    u = 1. - rng.random(m)
                    levels = select_levels(q, keys, vals, u, n, m)
                    state = score_state(q, keys, n, m, u, levels)
                    sample = int(state["sampled"].sum())
                    floor = (n - m + sample) * KEY_BYTES
                    cuts, *raw_scores = base.make_cuts(q, words, keys, n, levels, u, widths, state["truth"])
                    signed = byte_tally(signed_plan, np.ones(m, dtype=bool), cuts, state, n, floor)
                    result = {}
                    for layout, width, _, plan in geometry:
                        needed, cap, _ = pressure(state, orders[layout], int(width))
                        ideal = byte_tally(plan, cap.ravel()[:plan.count], cuts, state, n, floor)
                        ideal["signed_ceiling"] = signed["key_bytes"] - ideal["key_bytes"]
                        ideal["necessary_tile_fraction"] = float(needed.any(1).mean())
                        ideal["oracle_tile_fraction"] = float(cap.any(1).mean())
                        result[layout + "-" + width] = ideal
                    yield dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                               group=group, position=position, n=n, m=m,
                               context=prompt["nominal_context"], levels=levels.tolist(), sample=sample,
                               signed=signed, layouts=result)
            print(prompt["id"], layer, "complete", flush=True)


def summarize(rows):
    result = {}
    for context, wl in sorted({(row["context"], row["workload"]) for row in rows}):
        cohort = [r for r in rows if (r["context"], r["workload"]) == (context, wl)]
        result[f"{context}_{wl}"] = dict(
            calls=len(cohort),
            sample_fraction=stats(r["sample"] / r["m"] for r in cohort),
            signed_excess_per_pool=stats(r["signed"]["excess"] / r["m"] for r in cohort),
            layouts={}
        )
        for label in cohort[0]["layouts"]:
            arms = [(r, r["layouts"][label]) for r in cohort]
            result[f"{context}_{wl}"]["layouts"][label] = dict(
                excess_per_pool=stats(a["excess"] / r["m"] for r, a in arms),
                allowance_per_pool=stats(a["signed_ceiling"] / r["m"] for r, a in arms),
                wins=sum(a["signed_ceiling"] > 0 for _, a in arms),
                necessary_tile_fraction=stats(a["necessary_tile_fraction"] for _, a in arms),
                oracle_tile_fraction=stats(a["oracle_tile_fraction"] for _, a in arms),
            )
    return result


if __name__ == "__main__":
    rows = list(run())
    assert len(rows) == 64
    out = SCRATCH / "middle.json.gz"
    with gzip.open(out, "wt") as handle:
        json.dump(dict(source=sha(Path(__file__)), manifest=sha(DONOR),
                       small_prefix_source=sha(SCRATCH / "small_prefix.py"),
                       layout_source=sha(SCRATCH / "layout_screen.py"),
                       rows=rows, summary=summarize(rows)), handle, separators=(",", ":"))
    print(out, flush=True)
