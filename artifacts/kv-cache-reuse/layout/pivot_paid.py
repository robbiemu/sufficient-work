"""Obtain pivot witnesses from actual opened tiles before a free-cap query replay."""
import gzip
import json
from pathlib import Path

import numpy as np

from actual_caps import eligible
from layout_screen import (
    CAPTURE, CHUNK, D, HEADS, KEY_BYTES, LINE, MANIFEST, METHOD, SCRATCH, SIGNED,
    li, matched_rows, read_operands, score_state, sha, stats,
)
from replay_join import key_order
from small_prefix import LEVELS, base, byte_tally, plans


def acquire_pivot(plan, cap, lower, upper):
    order, width, count = plan.order, plan.width, plan.count
    low = lower[:, count:].max(1)
    high = upper[:, count:].max(1)
    seen = np.zeros(len(cap[0]), dtype=bool)
    for head in range(len(cap)):
        for tile in np.argsort(-cap[head], kind="stable"):
            if cap[head, tile] < low[head]:
                break
            if seen[tile]:
                continue
            seen[tile] = True
            physical_tile = order[tile * width:(tile + 1) * width]
            low = np.maximum(low, lower[:, physical_tile].max(1))
            high = np.maximum(high, upper[:, physical_tile].max(1))
    assert np.all(cap[:, ~seen] < low[:, None])
    assert np.array_equal(low, lower.max(1))
    assert np.array_equal(high, upper.max(1))
    return low[:, None], high[:, None], seen


def extra_open_lines(plan, open_rows, forced, cuts):
    # Charge the extra physical mantissa lines needed to reveal forced
    # pivot tiles even when the ordinary progressive event pass resolved
    # those same tiles partially. All front heads are already charged.
    assert not plan.raw.any()
    order = plan.order
    live = open_rows.copy()
    pivot = live.copy()
    forced_rows = np.repeat(forced, plan.width)
    assert np.all(forced_rows <= open_rows)
    amount = 0
    for first, second in zip(LEVELS, LEVELS[1:]):
        cut = cuts[first]
        possible_pivot = cut.pivot[order]
        pending = live & (cut.ambiguous[order] | pivot & possible_pivot)
        span = LINE // (D * (second - first) // 8)
        assert plan.width % span == 0
        already = pending.reshape(-1, span).any(1)
        required = forced_rows[::span]
        amount += int((required & ~already).sum()) * LINE
        live &= np.repeat(already, span)
        pivot &= live & possible_pivot
    assert amount <= int(forced.sum()) * plan.width * 112
    return amount


def replay():
    manifest = json.loads(MANIFEST.read_bytes())
    stop, baseline = matched_rows()
    for pidx, prompt in enumerate(manifest["prompts"]):
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, _ = read_operands(CAPTURE / "seventh-bf16", prompt, file, expected)
            for group in range(2):
                raw = kwords[:, group]
                keys = li.decode(raw)
                compiled = {}
                for offset in manifest["primary_offsets"]:
                    position = prompt["query_positions"][offset]
                    n, m = position + 1, (position + 1 - 64) // LINE * LINE
                    stage = stop[prompt["id"], layer, group, position]
                    signed = baseline[prompt["id"], layer, group, position]["methods"][METHOD]
                    if m not in compiled:
                        exponent = ((raw[:m] >> 7) & 255).astype(np.uint8)
                        widths = base.exact_widths(exponent, LEVELS, "row")
                        end = m // CHUNK * CHUNK
                        order = np.r_[key_order(keys[:end]), np.arange(end, m)]
                        plan, = [item for _, width, mode, item in plans(raw[:m], {"spatial": order})
                                 if width == "8" and mode == "raw_tail"]
                        compiled[m] = plan, widths
                    plan, widths = compiled[m]
                    q = li.decode(qwords[offset, group * HEADS:(group + 1) * HEADS])
                    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([7, pidx, layer, group, position])))
                    u = 1. - rng.random(m)
                    levels = np.asarray(stage["levels"])
                    state = score_state(q, keys, n, m, u, levels)
                    cuts, p_lo, p_hi, raw_lo, raw_hi = base.make_cuts(
                        q, raw[:m], keys, n, levels, u, widths, state["truth"])
                    cap = raw_hi[:, plan.order].reshape(HEADS, -1, plan.width).max(2)
                    paid_lo, paid_hi, opened = acquire_pivot(plan, cap, raw_lo, raw_hi)
                    assert np.array_equal(p_lo, paid_lo[:, 0]) and np.array_equal(p_hi, paid_hi[:, 0])
                    active = eligible(cap, state, plan.order, plan.width, paid_lo)
                    floor = signed["sample_key_floor_bytes"]
                    tally = byte_tally(plan, active, cuts, state, n, floor)
                    extra = extra_open_lines(plan, active, opened, cuts)
                    yield dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer,
                               group=group, position=position, n=n, m=m, floor=floor,
                               signed_key_bytes=signed["paid_key_bytes"], pivot_tiles=int(opened.sum()),
                               extra_pivot_bytes=extra, extrapolated_key_bytes=tally["key_bytes"] + extra)
            print(prompt["id"], layer, "complete", flush=True)


def summarize(rows):
    result = {}
    for wl in ("pg19", "ruler"):
        calls = [row for row in rows if row["workload"] == wl]
        margin = sorted((r["signed_key_bytes"] - r["extrapolated_key_bytes"]) / r["m"] for r in calls)
        result[wl] = dict(
            calls=len(calls),
            pivot_tiles=stats(r["pivot_tiles"] for r in calls),
            extra_pivot_bytes=stats(r["extra_pivot_bytes"] for r in calls),
            excess_per_pool=stats((r["extrapolated_key_bytes"] - r["floor"]) / r["m"] for r in calls),
            signed_margin_per_pool=dict(p05=margin[(5 * len(margin) - 1) // 100], **stats(margin)),
            wins=sum(x > 0 for x in margin),
        )
    return result


if __name__ == "__main__":
    rows = list(replay())
    assert len(rows) == 256
    out = SCRATCH / "pivot-paid.json.gz"
    with gzip.open(out, "wt") as handle:
        json.dump(dict(source=sha(Path(__file__)), signed=sha(SIGNED), manifest=sha(MANIFEST),
                       rows=rows, summary=summarize(rows)), handle, separators=(",", ":"))
    print(out, flush=True)
