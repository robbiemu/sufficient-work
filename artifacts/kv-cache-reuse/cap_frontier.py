"""Measure admissible tile-cap slack before the matched packed reader loses."""
import argparse
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np

import layout_screen as panel
from actual_caps import eligible
from kv_cert_intervals import _inverse_sqrt_bounds, distance_upper, norm_bounds, scores, up
from kv_region_tree import round_bf16
from replay_join import write_gzip
from small_prefix import LEVELS, base, byte_tally, plans
from pivot_paid import acquire_pivot, extra_open_lines


SLACK = (0, 0.125, 0.25, 0.5, 1, 2, 4)


def fit(direction, previous, support):
    """Fit a dyadic combination of anchors independently for each head."""
    weights = np.zeros((len(previous), len(direction)))
    for head, q in enumerate(direction):
        old = previous[:, head]
        best_error = np.linalg.norm(q)
        for n in range(1, len(old) + 1):
            for subset in combinations(range(len(old)), n):
                if support == "signed" and len(subset) < len(old):
                    continue
                indices = np.asarray(subset)
                coefficient = np.linalg.lstsq(old[indices].T, q, rcond=0.001)[0]
                coefficient = np.rint(64 * np.clip(coefficient, -2, 2)) / 64
                if support == "positive" and (coefficient < 0).any():
                    continue
                error = np.linalg.norm(q - coefficient @ old[indices])
                if error < best_error:
                    best_error = error
                    weights[:, head] = 0
                    weights[indices, head] = coefficient
    return weights


def residual(direction, previous, weights):
    """Represent a residual plus an outward bound on floating subtraction."""
    high = direction.copy()
    radius = np.zeros_like(direction)
    for prior, weight in zip(previous, weights):
        # BF16 entries times a dyadic coefficient with <=8 significant bits.
        correction = -(weight[:, None] * prior)
        new_high = high + correction
        v = new_high - high
        low = (high - (new_high - v)) + (correction - v)
        radius = up(radius + np.abs(low))
        high = new_high
    return high, norm_bounds(radius)[1]


def ball_upper(q, rounding, centers, radii):
    inv = _inverse_sqrt_bounds(q.shape[1])[1]
    position = scores(q, centers)[1]
    center_error = up(up(rounding[:, None] * norm_bounds(centers)[1]) * inv)
    offset = up(up(up(norm_bounds(q)[1] + rounding)[:, None] * radii) * inv)
    return up(up(position + center_error) + offset)


def anchor_caps(q, prior, old_bounds, static, center, radii, covered, modes):
    for tag, size, support in (("scaled_lag1", 1, "positive"), ("cone4", 4, "positive"),
                               ("signed4", 4, "signed")):
        directions = prior[:size]
        weights = fit(q, directions, support)
        delta, round_error = residual(q, directions, weights)
        ball = ball_upper(delta, round_error, center, radii)
        for weight, (lo, hi), valid in zip(weights, old_bounds, covered):
            factors = weight[:, None]
            # No old score bound for an invisible row. Use infinity exactly on
            # the heads that need this anchor, avoiding zero times infinity.
            extreme = np.where(factors > 0, hi, lo)
            addition = up(factors * extreme)
            addition = np.where(factors == 0, 0., addition)
            addition = np.where((factors == 0) | valid[None, :], addition, np.inf)
            ball = up(ball + addition)
        modes[tag] = np.minimum(static, ball)


def tally(plan, cap, cuts, state, raw_lo, raw_hi, n, floor, width):
    pivot_lo, _, pivot_tiles = acquire_pivot(plan, cap, raw_lo, raw_hi)
    active = eligible(cap, state, plan.order, width, pivot_lo)
    account = byte_tally(plan, active, cuts, state, n, floor)
    extra = extra_open_lines(plan, active, pivot_tiles, cuts)
    return dict(reader_bytes=account["key_bytes"] + extra,
                active_tiles=int(active.reshape(-1, width).any(1).sum()), exact_pivot_tiles=int(pivot_tiles.sum()))


def replay(manifest, captures, offsets, prompts):
    pin = panel.gzjson(panel.FROZEN)
    control = panel.gzjson(panel.SIGNED)
    assert panel.sha(manifest) == pin["manifest_sha256"] == control["sha256"]["manifest"]
    identity = lambda row: tuple(row[key] for key in ("prompt", "layer", "group", "position"))
    stops = {identity(row): row["methods"]["first_entry"] for row in pin["rows"]}
    baseline = {identity(row): row["methods"][panel.METHOD] for row in control["rows"]}
    pin = json.loads(manifest.read_bytes())
    width = 8
    heads = panel.HEADS
    rows = []
    for pidx, prompt in enumerate(pin["prompts"]):
        if prompts and prompt["id"] not in prompts:
            continue
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            qwords, kwords, _ = panel.read_operands(captures, prompt, file, expected)
            for group in range(2):
                raw = kwords[:, group]
                keys = panel.li.decode(raw)
                qs = panel.li.decode(qwords[:, group * heads:(group + 1) * heads])
                compiled = {}
                old_accum = {}
                for index in (offsets or pin["primary_offsets"]):
                    position = prompt["query_positions"][index]
                    n = position + 1
                    pool = (n - 64) // 128 * 128
                    if pool not in compiled:
                        exponent = ((raw[:pool] >> 7) & 255).astype(np.uint8)
                        widths = base.exact_widths(exponent, LEVELS, "row")
                        end = pool // panel.CHUNK * panel.CHUNK
                        order = np.r_[panel.key_order(keys[:end]), np.arange(end, pool)]
                        plan, = [item for _, w, mode, item in plans(raw[:pool], {"spatial": order})
                                 if w == str(width) and mode == "raw_tail"]
                        points = keys[plan.order].reshape(-1, width, panel.D)
                        centers = round_bf16(points.mean(1))
                        radii = distance_upper(points, centers[:, None]).max(1)
                        compiled[pool] = plan, widths, centers, radii
                    plan, widths, centers, radii = compiled[pool]
                    identifier = prompt["id"], layer, group, position
                    stage = stops[identifier]
                    standard = baseline[identifier]
                    rng = np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, position]))
                    marks = 1 - rng.random(pool)
                    levels = np.asarray(stage["levels"])
                    q = qs[index]
                    state = panel.score_state(q, keys, n, pool, marks, levels)
                    cuts, _, _, raw_lo, raw_hi = base.make_cuts(
                        q, raw[:pool], keys, n, levels, marks, widths, state["truth"])
                    oracle = raw_hi[:, plan.order].reshape(heads, -1, width).max(2)
                    caps = {f"oracle_plus_{slack:g}": up(oracle + slack) for slack in SLACK}
                    static = ball_upper(q, np.zeros(heads), centers, radii)
                    caps["static"] = static
                    earlier = list(range(index - 1, max(-1, index - 5), -1))
                    if earlier:
                        for prior in earlier:
                            if (pool, prior) not in old_accum:
                                lo, hi = scores(qs[prior], keys[plan.order])
                                old_accum[pool, prior] = (
                                    lo.reshape(heads, -1, width).min(2), hi.reshape(heads, -1, width).max(2))
                        last = plan.order.reshape(-1, width).max(1)
                        covered = [last <= prompt["query_positions"][p] for p in earlier]
                        anchor_caps(q, qs[earlier], [old_accum[pool, p] for p in earlier], static,
                                    centers, radii, covered, caps)
                    floor = standard["sample_key_floor_bytes"]
                    outcomes = {}
                    for method, cap in caps.items():
                        # The true exact maxima are used here only to check the bound.
                        assert np.all(cap >= oracle - 1e-9)
                        result = tally(plan, cap, cuts, state, raw_lo, raw_hi, n, floor, width)
                        result["median_slack"] = float(np.median(cap - oracle))
                        outcomes[method] = result
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"],
                                     layer=layer, group=group, position=position, pool=pool,
                                     floor=floor, baseline=standard["paid_key_bytes"], outcomes=outcomes))
            print(prompt["id"], layer, flush=True)
    return rows


def summaries(rows):
    out = {}
    for workload in sorted({row["workload"] for row in rows}):
        methods = sorted({name for row in rows for name in row["outcomes"]})
        out[workload] = {}
        for name in methods:
            calls = [row for row in rows if row["workload"] == workload and name in row["outcomes"]]
            margin = sorted((r["baseline"] - r["outcomes"][name]["reader_bytes"]) / r["pool"] for r in calls)
            rec = dict(count=len(calls), count_won=sum(b > 0 for b in margin),
                       p05_budget=margin[math.ceil(0.05 * len(margin)) - 1],
                       median_slack=panel.stats(r["outcomes"][name]["median_slack"] for r in calls),
                       median_active=panel.stats(r["outcomes"][name]["active_tiles"] * 8 / r["pool"] for r in calls),
                       excess=panel.stats((r["outcomes"][name]["reader_bytes"] - r["floor"]) /
                                          r["pool"] for r in calls))
            out[workload][name] = rec
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("captures", "manifest", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", nargs="+", type=int)
    args = parser.parse_args()
    rows = replay(args.manifest, args.captures, args.offset, args.prompt)
    write_gzip(args.output, dict(source_sha256=panel.sha(Path(__file__)),
                               manifest_sha256=panel.sha(args.manifest),
                               baseline_sha256=panel.sha(panel.SIGNED),
                               summary=summaries(rows), rows=rows))


if __name__ == "__main__":
    main()
