#!/usr/bin/env python3
"""Separate missing-key information from certificate and retrieval slack."""

import argparse
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import box_scores, down, norm_bounds, positive_sum_bounds, scores, sqrt_upper, sum_bounds, up
from kv_cert_reference import dense_reference_bounds
from replay_kv_decoder_certificates import bound_retained, reduction_slack, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from summarize_kv_certificate_rows import describe


def prefix_corners(words, bits):
    if not 9 <= bits <= 16:
        raise ValueError("the prefix must include the sign and all exponent bits")
    suffix_mask = (1 << (16 - bits)) - 1
    beginning = words & np.uint16(0xFFFF ^ suffix_mask)
    end = beginning | np.uint16(suffix_mask)
    # The current key is local. It has no hidden suffix.
    beginning[-1] = end[-1] = words[-1]
    first, last = expand_bf16(beginning), expand_bf16(end)
    return np.minimum(first, last), np.maximum(first, last)


def corner_selection(projection, low, high):
    """Propose endpoint assignments by iterating scalar softmax means."""
    weights = np.exp(low - low.max(axis=1, keepdims=True))
    threshold = (weights * projection).sum(axis=1) / weights.sum(axis=1)
    for _ in range(4):
        logits = np.where(projection > threshold[:, None], high, low)
        weights = np.exp(logits - logits.max(axis=1, keepdims=True))
        threshold = (weights * projection).sum(axis=1) / weights.sum(axis=1)
    return projection > threshold[:, None]


def completion_witness(intervals, values, center, value_norms, value_cap, attempts, audit=None):
    """Prove a lower bound using the distance between realizable outputs."""
    low_corner, high_corner = intervals
    low, high = (low_corner[0] + low_corner[1]) * 0.5, (high_corner[0] + high_corner[1]) * 0.5
    candidate = np.exp(high - high.max(axis=1, keepdims=True)) * (high - low) * value_norms
    first_direction = values[np.argmax(candidate, axis=1)] - center
    direction = values[-1] - center
    best = np.zeros(center.shape[0])
    best_pair = None
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    # Alternate between obtaining two endpoint assignments and taking the
    # direction of their separation. Each proposed pair is valid, even if
    # the floating heuristic stops far from the true diameter.
    for trial in range(attempts):
        if trial == 1:
            direction = first_direction
        projection = direction @ values.T
        outputs, selections = [], []
        for sign in (1, -1):
            take_high = corner_selection(sign * projection, low, high)
            selections.append(take_high)
            chosen = tuple(np.where(take_high, u, l) for l, u in zip(low_corner, high_corner))
            # Score shifts can differ between completions. On some layers
            # using the outer upper shift for both would underflow all
            # weights of the lower-score completion.
            lo, hi = shifted_weights(chosen, chosen[1].max(axis=1))
            denominator = lo.sum(axis=1)
            numerator = lo @ values
            z_lower = positive_sum_bounds(lo)[0]
            z_upper = positive_sum_bounds(hi)[1]
            result = bound_retained(numerator, denominator, z_lower, z_upper, value_cap, slack, floor)
            outputs.append((result.output, up(result.residual_upper / z_lower)))
        (first, first_radius), (last, last_radius) = outputs
        direction = first - last
        magnitude = np.maximum(0, np.maximum(down(direction), -up(direction)))
        distance = norm_bounds(magnitude)[0]
        diameter = np.maximum(0, down(down(distance - first_radius) - last_radius))
        lower = np.maximum(0, down(diameter / up(2 * value_cap)))
        if audit is not None and (best_pair is None or lower.max() > best.max()):
            head = int(np.argmax(lower))
            best_pair = (head, [selection[head] for selection in selections])
        best = np.maximum(best, lower)
    if audit is None:
        return best, None
    query, corners, words, bits = audit
    independently_verified = audit_witness(query, values, corners, words, bits, best_pair, value_cap)
    if independently_verified < best.max():
        raise ArithmeticError("independent completion audit gave a smaller certified lower bound")
    return best, independently_verified


def audit_witness(query, values, corners, words, bits, pair, value_cap):
    head, masks = pair
    key_low, key_high = corners
    maximize = np.where(query[head] >= 0, key_high, key_low)
    minimize = np.where(query[head] >= 0, key_low, key_high)
    prefix_mask = np.uint16(0xFFFF ^ ((1 << (16 - bits)) - 1))
    references = []
    for mask in masks:
        keys = np.where(mask[:, None], maximize, minimize)
        encoded = (keys.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
        if np.any((encoded & prefix_mask) != (words & prefix_mask)) or np.any(encoded[-1] != words[-1]):
            raise ArithmeticError("an explicit completion changed the observed bits")
        references.append(dense_reference_bounds(query[head:head + 1], keys, values))
    first, last = references
    magnitude = np.maximum(0, np.maximum(down(first.lower - last.upper), down(last.lower - first.upper)))
    return float(max(0, down(norm_bounds(magnitude)[0][0] / up(2 * value_cap))))


def centered_upper(outer, values, value_norms, value_low, value_high):
    """Bound the worst-case error of the midpoint-weighted output."""
    lo, hi = outer
    middle = (lo + hi) * 0.5
    radius = up(np.maximum(middle - lo, hi - middle))
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    z_middle_lo, z_middle_hi = positive_sum_bounds(middle)
    approx = bound_retained(middle @ values, middle.sum(axis=1), z_middle_lo, z_middle_hi,
                            value_high, slack, floor)
    z_lower = positive_sum_bounds(lo)[0]
    x_norm = approx.norm_upper[:, None]
    dot_slack, dot_floor = reduction_slack(values.shape[1], 0, values.shape[1])
    dot_low = down(approx.output @ values.T - up(up(up(x_norm * value_norms) * dot_slack) + dot_floor))
    sq_norms = up(up(np.square(x_norm)) + up(np.square(value_norms)))
    distances = sqrt_upper(np.maximum(0, up(sq_norms - down(2 * dot_low))))
    residual = positive_sum_bounds(up(radius * distances))[1]
    target = down(z_lower * value_low)
    with np.errstate(over="ignore"):
        error = up(np.divide(up(approx.residual_upper + residual), target,
                             out=np.full_like(target, np.inf), where=target > 0))
    error = np.minimum(error, up(up(approx.norm_upper + value_high) / value_low))
    return approx.output, error


def fractional_read_floor(upper, counts, target):
    """Bound tokens needed to collect a target with optimistic item masses."""
    order = np.argsort(-(upper / counts), axis=1, kind="stable")
    rank_mass = np.take_along_axis(upper, order, axis=1)
    rank_count = counts[order]
    optimistic = up(rank_mass.cumsum(axis=1) * (1 + 2**-34))
    cutoff = np.sum(optimistic < target[:, None], axis=1).clip(0, len(counts) - 1)
    head = np.arange(len(upper))
    price = rank_mass[head, cutoff] / rank_count[head, cutoff]
    excess = np.maximum(0, up(upper - down(price[:, None] * counts)))
    remaining = np.maximum(0, down(target - positive_sum_bounds(excess)[1]))
    ideal = np.maximum(0, down(np.divide(remaining, price, out=np.zeros_like(price), where=price > 0)))
    return ideal


def mass_headroom(weights, block):
    """Bound the ideal key cost for a disjoint chronological partition."""
    lo, hi = weights
    history = lo.shape[1] - 1
    starts = np.arange(0, history, block)
    counts = np.diff(np.append(starts, history))
    low_mass = np.maximum(0, down(np.add.reduceat(lo[:, :-1], starts, axis=1) * (1 - 2**-36)))
    high_mass = up(np.add.reduceat(hi[:, :-1], starts, axis=1) * (1 + 2**-36))
    total_lower = positive_sum_bounds(lo)[0]
    total_upper = positive_sum_bounds(hi)[1]
    # Individual heads get a fractional knapsack with optimistic masses.
    # Pick its dual price using a guessed cutoff, then directly bound the
    # dual objective, so near ties in density cannot invalidate the bound.
    target = np.maximum(0, down(down(down(39 * total_lower) / 40) - hi[:, -1]))
    ideal = fractional_read_floor(high_mass, counts, target)
    # This exact-mass rule gives one shared order. It is an achievable
    # oracle upper bound, independent of how an index might learn it.
    priority = (low_mass / total_upper[:, None] / counts).max(axis=0)
    shared_order = np.argsort(-priority, kind="stable")
    secured = np.concatenate((lo[:, -1:], low_mass[:, shared_order]), axis=1)
    lower_prefix = down(secured.cumsum(axis=1) * (1 - 2**-34))
    passes = np.all(lower_prefix >= up(up(39 * total_upper) / 40)[:, None], axis=0)
    prefix = int(np.argmax(passes)) if np.any(passes) else len(starts)
    achieved = int(counts[shared_order[:prefix]].sum())
    return dict(lower_share=float(max(0, down(ideal.max() / history))), oracle_share=achieved / history)


def suffix_read_floor(score_corners, true_scores, values, center, value_upper, block):
    """Bound full-suffix record reads even when the reader knows exact values."""
    lower, upper = score_corners
    pivot = upper[1].max(axis=1)
    weight_low = shifted_weights(lower, pivot)
    weight_high = shifted_weights(upper, pivot)
    true_weight = shifted_weights(true_scores, pivot)
    low_scores, high_scores = (lower[0] + lower[1]) / 2, (upper[0] + upper[1]) / 2
    direction = values[-1] - center
    history = len(values) - 1
    starts = np.arange(0, history, block)
    counts = np.diff(np.append(starts, history))
    best = 0.
    for _ in range(3):
        scaled = direction @ values.T / np.sqrt(values.shape[1])
        endpoints = []
        for sign in (1, -1):
            choose = corner_selection(sign * scaled, low_scores, high_scores)
            logit = np.where(choose, high_scores, low_scores)
            weight = np.exp(logit - logit.max(axis=1, keepdims=True))
            endpoints.append(weight @ values / weight.sum(axis=1, keepdims=True))
        # The witnesses below allow any stored direction. The floating
        # endpoints only propose a useful direction and thresholds.
        direction = endpoints[0] - endpoints[1]
        projected = scores(direction, values)
        direction_cap = up(norm_bounds(direction)[1] / down(np.sqrt(values.shape[1])))
        tolerance = up(up(up(.05) * direction_cap) * value_upper)
        guesses = np.sum(direction * ((endpoints[0] + endpoints[1]) * .5), axis=1) / np.sqrt(values.shape[1])
        pair = []
        for sign in (1, -1):
            threshold = up(sign * guesses + tolerance)
            if sign > 0:
                coeff_lo, coeff_hi = down(projected[0] - threshold[:, None]), up(projected[1] - threshold[:, None])
            else:
                coeff_lo, coeff_hi = down(-projected[1] - threshold[:, None]), up(-projected[0] - threshold[:, None])
            high = (coeff_lo + coeff_hi) >= 0
            chosen_lo = np.where(high, weight_high[0], weight_low[0])
            chosen_hi = np.where(high, weight_high[1], weight_low[1])
            signed_terms = down(np.where(coeff_lo >= 0, chosen_lo, chosen_hi) * coeff_lo)
            margin = sum_bounds(signed_terms)[0]
            delta_lo, delta_hi = down(chosen_lo - true_weight[1]), up(chosen_hi - true_weight[0])
            loss = up(np.maximum.reduce((delta_lo * coeff_lo, delta_hi * coeff_lo,
                                         delta_lo * coeff_hi, delta_hi * coeff_hi)))
            loss = np.maximum(loss, 0)
            costs = up(np.add.reduceat(loss[:, :-1], starts, axis=1) * (1 + 2**-36))
            floor = fractional_read_floor(costs, counts, np.maximum(0, margin))
            pair.append(np.where(margin >= 0, floor, 0))
        best = max(best, float(np.minimum(pair[0], pair[1]).max()))
    return float(np.clip(down(best / history), 0, 1))


def replay(args, output):
    rows = []
    case_fields = ("prompt", "layer", "group", "position")
    cases = {} if args.audit_cases is None else {
        tuple(case[f] for f in case_fields): case["bits"] for case in json.loads(args.audit_cases.read_text())
    }
    audited = set()
    for path in sorted(args.traces.glob("*/prompt.json")):
        prompt = json.loads(path.read_text())
        if (prompt["split"] != args.split or prompt["nominal_history_length"] != 16384
                or (args.prompt and prompt["id"] not in args.prompt)):
            continue
        for layer in sorted(path.parent.glob("layer_*.npz")):
            number = int(layer.stem.split("_")[-1])
            if args.layer and number not in args.layer:
                continue
            if cases and not any(case[:2] == (prompt["id"], number) for case in cases):
                continue
            with np.load(layer, allow_pickle=False) as data:
                q = expand_bf16(data["q"])
                k, v = data["k"], expand_bf16(data["v"])
                positions = data["query_positions"]
            if (q.shape != (4, 12, 128) or k.shape[1:] != (2, 128) or v.shape != k.shape
                    or positions.tolist() != prompt["query_positions"] or len(k) != prompt["length"]):
                raise ValueError(f"capture metadata disagree with tensors in {layer}")
            for group in range(2):
                k_group = np.ascontiguousarray(k[:, group])
                v_group = np.ascontiguousarray(v[:, group])
                for slot, position in enumerate(map(int, positions)):
                    case = (prompt["id"], number, group, position)
                    if cases and case not in cases:
                        continue
                    query = q[slot, 6 * group:6 * (group + 1)]
                    words, values = k_group[:position + 1], v_group[:position + 1]
                    row = dict(prompt=prompt["id"], workload=prompt["workload"], layer=number,
                               group=group, position=position, prefix={}, mass={})
                    if args.mass or args.suffix_records:
                        true_scores = scores(query, expand_bf16(words))
                    if args.mass:
                        true_weights = shifted_weights(true_scores, true_scores[1].max(axis=1))
                        row["mass"] = {str(block): mass_headroom(true_weights, block) for block in args.mass}
                    widths = cases.get(case, args.bits)
                    if widths:
                        norms_lo, norms_hi = norm_bounds(values)
                        value_lo, value_hi = float(norms_lo.max()), float(norms_hi.max())
                        if not 0 < value_lo <= value_hi < np.inf:
                            raise ArithmeticError(f"invalid normalized value scale for {layer}")
                        for bits in widths:
                            corners = prefix_corners(words, bits)
                            intervals = box_scores(query, *corners)
                            weight_low, weight_high = shifted_weights((intervals[0][0], intervals[1][1]),
                                                                      intervals[1][1].max(axis=1))
                            center, upper = centered_upper((weight_low, weight_high), values, norms_hi,
                                                           value_lo, value_hi)
                            audit = (query, corners, words, bits) if case in cases else None
                            lower, checked = completion_witness(intervals, values, center, norms_hi, value_hi,
                                                                args.attempts, audit)
                            if np.any(lower > upper):
                                raise ArithmeticError(f"inconsistent lower and upper radii for {layer}")
                            row["prefix"][str(bits)] = dict(lower=float(lower.max()), upper=float(upper.max()))
                            if args.suffix_records:
                                row["prefix"][str(bits)]["suffix_read_floor"] = suffix_read_floor(
                                    intervals, true_scores, values, center, value_hi, args.suffix_records)
                            if checked is not None:
                                row["prefix"][str(bits)]["independent_lower"] = checked
                                audited.add((case, bits))
                    output.write(json.dumps(row, allow_nan=False) + "\n")
                    rows.append(row)
        output.flush()
        print(f"{prompt['id']}: {len(rows)} cumulative groups", flush=True)
    if not rows:
        raise ValueError("no eligible rows")
    if audited != {(case, bits) for case, widths in cases.items() for bits in widths}:
        raise ValueError("some audit cases were absent or unchecked")
    return rows


def summarize(rows):
    panels = {}
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        prefix, mass = {}, {}
        for bits in sorted({bits for row in selected for bits in row["prefix"]}):
            entries = [row["prefix"][bits] for row in selected if bits in row["prefix"]]
            lower = [entry["lower"] for entry in entries]
            upper = [entry["upper"] for entry in entries]
            prefix[bits] = dict(lower=describe(lower), upper=describe(upper),
                                independent_completions=sum("independent_lower" in entry for entry in entries),
                                lower_above_tolerance=sum(x > .05 for x in lower),
                                upper_at_most_tolerance=sum(x <= .05 for x in upper),
                                lower_above_key_budget=sum(x > .005 for x in lower),
                                upper_at_most_key_budget=sum(x <= .005 for x in upper))
            if "suffix_read_floor" in entries[0]:
                floor = [entry["suffix_read_floor"] for entry in entries]
                prefix[bits]["suffix_read_floor"] = describe(floor)
                prefix[bits]["forced_groups"] = sum(x > 0 for x in floor)
        for block in selected[0]["mass"]:
            mass[block] = {name: describe([row["mass"][block][name] for row in selected])
                           for name in ("lower_share", "oracle_share")}
        panels[workload] = dict(groups=len(selected), prefix=prefix, mass=mass)
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--bits", nargs="*", type=int, default=[])
    parser.add_argument("--mass", nargs="*", type=int, default=[])
    parser.add_argument("--attempts", type=int, default=2)
    parser.add_argument("--audit-cases", type=Path)
    parser.add_argument("--suffix-records", type=int, default=0, help="atomic refinement size in tokens")
    args = parser.parse_args()
    if (not args.bits and not args.mass and args.audit_cases is None) or min(args.mass, default=1) < 1 or args.attempts < 1 or args.suffix_records < 0:
        parser.error("select a positive mass block or prefix width and at least one witness attempt")
    with args.output.open("w") as output:
        rows = replay(args, output)
    args.summary.write_text(json.dumps(summarize(rows), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
