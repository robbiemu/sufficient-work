#!/usr/bin/env python3
"""Lower-bound whole-page KV reads from indistinguishable BF16 completions.

For one query head and one unopened page of n >= 2 rows, put the maximizing
box corner on the first value and the minimizing corner on every other row.
Move that single maximizing corner to a second value to get the other
completion. Both preserve all coordinate extrema, the entire value array,
all other pages, and the local K/V. The normalized output separation equals

    (||v_first - v_other|| / Vmax) * (1-r) / (1 + (n-1)*r + Zout/exp(u)),

where u and ell are the maximizing and minimizing scores, r = exp(ell-u),
and Zout is the actual mass outside the page, including the current token.
If this exceeds 2/20, no common returned head vector can satisfy the 1/20
error guarantee. A deterministic policy on the original input must read each
page having such a witness. This uses the arbitrary BF16 input contract and
assumes no observations of unopened K/V beyond the supplied summaries.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, norm_bounds, positive_sum_bounds, scores, up
from kv_cert_reference import DenseReference, dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import global_norms, replay, shifted_weights
from replay_kv_decoder_headroom import (
    audit_order, history_pages, padded_pages, rank_pages, selected_page_order, stop_ledger,
)


# The binary64 nearest to 1/10 is greater than the exact threshold.
TWICE_TOLERANCE = 0.1


def exp_upper(x):
    return exp_bounds(x, x)[1]


def page_witnesses(query, keys, values, starts, sizes, low, high):
    """Return directed separation lower bounds [head,page] and witness offsets."""
    centers = np.repeat(values[starts], sizes, axis=0)
    magnitude_lower = np.maximum(0., down(np.abs(values[:-1] - centers)))
    distance_lower = norm_bounds(magnitude_lower)[0]
    padded = padded_pages(distance_lower[:, None], len(starts), fill=-1.)
    offsets = padded[:, :, 0].argmax(axis=1)
    scale_upper = global_norms(values)[3]  # The actual Vmax includes the local pair.
    if scale_upper == 0.:
        return np.zeros((len(query), len(starts))), offsets
    relative_distance = np.maximum(0., down(distance_lower[starts + offsets] / scale_upper))

    score_intervals = scores(query, keys)
    anchor = score_intervals[1].max(axis=1)
    weight_lo, weight_hi = shifted_weights(score_intervals, anchor)
    total_hi = positive_sum_bounds(weight_hi)[1][:, None]
    page_weights = padded_pages(weight_lo[:, :-1].T, len(starts))
    page_lo = positive_sum_bounds(page_weights, axis=1)[0].T
    outside_hi = up(total_hi - page_lo)

    ell, top = box_scores(query, low, high)
    # Dividing numerator and denominator by exp(u) avoids overflow from a
    # single very favorable corner. For a huge outside mass an infinite
    # upper denominator safely makes our certified separation zero.
    r_hi = np.minimum(1., exp_upper(np.minimum(0., up(ell[1] - top[0]))))
    outside_factor = exp_upper(up(anchor[:, None] - top[0]))
    with np.errstate(over="ignore", under="ignore"):
        outside_scaled_hi = up(outside_hi * outside_factor)
        denominator_hi = up(up(1. + up((sizes - 1) * r_hi)) + outside_scaled_hi)
        gap_lo = np.maximum(0., down(1. - r_hi))
        separation_lo = np.maximum(0., down(down(relative_distance * gap_lo) / denominator_hi))
    separation_lo[:, sizes < 2] = 0.
    return separation_lo, offsets


def explicit_check(query, keys, values, starts, sizes, low, high, head, page, offset, claim):
    """Check one witness by directly enclosing both dense completion outputs."""
    q = query[head:head + 1]
    first = int(starts[page])
    sl = slice(first, first + int(sizes[page]))
    positive = q[0] >= 0.
    favorable = np.where(positive, high[page], low[page])
    unfavorable = np.where(positive, low[page], high[page])
    constant = low[page] == high[page]
    original_box = np.stack((low[page], high[page])).view(np.uint64)
    refs = []
    for token in (first, first + int(offset)):
        alternative = keys.copy()
        alternative[sl] = unfavorable
        alternative[token] = favorable
        # A constant coordinate can contain both BF16 signs of zero. Keep
        # its original representations, which all give the same real score.
        alternative[sl, constant] = keys[sl, constant]
        _, _, observed_low, observed_high = history_pages(alternative[sl])
        observed_box = np.stack((observed_low[0], observed_high[0])).view(np.uint64)
        if not np.array_equal(original_box, observed_box):
            raise AssertionError("a completion changed key-box metadata")
        refs.append(dense_reference_bounds(q, alternative, values))
    a, b = refs
    delta = DenseReference(down(a.lower - b.upper), up(a.upper - b.lower), a.peak_square_units)
    sep_lo, sep_hi = reference_error_bounds(np.zeros_like(delta.lower), delta)
    if a.peak_square_units != b.peak_square_units:
        raise AssertionError("a completion changed the value scale")
    # Subtracting two dense output boxes can yield a wider enclosure than
    # the direct separation formula, especially when the two outputs agree
    # to many digits. Require independent verification of the decision.
    if sep_hi[0] < claim or (claim > TWICE_TOLERANCE and sep_lo[0] <= TWICE_TOLERANCE):
        raise AssertionError(f"fast separation lower {claim:.17g}, independent dense interval "
                             f"[{sep_lo[0]:.17g}, {sep_hi[0]:.17g}]")
    return {"page": int(page), "head_in_group": int(head), "first_token": first,
            "other_token": first + int(offset), "fast_lower": float(claim),
            "reference_separation_lower": float(sep_lo[0]),
            "reference_separation_upper": float(sep_hi[0])}


def evaluate_group(query, keys, values, *, check_witness=False):
    starts, sizes, low, high = history_pages(keys[:-1])
    if len(starts) == 0:
        raise ValueError("the replay requires a positive historical length")
    separation, offsets = page_witnesses(query, keys, values, starts, sizes, low, high)
    best = separation.max(axis=0)
    mandatory = best > TWICE_TOLERANCE
    box_order, priorities = rank_pages(query, low, high)
    order_check = audit_order(query, low, high, box_order, priorities)
    if order_check["order_disagreements"]:
        raise ValueError("binary64 page priorities differ from the exact BF16 order")

    def ledger(prefix, order):
        line = stop_ledger(prefix, order, starts, sizes, keys.shape[1], values.shape[1])
        return {"pages": line["opened_pages"], "tokens": line["opened_positions"],
                "raw_bytes": line["raw_prefix_bytes"],
                "base_bytes": line["prefix_plus_key_metadata_bytes"],
                "rich_bytes": line["prefix_plus_rich_metadata_bytes"]}

    # Put the mandatory pages first only to reuse the exact byte ledger.
    grouped = np.r_[np.flatnonzero(mandatory), np.flatnonzero(~mandatory)]
    methods = {"any_order": ledger(int(mandatory.sum()), grouped)}
    for name in ("pinned", "tail-first"):
        order = selected_page_order(box_order, sizes, name)
        hits = np.flatnonzero(mandatory[order])
        methods[name] = ledger(int(hits[-1]) + 1 if len(hits) else 0, order)

    result = {
        "history": len(keys) - 1, "pages": len(starts),
        "dense_bytes": 2 * (keys.shape[1] + values.shape[1]) * (len(keys) - 1),
        "mandatory_pages_bitmask_little_hex": np.packbits(mandatory, bitorder="little").tobytes().hex(),
        "eligible_pages": int((sizes >= 2).sum()), "order_check": order_check, "methods": methods,
    }
    if check_witness and np.any(mandatory):
        page = int(np.where(mandatory, best, np.inf).argmin())
        head = int(separation[:, page].argmax())
        result["independent_check"] = explicit_check(
            query, keys, values, starts, sizes, low, high, head, page, offsets[page], best[page],
        )
    return result


def self_check():
    # The first head has ell=0, u=2 after division by sqrt(4). The zero
    # coordinates still have nonconstant endpoints. The two dense outputs
    # are exactly +/-(exp(2)-1)/(exp(2)+2), with Vmax=1.
    query = np.array([[2., 0., 0., 0.], [0., 0., 0., 0.]])
    keys = np.array([[0., -2., 1., 0.], [2., 3., -1., -0.], [0., 0., 0., 0.]])
    values = np.array([[1.], [-1.], [0.]])
    row = evaluate_group(query, keys, values, check_witness=True)
    check = row["independent_check"]
    if (row["methods"]["any_order"]["tokens"] != 2 or check["head_in_group"] != 0
            or check["fast_lower"] <= 4. / 3.
            or evaluate_group(query * 0., keys, values)["methods"]["any_order"]["pages"]
            or evaluate_group(query, keys, values * 0.)["methods"]["any_order"]["pages"]
            or evaluate_group(query, keys[:2], values[:2])["methods"]["any_order"]["pages"]):
        raise AssertionError("tiny complementary-corner checks failed")
    return check


def summarize(rows, trace_root):
    workloads = {row["id"]: row["workload"]
                 for row in json.loads((trace_root / "manifest.json").read_text())["prompts"]}
    out = {}
    for workload in sorted({workloads[r["prompt"]] for r in rows}):
        subset = [r for r in rows if workloads[r["prompt"]] == workload]

        def quantiles(data):
            return dict(zip(("p50", "p95"), map(float, np.percentile(data, (50, 95), method="linear"))))

        summary = {
            "prompts": len({r["prompt"] for r in subset}), "groups": len(subset),
            "historical_pages": sum(r["pages"] for r in subset),
            "eligible_pages": sum(r["eligible_pages"] for r in subset),
            "mandatory_pages": sum(r["methods"]["any_order"]["pages"] for r in subset),
            "historical_tokens": sum(r["history"] for r in subset),
            "mandatory_tokens": sum(r["methods"]["any_order"]["tokens"] for r in subset),
            "groups_with_all_eligible_pages_witnessed": sum(
                r["methods"]["any_order"]["pages"] == r["eligible_pages"] for r in subset
            ),
        }
        for method in subset[0]["methods"]:
            results = [r["methods"][method] for r in subset]
            fields = {k: quantiles([result[k] for result in results]) for k in ("pages", "tokens")}
            for k in ("raw_bytes", "base_bytes", "rich_bytes"):
                fields[k + "_over_dense"] = quantiles([result[k] / r["dense_bytes"]
                                                        for result, r in zip(results, subset)])
            fields["all_history_required_groups"] = sum(
                x["pages"] == r["pages"] for x, r in zip(results, subset)
            )
            fields["at_least_dense_after_base_charge_groups"] = sum(
                x["base_bytes"] >= r["dense_bytes"] for x, r in zip(results, subset)
            )
            fields["at_least_dense_after_rich_charge_groups"] = sum(
                x["rich_bytes"] >= r["dense_bytes"] for x, r in zip(results, subset)
            )
            summary[method] = fields
        out[workload] = summary
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace_root", type=Path)
    parser.add_argument("output", type=Path, help="per-group JSONL")
    parser.add_argument("--summary", type=Path, help="per-workload p50/p95 JSON")
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--audit-first", type=int, default=0,
                        help="directly enclose both dense alternatives in the first N groups with witnesses")
    args = parser.parse_args()
    if args.audit_first < 0:
        parser.error("--audit-first must be nonnegative")
    checked = 0
    tiny = self_check()

    def evaluate(query, keys, values):
        nonlocal checked
        result = evaluate_group(query, keys, values, check_witness=checked < args.audit_first)
        checked += int("independent_check" in result)
        return result

    with args.output.open("w") as output:
        replay(args.trace_root, args.prompt, args.layer, [args.split], output, evaluate=evaluate)
    if not args.output.stat().st_size:
        parser.error("no trace groups matched the selection")
    if args.summary:
        with args.output.open() as f:
            rows = [json.loads(line) for line in f]
        result = {"tiny_exact_case": tiny, "checked_capture_groups": checked,
                  "workloads": summarize(rows, args.trace_root)}
        args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
