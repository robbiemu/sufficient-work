"""Compare a two-row native CPU FP64 repair with the pinned 589-row reference."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
from time import perf_counter_ns

import numpy as np
import torch

import anchor
import make_boundary_mix as mix


def gather(rows, indices):
    return tuple(row.index_select(0, indices) for row in rows)


def elapsed_ms(start):
    return (perf_counter_ns() - start) / 1e6


def rank_certificate(tables, pad, panel, mapping):
    runner = mix.runner
    counts = runner.count_rows(panel, torch.ones_like(panel), tables.shape[-1])
    sums = tables @ counts.double()
    lo = torch.nextafter(sums[0] - pad, torch.full_like(pad, -torch.inf))[mapping]
    hi = torch.nextafter(sums[1] + pad, torch.full_like(pad, torch.inf))[mapping]
    if not (torch.isfinite(lo) & torch.isfinite(hi) & (lo <= hi)).all():
        raise ArithmeticError("invalid coefficient bound")
    rank = runner.stock.topk.top_index(lo, len(lo))
    kth_lower = lo[rank[4]]
    possible = torch.where(hi >= kth_lower)[0]
    if len(possible) != 6:
        raise ArithmeticError("more or fewer than six possible winners")
    prefix = rank[:4]
    pair = possible[~torch.isin(possible, prefix)]
    outside = torch.where(~torch.isin(torch.arange(len(mapping)), possible))[0]
    margins = [
        *list(lo[prefix[:-1]] - hi[prefix[1:]]),
        lo[prefix[-1]] - hi[pair].max(),
        lo[pair].min() - hi[outside].max(),
    ]
    # A common bound on the absolute difference between each scaled native
    # score and its true real coefficient sum can widen both compared endpoints.
    allowed = math.nextafter(min(float(x) for x in margins), -math.inf) / 2
    if allowed <= 0:
        raise ArithmeticError("the four prefix slots or 583 exclusions are unresolved")
    return lo, hi, prefix, pair, outside, allowed


def native_words(values, idx):
    return {name: [float(value[i]).hex() for i in idx]
            for name, value in zip(("score", "dot", "squared_norm"), values, strict=True)}


def ordered_direction(model, validation, panel):
    direction, norm = mix.stock.cosine.validation_direction(model, gather(validation, panel))
    if not torch.isfinite(norm) or norm <= 0:
        raise ArithmeticError("invalid native direction norm")
    return direction, norm


def score_rows(model, direction, source, sources):
    prepared = mix.stock.fused.fused_prepare(model, gather(source, sources))
    return mix.stock.fused.fused_reverse_scores(model[0], direction, prepared)


def direction_digest(direction):
    digest = sha256()
    for group in direction:
        for tensor in group:
            digest.update(tensor.numpy().tobytes())
    return digest.hexdigest()


def charged_query(model, source, validation, tables, pad, panel, mapping, cache):
    """Timed finite stress policy, including cold construction or a full stable tie."""
    start = perf_counter_ns()
    _, _, prefix, pair, outside, _ = rank_certificate(tables, pad, panel, mapping)
    key = (mix.witness.index_digest(mapping), mix.witness.index_digest(torch.sort(panel).values), tuple(pair.tolist()))
    cold = key not in cache
    if cold:
        cache[key] = anchor.make_anchor(model, source, validation, panel, mapping, packed_pair=pair)
    direction, _ = ordered_direction(model, validation, panel)
    lower, upper, _ = anchor.bound(cache[key], direction)
    repair = None
    if anchor.protected(lower, upper, prefix, pair, outside):
        _, completion = anchor.complete_pair(cache[key], direction, pair)
        if completion["strict"]:
            repair = [*prefix.tolist(), completion["ordered_slots"][0]]
    full_fallback = repair is None
    if full_fallback:
        scores, _, _ = score_rows(model, direction, source, mapping)
        repair = mix.stock.topk.top_index(scores, mix.refresh.K).tolist()
    return dict(cold=cold, full_fallback=full_fallback, order=repair, wall_ms=elapsed_ms(start))


def run_case(model, source, validation, tables, pad, case, panel, mapping, expected, anchors):
    start = perf_counter_ns()
    lo, hi, prefix, pair, outside, allowed = rank_certificate(tables, pad, panel, mapping)
    table_ms = elapsed_ms(start)
    start = perf_counter_ns()
    direction, norm = ordered_direction(model, validation, panel)
    direction_ms = elapsed_ms(start)
    start = perf_counter_ns()
    tiny = score_rows(model, direction, source, mapping[pair])
    # torch.where returned pair slots in ascending physical order.
    pair_order = pair[mix.stock.topk.top_index(tiny[0], len(pair))]
    returned = torch.cat((prefix, pair_order[:1]))
    pair_ms = elapsed_ms(start)
    base_key = (mix.witness.index_digest(mapping), mix.witness.index_digest(torch.sort(panel).values))
    anchor_key = (*base_key, "fp64")
    new_anchor = anchor_key not in anchors
    if new_anchor:
        anchors[anchor_key] = anchor.make_anchor(model, source, validation, panel, mapping)
    anchor_report, anchor_lo, anchor_hi = anchor.certify(
        anchors[anchor_key], direction, norm, len(panel), lo, hi, prefix, pair_order, outside)
    anchor_report["setup_charged_this_query"] = new_anchor
    packed_key = (*base_key, "fp32", tuple(pair.tolist()))
    new_packed = packed_key not in anchors
    if new_packed:
        anchors[packed_key] = anchor.make_anchor(model, source, validation, panel, mapping, packed_pair=pair)
    packed = anchors[packed_key]
    packed_report, packed_lo, packed_hi = anchor.certify(
        packed, direction, norm, len(panel), lo, hi, prefix, pair_order, outside)
    packed_report["setup_charged_this_query"] = new_packed
    retained_words, completion = anchor.complete_pair(packed, direction, pair)
    packed_report["two_row_completion"] = completion
    start = perf_counter_ns()
    direction_ref, norm_ref = ordered_direction(model, validation, panel)
    ref = score_rows(model, direction_ref, source, mapping)
    ref_order = mix.stock.topk.top_index(ref[0], len(mapping))
    full_ms = elapsed_ms(start)
    if direction_digest(direction) != direction_digest(direction_ref) or norm.item() != norm_ref.item():
        raise ArithmeticError("ordered direction words changed on independent recomputation")
    if ref_order[:5].tolist() != expected.tolist():
        raise ArithmeticError("the full native reference diverged from pinned order")
    ref_scores = ref[0].numpy()
    if not all(np.all((left <= ref_scores) & (ref_scores <= right))
               for left, right in ((anchor_lo, anchor_hi), (packed_lo, packed_hi))):
        raise ArithmeticError("anchored enclosure excluded native scores")
    if (not anchor_report["certifies_prefix_and_exteriors"]
            or anchor_report["certifies_strict_two_row_order"] != (case != "duplicate")
            or anchor_report["anchor_discrepancy_cap"] >= allowed):
        raise ArithmeticError("anchored separation failed the directed expectation")
    required_pair = [0, 403] if case == "duplicate" else [143, 190]
    if pair.tolist() != required_pair or len(outside) != 583:
        raise ArithmeticError("unexpected ambiguous slots or exclusions")
    if case == "duplicate" and not torch.equal(mapping[pair[0]], mapping[pair[1]]):
        raise ArithmeticError("duplicate control fields changed")
    if any(not torch.isfinite(t).all() for t in (*ref, *tiny)):
        raise ArithmeticError("nonfinite native result")
    # Offline per-ordered-panel audit. For a real value anywhere in [lo, hi],
    # the furthest endpoint gives a bound on its distance from the scaled
    # full-call native word. Compute this using exact dyadics before rounding up.
    scale = len(panel) * Fraction(float(norm_ref))
    caps = [max(abs(scale * Fraction(float(s)) - Fraction(float(l))),
                abs(scale * Fraction(float(s)) - Fraction(float(h))))
            for s, l, h in zip(ref[0], lo, hi, strict=True)]
    cap = math.nextafter(float(max(caps)), math.inf)
    if cap >= allowed:
        raise ArithmeticError("the full-oracle cap cannot separate the prefix and exterior")
    full_words = native_words(ref, pair)
    tiny_words = native_words(tiny, range(len(pair)))
    packed_report["completion_words"] = native_words(retained_words, range(len(pair)))
    packed_report["completion_words_equal_full"] = packed_report["completion_words"] == full_words
    if not (packed_report["certifies_prefix_and_exteriors"] and not packed_report["certifies_strict_two_row_order"]
            and completion["strict"] == (case != "duplicate") and completion["ordered_slots"] == pair_order.tolist()
            and packed_report["completion_words_equal_full"]):
        raise ArithmeticError(f"packed anchor / full-factor pair gate diverged: {packed_report}")
    return dict(case=case, panel_sha256=mix.witness.index_digest(panel),
                mapping_sha256=mix.witness.index_digest(mapping), slots=len(mapping),
                validation_rows=len(panel), direction_sha256=direction_digest(direction),
                native_direction_norm_hex=float(norm).hex(), prefix=prefix.tolist(),
                pair=pair.tolist(), pair_source_ids=mapping[pair].tolist(), exclusions=len(outside),
                full_top_six=ref_order[:6].tolist(), repair_top_five=returned.tolist(),
                rank_equal=torch.equal(returned, ref_order[:5]),
                full_words=full_words, two_row_words=tiny_words,
                words_equal={k: [x == y for x, y in zip(full_words[k], tiny_words[k], strict=True)]
                             for k in full_words},
                native_cutoff_gap=float(ref[0][ref_order[4]] - ref[0][ref_order[5]]),
                two_row_cutoff_gap=float(tiny[0].max() - tiny[0].min()),
                anchor=anchor_report, fp32_anchor=packed_report,
                uniform_discrepancy_must_be_below=allowed, full_oracle_offline_cap=cap,
                local_diagnostic_ms=dict(table_and_candidate_search=table_ms,
                                         ordered_validation_direction=direction_ms,
                                         pair_gather_prepare_score_and_rank=pair_ms,
                                         independent_full_direction_score_and_rank=full_ms))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    stock_path = Path(mix.__file__).parent / "device-fixture.npz"
    with torch.no_grad():
        arrays, manifest = mix.build_mix(stock_path, mix.witness.FIXTURE_SHA256)
        if manifest["schedule_sha256"] != "d59479f19b4ee098cca32739621e4ed9e669d08c107dcf5d0a3d6b3834a40683":
            raise ArithmeticError("mixed schedule diverged")
        weights, biases = [tuple(torch.from_numpy(arrays[f"{name}_{i}"]) for i in range(4))
                           for name in ("weight", "bias")]
        source, validation = [tuple(torch.from_numpy(arrays[f"{name}_{field}"])
                                    for field in ("features", "labels"))
                              for name in ("source", "validation")]
        fixture = mix.stock.t3.Fixture("digits_37_w1024", weights, biases, validation, source, {})
        model = mix.stock.cosine.moved_model(fixture, "cpu", torch.float64)
        source, validation = (mix.stock.cosine.moved(rows, "cpu", torch.float64)
                              for rows in (source, validation))
        tables, pad = (torch.from_numpy(x) for x in mix.runner.table_inputs(
            arrays["table_lo"], arrays["table_hi"], len(validation[0])))
        cases = [(str(i), i, arrays["directed_state_maps"][0], arrays["directed_native_orders"][0, i])
                 for i in manifest["refusal_panel_indices"]]
        cases.append(("duplicate", int(arrays["tie_panel_index"]), arrays["tie_state_map"],
                      arrays["tie_native_order"]))
        anchors = {}
        results = [run_case(model, source, validation, tables, pad, name,
                            torch.from_numpy(arrays["panel_rows"][i]), torch.from_numpy(mapping), expected, anchors)
                   for name, i, mapping, expected in cases]
        # Deliberately reuse a distant direction. A native interval around the
        # distinct-cutoff anchor should refuse this bootstrap query.
        distant_panel = torch.from_numpy(arrays["panel_rows"][0])
        distant_direction, _ = ordered_direction(model, validation, distant_panel)
        distinct_anchor = next(iter(anchors.values()))
        distant_lo, distant_hi, distant_difference = anchor.bound(distinct_anchor, distant_direction)
        bootstrap = arrays["directed_native_orders"][0, 0]
        rest = np.setdiff1d(np.arange(len(distant_lo)), bootstrap)
        distant_pass = bool(np.all(distant_lo[bootstrap[:-1]] > distant_hi[bootstrap[1:]])
                            and distant_lo[bootstrap[-1]] > distant_hi[rest].max())
        if distant_pass:
            raise ArithmeticError("distant anchor control unexpectedly certified this bootstrap")
        policy_cache = {}
        charged = []
        for repeat in range(3):
            for name, i, mapping, expected in cases:
                event = charged_query(model, source, validation, tables, pad,
                                      torch.from_numpy(arrays["panel_rows"][i]), torch.from_numpy(mapping), policy_cache)
                if event["order"] != expected.tolist() or event["full_fallback"] != (name == "duplicate"):
                    raise ArithmeticError("charged repair disagrees with the full stable reference or branch")
                charged.append(dict(repeat=repeat, case=name, **event))
    receipt = dict(python=platform.python_version(), host=platform.machine(), torch=torch.__version__,
                   numpy=np.__version__, torch_threads=torch.get_num_threads(),
                   fixture_sha256=manifest["stock_fixture_sha256"], checkpoint_sha256=manifest["checkpoint_sha256"],
                   schedule_sha256=manifest["schedule_sha256"], probe_sha256=mix.witness.digest(__file__),
                   anchor_sha256=mix.witness.digest(anchor.__file__),
                   fused_sha256=mix.witness.digest(mix.stock.fused.__file__),
                   stable_rank_sha256=mix.witness.digest(mix.stock.topk.__file__),
                   distant_anchor_control=dict(panel=0, certifies_pinned_order=distant_pass,
                                               direction_max_abs_word_difference=distant_difference),
                   charged_policy=dict(calls=charged, retained_tensor_bytes=sum(
                       state["retained_tensor_bytes"] for state in policy_cache.values())),
                   rows=results, all_ranks_equal=all(r["rank_equal"] for r in results),
                   all_words_equal=all(all(all(v) for v in r["words_equal"].values()) for r in results))
    with args.output.open("x") as output:
        json.dump(receipt, output, indent=2, allow_nan=False)
        output.write("\n")
    print("ranks", receipt["all_ranks_equal"], "words", receipt["all_words_equal"])


if __name__ == "__main__":
    main()
