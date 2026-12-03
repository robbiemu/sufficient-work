"""A posteriori bounds for the fixed full-shape native candidate scorer."""

from fractions import Fraction
import math
from time import perf_counter_ns

import numpy as np
import torch

import make_boundary_mix as mix


# For four layers of at most 1,024 inputs/outputs, a monomial visits at most
# 2*1,024+2*1,024+16 binary64 roundings. This exceeds the associated gamma.
ROUND_FACTOR = 2.0 ** -39
ABSOLUTE = 2.0 ** -500


def rounded_up(x):
    return np.nextafter(x, np.inf)


def max_word(direction):
    return max(float(block.abs().max()) for group in direction for block in group)


def make_anchor(model, source, validation, panel, mapping, packed_pair=None):
    start = perf_counter_ns()
    # A deterministic ordering different from each directed live panel.
    anchor_ids = torch.sort(panel).values.roll(17)
    if torch.equal(anchor_ids, panel):
        raise ArithmeticError("anchor must differ from the live ordered IDs in this check")
    ordered_validation = tuple(t[anchor_ids] for t in validation)
    direction, _ = mix.stock.cosine.validation_direction(model, ordered_validation)
    if packed_pair is not None:
        saved_direction = tuple(tuple(t.float() for t in group) for group in direction)
        direction = tuple(tuple(t.double() for t in group) for group in saved_direction)
    else:
        saved_direction = direction
    pool = tuple(t.index_select(0, mapping) for t in source)
    cache = mix.stock.cache_candidates(model, pool)
    full = mix.stock.fused.fused_reverse_scores(
        model[0], direction, mix.stock.fused.fused_prepare(model, pool))
    if not torch.equal(full[2].view(torch.int64), cache.norm_squares.view(torch.int64)):
        raise ArithmeticError("full-shape denominator changed")
    denom = cache.norm_squares.sqrt().numpy()
    if len(cache.activations) != 4 or not np.all(np.isfinite(denom) & (denom >= 2.0 ** -100)):
        raise ArithmeticError("the fixed native denominator/architecture gate failed")
    magnitude = np.zeros(len(mapping))
    for a, r in zip(cache.activations, cache.cotangents, strict=True):
        n, m = a.shape[1], r.shape[1]
        amax, rmax = a.abs().amax(1).numpy(), r.abs().amax(1).numpy()
        if (max(n, m) > 1024 or not np.isfinite(amax).all() or not np.isfinite(rmax).all()
                or max(amax.max(), rmax.max()) > 1024):
            raise ArithmeticError("the fixed native magnitude/architecture gate failed")
        products = rounded_up(np.maximum(1.0, amax) * rmax)
        magnitude = rounded_up(magnitude + rounded_up(((n + 1) * m) * products))
    coeff = rounded_up(magnitude / denom)
    if max_word(direction) > 1 or not np.isfinite(coeff).all():
        raise ArithmeticError("the anchor direction or coefficient exceeds its domain")
    retained = sum(t.numel() * t.element_size() for group in saved_direction for t in group)
    result = dict(ids=anchor_ids, direction=saved_direction, score=full[0].numpy(), coeff=coeff,
                  max_word=max_word(direction),
                  retained_tensor_bytes=retained + full[0].numel() * 8 + coeff.nbytes + anchor_ids.numel() * 8)
    if packed_pair is not None:
        selected = [t.index_select(0, packed_pair)
                    for t in (*cache.activations, *cache.cotangents, cache.norm_squares)]
        result["pair_slots"] = packed_pair.clone()
        result["pair_cache"] = mix.stock.CandidateCache(tuple(selected[:4]), tuple(selected[4:8]), selected[8])
        result["retained_tensor_bytes"] += sum(t.numel() * t.element_size() for t in (*selected, packed_pair))
    result["setup_ms"] = (perf_counter_ns() - start) / 1e6
    return result


def bound(anchor, direction):
    max_live = max_word(direction)
    diff = max(float((x - y).abs().max()) for a, b in zip(anchor["direction"], direction, strict=True)
               for x, y in zip(a, b, strict=True))
    if max_live > 1 or not math.isfinite(diff):
        raise ArithmeticError("the live direction exceeds its domain")
    # One analytical center and one rounding error for each native call.
    change = rounded_up(rounded_up(diff) + rounded_up(ROUND_FACTOR * rounded_up(max_live + anchor["max_word"])))
    radius = rounded_up(rounded_up(change * anchor["coeff"]) + 2 * ABSOLUTE)
    return np.nextafter(anchor["score"] - radius, -np.inf), rounded_up(anchor["score"] + radius), diff


def protected(lower, upper, prefix, pair_order, outside):
    prefix, pair_order, outside = (i.numpy() for i in (prefix, pair_order, outside))
    return bool(np.all(lower[prefix[:-1]] > upper[prefix[1:]])
                and lower[prefix[-1]] > upper[pair_order].max()
                and lower[pair_order].min() > upper[outside].max())


def certify(anchor, direction, norm, rows, lo, hi, prefix, pair_order, outside):
    start = perf_counter_ns()
    lower, upper, diff = bound(anchor, direction)
    separated = protected(lower, upper, prefix, pair_order, outside)
    pair_order = pair_order.numpy()
    strict_pair = bool(lower[pair_order[0]] > upper[pair_order[1]])
    gate_ms = (perf_counter_ns() - start) / 1e6
    # Offline magnitude summary, using exact dyadics on the two independent
    # enclosures and the actual native validation norm. This needs no live oracle.
    scale = rows * Fraction(float(norm))
    cap = max(max(abs(scale * Fraction(float(l)) - Fraction(float(y))),
                  abs(scale * Fraction(float(h)) - Fraction(float(x))))
              for l, h, x, y in zip(lower, upper, lo, hi, strict=True))
    return dict(anchor_panel_sha256=mix.witness.index_digest(anchor["ids"]),
                direction_max_abs_word_difference=diff, certifies_prefix_and_exteriors=separated,
                certifies_strict_two_row_order=strict_pair,
                strict_pair_lower_gap=float(np.nextafter(lower[pair_order[0]] - upper[pair_order[1]], -np.inf)),
                max_normalized_row_width=float(rounded_up(upper - lower).max()),
                anchor_discrepancy_cap=math.nextafter(float(cap), math.inf),
                retained_tensor_bytes=anchor["retained_tensor_bytes"], anchor_setup_ms=anchor["setup_ms"],
                direction_compare_and_gate_ms=gate_ms), lower, upper


def complete_pair(anchor, direction, pair):
    start = perf_counter_ns()
    if not torch.equal(anchor["pair_slots"], pair):
        raise ValueError("missing the requested full-map factors for this pair")
    cache = anchor["pair_cache"]
    dots = torch.zeros_like(cache.norm_squares)
    for a, r, w, b in reversed(list(zip(cache.activations, cache.cotangents, *direction, strict=True))):
        dots.add_(torch.addmm(b, a, w.T).mul_(r).sum(dim=1))
    scores = mix.stock.cosine.cosine_score(dots, cache.norm_squares)
    rank = mix.stock.topk.top_index(scores, 2)
    # The full-map factors and denominator words are identical by construction.
    # Each evaluation can differ from its common real polynomial by E.
    magnitude = anchor["coeff"][pair.numpy()]
    radius = rounded_up(rounded_up(magnitude * rounded_up(2 * ROUND_FACTOR * max_word(direction))) + 2 * ABSOLUTE)
    lower = np.nextafter(scores.numpy() - radius, -np.inf)
    upper = rounded_up(scores.numpy() + radius)
    gap = float(np.nextafter(lower[int(rank[0])] - upper[int(rank[1])], -np.inf))
    return (scores, dots, cache.norm_squares), dict(ordered_slots=pair[rank].tolist(),
            native_gap_lower=gap, strict=gap > 0, completion_ms=(perf_counter_ns() - start) / 1e6)
