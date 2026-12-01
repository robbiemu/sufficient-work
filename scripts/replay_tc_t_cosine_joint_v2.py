#!/usr/bin/env python3
"""Partial-numerator cosine selection against a fused exact reverse baseline.

Both paths compute the normalized mean validation gradient once per query.
The selective path uses the joint numerator/norm bound and a checked FP guard.
"""
import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import torch

import replay_tc_t_cosine_staged as common
import replay_tc_t_full_topk as topk


@dataclass
class Panel:
    activations: list
    factors: list
    masks: list
    residual: torch.Tensor
    local: list
    beta_sq: list


def prepare(model, direction, data, projected=False, with_bounds=True):
    weights, _ = model
    dw, db = direction
    logits, activations = topk.logits_and_inputs(model, data[0])
    masks = [activation > 0 for activation in activations[1:]]
    factors = [activation.square().sum(1) + 1 for activation in activations]
    local = []
    if not with_bounds:
        block_sq = []
    elif projected:
        local = [torch.addmm(d_bias, activation, d_weight.T)
                 for activation, d_weight, d_bias in zip(activations, dw, db, strict=True)]
        block_sq = [(injection * masks[l]).square().sum(1) / factors[l]
                    for l, injection in enumerate(local[:-1])]
    else:
        block_sq = [w.square().sum() + b.square().sum()
                    for w, b in zip(dw[:-1], db[:-1], strict=True)]
    beta_sq = [logits.new_zeros(())]
    for next_sq in block_sq:
        beta_sq.append(beta_sq[-1] + next_sq)
    residual = common.cross_entropy_residual(logits, data[1])
    if with_bounds:
        assert len(beta_sq) == len(weights)
    return Panel(activations, factors, masks, residual, local, beta_sq)


def score_envelope(dot, seen_sq, tail_sq, beta_sq, guard):
    """Exact-real cosine extrema when the unread gradient lies in a ball."""
    tiny = torch.finfo(dot.dtype).tiny
    beta = beta_sq.clamp_min(0).sqrt()
    radius = tail_sq.clamp_min(0).sqrt()
    total = (seen_sq + tail_sq).clamp_min(tiny).sqrt()

    def upper(numerator):
        endpoint = (numerator + beta * radius) / total
        critical = (numerator > 0) & (numerator * radius > beta * seen_sq)
        interior = (numerator.square() / seen_sq.clamp_min(tiny) + beta_sq).sqrt()
        return torch.where(critical, interior, endpoint)

    lo, hi = -upper(-dot), upper(dot)
    observed = seen_sq > 0
    lo = torch.where(observed, lo, -beta)
    hi = torch.where(observed, hi, beta)
    return lo.clamp(-1, 1) - guard, hi.clamp(-1, 1) + guard


def rank(weights, direction, panel, k, guard, op_bounds=None, truth=None, ledger=None):
    dw, db = direction
    rows = len(panel.residual)
    alive = torch.arange(rows, device=panel.residual.device)
    delta = panel.residual
    suffix_dot = delta.new_zeros(rows)
    suffix_sq = delta.new_zeros(rows)
    tails = [torch.zeros_like(panel.factors[0])]
    if op_bounds is not None:
        for layer in range(1, len(weights)):
            tails.append((tails[-1] + panel.factors[layer - 1]) * op_bounds[layer])

    def gather(array):
        if array.ndim == 0 or len(alive) == rows:
            return array
        return array.index_select(0, alive)

    for layer in reversed(range(len(weights))):
        if ledger is not None:
            ledger["read_rows"].append(len(alive))
        if panel.local:
            injection = gather(panel.local[layer])
        else:
            injection = torch.addmm(db[layer], gather(panel.activations[layer]), dw[layer].T)
        delta_sq = delta.square().sum(dim=1)
        suffix_dot = suffix_dot + (delta * injection).sum(dim=1)
        suffix_sq = torch.addcmul(suffix_sq, gather(panel.factors[layer]), delta_sq)
        if not layer:
            break

        if op_bounds is not None and len(alive) > k:
            tail_sq = delta_sq * gather(tails[layer])
            low, high = score_envelope(suffix_dot, suffix_sq, tail_sq,
                                       gather(panel.beta_sq[layer]), guard)
            if truth is not None:
                true = truth[alive.cpu()].to(device=delta.device)
                if not bool(((true >= low) & (true <= high)).all()):
                    error = torch.maximum(low - true, true - high).max()
                    raise ArithmeticError(f"Cosine interval missed CPU FP64 truth by {float(error)}")
            cutoff = torch.topk(low, k, sorted=False).values.amin()
            keep = torch.nonzero(high >= cutoff, as_tuple=True)[0]
            if len(keep) < len(alive):
                alive = alive.index_select(0, keep)
                delta = delta.index_select(0, keep)
                suffix_dot = suffix_dot.index_select(0, keep)
                suffix_sq = suffix_sq.index_select(0, keep)
        if ledger is not None:
            ledger["reverse_rows"].append(len(alive))
        delta = (delta @ weights[layer]) * gather(panel.masks[layer - 1])

    scores = common.cosine_score(suffix_dot, suffix_sq)
    if ledger is not None:
        ledger["ids"] = alive
        ledger["scores"] = scores
    return alive[topk.top_index(scores, k)]


def rank_anchored(weights, direction, panel, k, guard, depth=0, truth=None, ledger=None):
    """One screening pass with exact anchors and an uncapped tail-norm bound."""
    dw, db = direction
    total_rows = len(panel.residual)
    lut = torch.arange(total_rows, device=panel.residual.device)
    width = len(weights)
    final_prefix = width - 1 - depth
    read_counts = [0] * width
    reverse_counts = [0] * (width - 1)

    def at_rows(tensor, indices):
        if tensor.ndim == 0 or indices is None:
            return tensor
        return tensor.index_select(0, indices)

    def add_block(layer, indices, delta, dots, squares):
        read_counts[width - 1 - layer] += len(delta)
        if panel.local:
            injection = at_rows(panel.local[layer], indices)
        else:
            injection = torch.addmm(db[layer], at_rows(panel.activations[layer], indices), dw[layer].T)
        norms = torch.addcmul(squares, at_rows(panel.factors[layer], indices), delta.square().sum(1))
        return dots + (delta * injection).sum(1), norms

    def reverse_step(layer, indices, delta):
        reverse_counts[width - 1 - layer] += len(delta)
        return (delta @ weights[layer]) * at_rows(panel.masks[layer - 1], indices)

    delta = panel.residual
    dot, sq = delta.new_zeros(total_rows), delta.new_zeros(total_rows)
    for layer in range(width - 1, final_prefix - 1, -1):
        dot, sq = add_block(layer, None, delta, dot, sq)
        if layer > final_prefix:
            delta = reverse_step(layer, None, delta)

    def finish(rows):
        current = at_rows(delta, rows)
        dots, squares = at_rows(dot, rows), at_rows(sq, rows)
        for layer in range(final_prefix, 0, -1):
            current = reverse_step(layer, rows, current)
            dots, squares = add_block(layer - 1, rows, current, dots, squares)
        return common.cosine_score(dots, squares)

    partial = common.cosine_score(dot, sq)
    anchors = topk.top_index(partial, k)
    anchor_scores = finish(anchors)
    cutoff = anchor_scores.amin()
    optimistic = (partial.clamp_min(0).square() + panel.beta_sq[final_prefix]).sqrt().clamp(max=1) + guard
    if truth is not None:
        error = float((truth - optimistic.cpu().double()).max())
        if error > 0:
            raise ArithmeticError(f"An optimistic cosine score excluded the FP64 reference by {error}")
    keep = optimistic >= cutoff - guard
    keep[anchors] = False
    survivors = lut[keep]
    remaining = finish(survivors) if len(survivors) else anchor_scores[:0]
    ids = torch.cat((anchors, survivors))
    indices = torch.argsort(ids, stable=True)
    ids = ids[indices]
    scores = torch.cat((anchor_scores, remaining))[indices]
    if ledger is not None:
        ledger.update(read_rows=read_counts, reverse_rows=reverse_counts,
                      anchor_rows=len(anchors), nonanchor_survivors=len(survivors))
    return ids[topk.top_index(scores, k)]



def mac_report(weights, rows, ledger, projected=False):
    widths = [w.numel() for w in weights]
    injected = rows * sum(widths) if projected else sum(
        n * cost for n, cost in zip(ledger["read_rows"], reversed(widths), strict=True))
    reverse = sum(n * cost for n, cost in
                  zip(ledger["reverse_rows"], reversed(widths[1:]), strict=True))
    primal = rows * sum(widths)
    return {"read_rows": ledger["read_rows"], "reverse_rows": ledger["reverse_rows"],
            "candidate_primal_macs": primal, "candidate_injection_macs": injected,
            "candidate_reverse_macs": reverse, "candidate_total_macs": primal + injected + reverse}


def edge_cases(device, dtype, guard):
    payload = ((1.0, 2.0, 3.0, 0.25), (-1.0, 2.0, 3.0, 0.25),
               (1.0, 2.0, 0.0, 0.0), (0.0, 0.0, 4.0, 0.25),
               (0.0, 0.0, 0.0, 0.0), (-1.0, 1.0, 4.0, 0.0))
    dot, seen, tail, beta = torch.tensor(payload, dtype=dtype, device=device).T
    low, high = score_envelope(dot, seen, tail, beta, guard)
    fractions = torch.linspace(0, 1, 65, device=device, dtype=dtype)
    for sign in (-1, 1):
        radius = tail.sqrt()[:, None] * fractions
        q = dot[:, None] + sign * beta.sqrt()[:, None] * radius
        scores = common.cosine_score(q, seen[:, None] + radius.square())
        assert bool(((scores >= low[:, None]) & (scores <= high[:, None])).all())


def perform(fixture, args, device, dtype):
    reference, _, ref_order, oracle = common.fp64_reference(fixture, args.ks, audit_rows=16)
    model = common.moved_model(fixture, device, dtype)
    pool = common.moved(fixture.pool, device, dtype)
    validation = common.moved(fixture.validation, device, dtype)
    weights = model[0]
    guard = common.GUARDS[dtype]
    direction, _ = common.validation_direction(model, validation)
    gains = common.operator_bound_squares(weights)
    plain = prepare(model, direction, pool)
    projected = prepare(model, direction, pool, projected=True)
    diagnostics = {}
    fully_read = {"read_rows": [], "reverse_rows": []}
    rank(weights, direction, plain, max(args.ks), guard, ledger=fully_read)
    measured_error = float((fully_read["scores"].cpu().double() - reference).abs().max())
    if measured_error > guard:
        raise ArithmeticError(f"Fused exact scoring missed the CPU FP64 guard by {measured_error}")

    anchor_methods = (
        ("anchor", plain, 0), ("anchor_depth1", plain, 1),
        ("anchor_projected", projected, 0), ("anchor_projected_depth1", projected, 1),
    ) if args.anchors else ()
    for k in args.ks:
        expected = ref_order[:k]
        hot, counters = {}, {}
        for name, panel, bounds in (("fused", plain, None), ("joint", plain, gains),
                                    ("joint_projected", projected, gains)):
            ledger = {"read_rows": [], "reverse_rows": []}
            result = rank(weights, direction, panel, k, guard, bounds, reference, ledger)
            common.audit_equal(result, expected)
            counters[name] = mac_report(weights, len(pool[0]), ledger, projected=name.endswith("projected"))
            hot[name] = lambda panel=panel, bounds=bounds: rank(weights, direction, panel, k, guard, bounds)

        for name, panel, depth in anchor_methods:
            ledger = {}
            result = rank_anchored(weights, direction, panel, k, guard, depth, reference, ledger)
            common.audit_equal(result, expected)
            counters[name] = mac_report(weights, len(pool[0]), ledger, projected="projected" in name)
            counters[name].update(anchor_rows=ledger["anchor_rows"],
                                  nonanchor_survivors=ledger["nonanchor_survivors"])
            hot[name] = lambda panel=panel, depth=depth: rank_anchored(weights, direction, panel, k, guard, depth)

        def query(mode, refresh):
            current, _ = common.validation_direction(model, validation)
            op = None
            if mode.startswith("joint"):
                op = common.operator_bound_squares(weights) if refresh else gains
            panel = prepare(model, current, pool, projected="projected" in mode, with_bounds=mode != "fused")
            if mode.startswith("anchor"):
                return rank_anchored(weights, current, panel, k, guard, int(mode.endswith("depth1")))
            return rank(weights, current, panel, k, guard, op)

        one_shot = {name: lambda name=name: query(name, True) for name in hot}
        cached_weights = {name: lambda name=name: query(name, False) for name in hot}
        diagnostics[str(k)] = {
            "candidate_work": counters,
            "after_preparation": common.benchmark(hot, device, args, expected),
            "fresh": common.benchmark(one_shot, device, args, expected),
            "cached_operator_bounds": common.benchmark(cached_weights, device, args, expected),
        }
        print(fixture.name, k, "fresh",
              [round(x["median_ms"], 3) for x in diagnostics[str(k)]["fresh"].values()],
              "reverse",
              [x["reverse_rows"] for x in counters.values()], flush=True)

    return {"fixture": fixture.name, "details": fixture.details,
            "checkpoint_sha256": common.checkpoint_hash(fixture), "cpu_fp64_audit": oracle,
            "fused_max_abs_cosine_error": measured_error, "cases": diagnostics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    parser.add_argument("--fixtures", choices=common.FIXTURE_NAMES, nargs="+", default=common.FIXTURE_NAMES)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--anchors", action="store_true", help="also benchmark fixed anchor screening")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597 or min(args.threads, args.repeats) < 1 or args.warmup < 0:
        parser.error("Expected valid cutoff, thread count and repetitions")
    if sha256(args.digits.read_bytes()).hexdigest() != common.t3.DIGITS_SHA256:
        parser.error("Expected pinned scikit-learn digits archive")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device, dtype = torch.device(args.device), getattr(torch, args.dtype)
    report = {"script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "device": args.device, "dtype": args.dtype, "torch": torch.__version__,
              "repeats": args.repeats, "warmup": args.warmup, "threads": args.threads, "results": []}
    with torch.no_grad():
        edge_cases(device, dtype, common.GUARDS[dtype])
        for fixture in common.fixture_list(args.digits, args.fixtures):
            report["results"].append(perform(fixture, args, device, dtype))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
