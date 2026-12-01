#!/usr/bin/env python3
"""Verify a fixed-size cosine shortlist and fall back to exact reverse scoring."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

import replay_tc_t_cosine_fused as fused
import replay_tc_t_cosine_joint_v2 as joint
import replay_tc_t_cosine_staged as cosine
import replay_tc_t3 as t3
import replay_tc_t_full_topk as topk


@dataclass
class Prefix:
    panel: joint.Panel
    layer: int
    residual: torch.Tensor
    dot: torch.Tensor
    squared: torch.Tensor
    upper: torch.Tensor


@dataclass
class Shortlist:
    prefix: Prefix
    ids: torch.Tensor
    passes: torch.Tensor
    outside_upper: torch.Tensor
    inside_exact_kth: torch.Tensor


def candidate_prefix(model, direction, pool, depth):
    panel = joint.prepare(model, direction, pool, projected=True)
    weights = model[0]
    residual = panel.residual
    dots = residual.new_zeros(len(residual))
    squared = torch.zeros_like(dots)
    first_unread = len(weights) - 2 - depth
    for layer in range(len(weights) - 1, first_unread, -1):
        dots.add_((residual * panel.local[layer]).sum(1))
        squared.addcmul_(panel.factors[layer], residual.square().sum(1))
        if layer > first_unread + 1:
            residual = residual @ weights[layer]
            residual.mul_(panel.masks[layer - 1])
    partial_score = cosine.cosine_score(dots.clamp_min(0), squared)
    upper = (partial_score.square() + panel.beta_sq[first_unread + 1]).sqrt().clamp_max(1)
    return Prefix(panel, first_unread + 1, residual, dots, squared, upper)


def exact_remaining(weights, prefix, ids=None):
    panel = prefix.panel

    def rows(x):
        return x if ids is None else x.index_select(0, ids)

    residual = rows(prefix.residual)
    dots, squared = rows(prefix.dot), rows(prefix.squared)
    if ids is None:
        dots, squared = dots.clone(), squared.clone()
    for layer in range(prefix.layer, 0, -1):
        residual = residual @ weights[layer]
        residual.mul_(rows(panel.masks[layer - 1]))
        dots.add_((residual * rows(panel.local[layer - 1])).sum(1))
        squared.addcmul_(rows(panel.factors[layer - 1]), residual.square().sum(1))
    return cosine.cosine_score(dots, squared)


def screen(model, direction, pool, depth, budget, k, guard):
    prefix = candidate_prefix(model, direction, pool, depth)
    rows = len(prefix.upper)
    count = min(rows, budget + 1)
    optimistic, ids = torch.topk(prefix.upper, count, sorted=True)
    # Upper-key ties may enter the shortlist in any order. The strict verifier
    # handles outsiders, and sorting row IDs first fixes ties among exact scores.
    chosen = torch.sort(ids[:budget]).values
    scores = exact_remaining(model[0], prefix, chosen)
    ranked = topk.top_index(scores, k)
    answer = chosen.index_select(0, ranked)
    kth = scores.index_select(0, ranked[-1:]).squeeze(0)
    if budget < rows:
        outside = optimistic[-1]
        good = kth > outside + 2 * guard
    else:
        outside = optimistic.new_full((), -torch.inf)
        good = optimistic.new_ones((), dtype=torch.bool)
    return Shortlist(prefix, answer, good, outside, kth)


def eager_shortlist(model, validation, pool, depth, budget, k, guard):
    direction, _ = cosine.validation_direction(model, validation)
    attempt = screen(model, direction, pool, depth, budget, k, guard)
    if bool(attempt.passes.item()):
        return attempt.ids
    return topk.top_index(exact_remaining(model[0], attempt.prefix), k)


@dataclass
class Capture:
    graph: torch.cuda.CUDAGraph
    output: object
    side_warmup_ms: float
    capture_ms: float

    def replay(self):
        self.graph.replay()
        return self.output

    def timing(self):
        return dict(side_warmup_ms=self.side_warmup_ms, capture_ms=self.capture_ms)


def capture(operation, device, warmups):
    # PyTorch CUDA graphs retain addresses. Every input, retained Prefix,
    # output, and capture object is held until the paired timing completes.
    with torch.cuda.device(device):
        torch.cuda.synchronize(device)
        start = perf_counter()
        side = torch.cuda.Stream(device=device)
        current = torch.cuda.current_stream(device)
        side.wait_stream(current)
        with torch.cuda.stream(side):
            for _ in range(warmups):
                operation()
        current.wait_stream(side)
        torch.cuda.synchronize(device)
        warmed = perf_counter()
        graph = torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph, stream=side):
            output = operation()
        torch.cuda.synchronize(device)
        end = perf_counter()
    return Capture(graph, output, 1000 * (warmed - start), 1000 * (end - warmed))


def graph_shortlist(model, validation, pool, depth, budget, k, guard, device, warmups):
    def candidate():
        direction, _ = cosine.validation_direction(model, validation)
        return screen(model, direction, pool, depth, budget, k, guard)

    screened = capture(candidate, device, warmups)
    _, initialized_ms = t3.measure(screened.replay, device)
    fallback = capture(lambda: topk.top_index(exact_remaining(model[0], screened.output.prefix), k),
                       device, warmups)

    def run():
        attempt = screened.replay()
        return attempt.ids if bool(attempt.passes.item()) else fallback.replay()

    setup = dict(shortlist=screened.timing(), fallback=fallback.timing(),
                 initializing_screened_outputs_ms=initialized_ms)
    return run, screened, setup


def audit_edge_cases(device, dtype):
    model = t3.model_tensors(([[1.0]], [[1.0], [-1.0]]), ([0.0], [0.0, 0.0]))
    model = tuple(tuple(p.to(device=device, dtype=dtype) for p in group) for group in model)
    x = torch.zeros((6, 1), dtype=dtype, device=device)
    y = torch.tensor([1, 0, 1, 0, 1, 0], device=device)
    for validation, cases in (
        ((x[:1], y[1:2]), ((2, 2, False, [1, 3]), (2, 3, True, [1, 3]),
                            (4, 5, False, [1, 3, 5, 0]))),
        ((x[:2], y[:2]), ((3, 4, False, [0, 1, 2]), (3, 6, True, [0, 1, 2]))),
    ):
        direction, _ = cosine.validation_direction(model, validation)
        for depth in (0, 1):
            for k, b, certified, ids in cases:
                guard = cosine.GUARDS[dtype]
                attempt = screen(model, direction, (x, y), depth, b, k, guard)
                if bool(attempt.passes.item()) != certified:
                    raise AssertionError("the fixed shortlist changed its tie/zero fallback behavior")
                actual = eager_shortlist(model, validation, (x, y), depth, b, k, guard)
                cosine.audit_equal(actual, torch.tensor(ids))


def setup_ms(record):
    return record["side_warmup_ms"] + record["capture_ms"]


def fixture_report(fixture, device, dtype, args):
    model = cosine.moved_model(fixture, device, dtype)
    pool, validation = (cosine.moved(data, device, dtype) for data in (fixture.pool, fixture.validation))
    reference, _, order, oracle = cosine.fp64_reference(fixture, args.ks, args.audit_rows)
    guard = cosine.GUARDS[dtype]
    mean, _ = cosine.validation_direction(model, validation)
    prefix = candidate_prefix(model, mean, pool, args.depth)
    upper_cpu = prefix.upper.cpu().double()
    if not bool((upper_cpu + guard >= reference).all()):
        raise ArithmeticError("projected prefix upper bound missed a CPU FP64 reference score")
    exact = exact_remaining(model[0], prefix).cpu().double()
    if float((exact - reference).abs().max()) > guard:
        raise ArithmeticError("fallback exact cosine exceeded the CPU FP64 audit guard")

    def baseline(k):
        direction, _ = cosine.validation_direction(model, validation)
        return fused.fused_rank(model[0], direction, fused.fused_prepare(model, pool), k)

    prep = None if args.audit_only else cosine.benchmark({
        "common_validation_mean": lambda: cosine.validation_direction(model, validation),
        "fused_candidate_primal": lambda: fused.fused_prepare(model, pool),
        "candidate_primal_and_projected_prefix": lambda: candidate_prefix(model, mean, pool, args.depth),
    }, device, args)
    capture_enabled = device.type == "cuda" and not args.no_graph and not args.audit_only
    cases = []
    for k in args.ks:
        expected = order[:k]
        cosine.audit_equal(topk.top_index(exact, k), expected)
        eager_ops = {"fused": lambda: baseline(k)}
        graph_ops, graph_setup, budgets = {}, {}, []
        if capture_enabled:
            full = capture(lambda: baseline(k), device, args.capture_warmup)
            graph_ops["fused"] = full.replay
            graph_setup["fused"] = full.timing()
        for extra in args.extras:
            b = min(len(reference), k + extra)
            name = f"shortlist_{extra}"
            observed = screen(model, mean, pool, args.depth, b, k, guard)
            passes = bool(observed.passes.item())
            if passes:
                cosine.audit_equal(observed.ids, expected)
            eager_ops[name] = lambda b=b: eager_shortlist(model, validation, pool, args.depth, b, k, guard)
            decision = dict(extra_rows=extra, exact_shortlist_rows=b, certifies=passes,
                            charged_exact_tail_rows=b if passes else b + len(reference),
                            reference_rows_required_for_strict_guard=int(
                                (upper_cpu + 2 * guard >= reference[order[k - 1]]).sum()),
                            exact_shortlist_kth=float(observed.inside_exact_kth),
                            excluded_upper=float(observed.outside_upper) if b < len(reference) else None)
            if capture_enabled:
                run, captured, setup = graph_shortlist(model, validation, pool, args.depth, b, k,
                                                       guard, device, args.capture_warmup)
                graph_ops[name] = run
                graph_setup[name] = setup
                audited = run()
                cosine.audit_equal(audited, expected)
                decision["graph_certifies"] = bool(captured.output.passes.item())
                if decision["graph_certifies"] != passes:
                    raise ArithmeticError("graph and eager certification disagreed on the frozen inputs")
            budgets.append(decision)

        eager_times = None if args.audit_only else cosine.benchmark(eager_ops, device, args, expected)
        graph_times = cosine.benchmark(graph_ops, device, args, expected) if capture_enabled else None
        if capture_enabled:
            for decision in budgets:
                variant = f"shortlist_{decision['extra_rows']}"
                setup = graph_setup[variant]
                extra_setup = (setup_ms(setup["shortlist"]) + setup_ms(setup["fallback"])
                               + setup["initializing_screened_outputs_ms"]
                               - setup_ms(graph_setup["fused"]))
                saving = graph_times["fused"]["median_ms"] - graph_times[variant]["median_ms"]
                decision["graph_additional_setup_ms"] = extra_setup
                decision["graph_queries_to_repay_setup_at_median"] = (
                    max(1, int(extra_setup // saving) + 1) if saving > 0 else None
                )
        summaries = []
        for method, times in (("eager", eager_times), ("graph", graph_times)):
            if times is not None:
                summaries.append(f"{method} " + "/".join(f"{m['median_ms']:.3f}" for m in times.values()))
        print(f"{fixture.name} k={k} caps "
              + "/".join(str(v["certifies"]) for v in budgets)
              + " " + " ".join(summaries), flush=True)
        cases.append(dict(k=k, budgets=budgets, eager_wall=eager_times,
                          graph_wall=graph_times, graph_setup_wall=graph_setup or None,
                          ordered_top_k_sha256=sha256(expected.numpy().astype("<i8").tobytes()).hexdigest()))
    return dict(fixture=fixture.name, details=fixture.details,
                checkpoint_sha256=cosine.checkpoint_hash(fixture),
                oracle=oracle, prep_wall=prep, cases=cases)


def fixtures(args):
    if tuple(args.wide_seeds) == (19,) and args.wide_widths is None:
        yield from cosine.fixture_list(args.digits, args.fixtures)
        return
    small = [name for name in args.fixtures if name.startswith("digits")]
    yield from cosine.fixture_list(args.digits, small)
    widths = (args.wide_widths if args.wide_widths is not None else
              [width for width in (192, 384) if f"wide{width}" in args.fixtures])
    if not widths:
        return
    data = np.loadtxt(args.digits, delimiter=",")
    for seed in args.wide_seeds:
        for width in widths:
            model, datasets, split_hashes, training_seconds = cosine.wide_fixture(data, seed, width)
            yield t3.Fixture(
                f"digits_{seed}_w{width}", *model, datasets[1], datasets[2],
                {"seed": seed, "width": width, "anchor_steps": 160, "train_rows": 900,
                 "split_sha256": split_hashes, "training_wall_seconds": training_seconds,
                 "digits_sha256": t3.DIGITS_SHA256},
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float32")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--capture-warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--extras", type=int, nargs="+", default=(15, 63, 127))
    parser.add_argument("--depth", type=int, choices=(0, 1), default=1)
    parser.add_argument("--fixtures", nargs="+", choices=cosine.FIXTURE_NAMES, default=("wide192", "wide384"))
    parser.add_argument("--wide-seeds", type=int, choices=t3.DIGIT_SEEDS, nargs="+", default=(19,))
    parser.add_argument("--wide-widths", type=int, choices=(192, 384, 768, 1024), nargs="+",
                        help="override wide model widths while keeping the 160-update fit")
    parser.add_argument("--audit-rows", type=int, default=24)
    parser.add_argument("--no-graph", action="store_true")
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597 or min(args.extras) < 0:
        parser.error("expected 1 <= k < 597 and nonnegative extra shortlist rows")
    if min(args.threads, args.repeats, args.capture_warmup, args.audit_rows) < 1 or args.warmup < 0:
        parser.error("invalid timing or audit options")
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        parser.error("the input does not match the pinned scikit-learn 1.7.2 digits.csv.gz")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device, dtype = torch.device(args.device), getattr(torch, args.dtype)
    if device.type not in ("cpu", "cuda"):
        parser.error("expected a CPU or CUDA device")
    report = dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  joint_script_sha256=sha256(Path(joint.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, numpy=np.__version__, device=str(device), dtype=args.dtype,
                  threads=args.threads, warmup=args.warmup, capture_warmup=args.capture_warmup,
                  repeats=args.repeats, standalone_graphs=not args.no_graph and device.type == "cuda",
                  depth=args.depth, extras=args.extras, wide_seeds=args.wide_seeds,
                  wide_width_override=args.wide_widths, results=[])
    with torch.no_grad():
        audit_edge_cases(device, dtype)
        for fixture in fixtures(args):
            report["results"].append(fixture_report(fixture, device, dtype, args))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
