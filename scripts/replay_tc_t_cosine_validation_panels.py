#!/usr/bin/env python3
"""Replay CUDA graphs with equal-shape validation panels copied into shared buffers."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, median

import numpy as np
import torch

import replay_tc_t_cosine_fused as fused
import replay_tc_t_cosine_shortlist as shortlist
import replay_tc_t_cosine_staged as cosine
import replay_tc_t3 as t3
import replay_tc_t_full_topk as topk


WIDTH = 1024
SEEDS = (37, 83)
KS = (5, 64)
EXTRAS = (15, 63, 127)
DEPTH = 1
BOOTSTRAPS = 12
PANEL_SEED = 20261201
DTYPE = torch.float32


@dataclass
class Panel:
    name: str
    kind: str
    index_hash: str
    host_inputs: tuple
    device_inputs: tuple


@dataclass
class CandidateCache:
    activations: tuple
    cotangents: tuple
    norm_squares: torch.Tensor


def cache_candidates(model, pool):
    activations, residual = fused.fused_prepare(model, pool)
    candidates = residual.new_zeros(len(residual))
    cotangents = []
    for layer in reversed(range(len(model[0]))):
        activation = activations[layer]
        cotangents.append(residual)
        candidates.addcmul_(activation.square().sum(1) + 1, residual.square().sum(1))
        if layer:
            residual = residual @ model[0][layer]
            residual.mul_(activation > 0)
    return CandidateCache(tuple(activations), tuple(reversed(cotangents)), candidates)


def cached_exact_rank(cache, direction, k):
    dw, db = direction
    score_dot = torch.zeros_like(cache.norm_squares)
    for activation, cotangent, weight, bias in reversed(
            list(zip(cache.activations, cache.cotangents, dw, db, strict=True))):
        local = torch.addmm(bias, activation, weight.T)
        score_dot.add_(local.mul_(cotangent).sum(1))
    return topk.top_index(cosine.cosine_score(score_dot, cache.norm_squares), k)


def candidate_cache_bytes(cache, pool):
    groups = {"activations": cache.activations, "cotangents": cache.cotangents,
              "norm_squares": (cache.norm_squares,)}
    logical = {f"{name}_bytes": sum(t.numel() * t.element_size() for t in tensors)
               for name, tensors in groups.items()}
    original = {t.untyped_storage().data_ptr() for t in pool}
    storage = {t.untyped_storage().data_ptr(): t.untyped_storage().nbytes()
               for tensors in groups.values() for t in tensors}
    return dict(**logical, retained_tensor_bytes=sum(logical.values()),
                additional_storage_bytes_over_resident_pool=sum(
                    size for pointer, size in storage.items() if pointer not in original))


def make_panels(validation, validation_device, seed):
    labels = validation[1].numpy()
    rows = len(labels)
    rng = np.random.default_rng(np.random.SeedSequence((PANEL_SEED, seed)))
    requests = [(f"bootstrap_{i:02}", "bootstrap", rng.integers(0, rows, rows))
                for i in range(BOOTSTRAPS)]
    for label in np.unique(labels):
        eligible = np.flatnonzero(labels == label)
        requests.append((f"class_{label}", "class", rng.choice(eligible, size=rows, replace=True)))
    panels = []
    for name, kind, sampled in requests:
        ids_cpu = torch.from_numpy(sampled)
        ids_device = ids_cpu.to(validation_device[0].device)
        panels.append(Panel(
            name, kind, sha256(sampled.astype("<i8").tobytes()).hexdigest(),
            tuple(x.index_select(0, ids_cpu) for x in validation),
            tuple(x.index_select(0, ids_device) for x in validation_device),
        ))
    return panels


def copy_inputs(buffers, sources):
    for dst, src in zip(buffers, sources, strict=True):
        dst.copy_(src)


def score_oracles(panels, model64, model32, pool64, pool32):
    prep64 = fused.fused_prepare(model64, pool64)
    prep32 = fused.fused_prepare(model32, pool32)
    oracles = {}
    for panel in panels:
        direction64, _ = cosine.validation_direction(
            model64, cosine.moved(panel.host_inputs, "cpu", torch.float64))
        direction32, _ = cosine.validation_direction(model32, panel.device_inputs)
        exact64 = fused.fused_reverse_scores(model64[0], direction64, prep64)[0]
        exact32 = fused.fused_reverse_scores(model32[0], direction32, prep32)[0].cpu()
        if not bool(torch.isfinite(exact64).all() and torch.isfinite(exact32).all()):
            raise ArithmeticError(f"nonfinite fused score on {panel.name}")
        oracles[panel.name] = exact64, exact32
    return oracles


def timed_call(call, validation, expected32, expected64, device):
    ids, wall = t3.measure(lambda: call(validation), device)
    ids = ids.cpu()
    return wall, torch.equal(ids, expected32), torch.equal(ids, expected64)


def audit_case(fixture, args, device, model, pool, panels, oracles, validation_buffers,
               k, cache=None, cache_setup_ms=0.0):
    guard = cosine.GUARDS[DTYPE]
    copy_inputs(validation_buffers, panels[0].device_inputs)

    def fused_query():
        direction, _ = cosine.validation_direction(model, validation_buffers)
        return fused.fused_rank(model[0], direction, fused.fused_prepare(model, pool), k)

    full = shortlist.capture(fused_query, device, args.capture_warmup)
    captures = {"fused": full.timing()}

    def run_full(inputs):
        copy_inputs(validation_buffers, inputs)
        return full.replay()

    calls = {"fused": run_full}
    if cache is not None:
        def cached_query():
            direction, _ = cosine.validation_direction(model, validation_buffers)
            return cached_exact_rank(cache, direction, k)

        cached = shortlist.capture(cached_query, device, args.capture_warmup)

        def run_cached(inputs):
            copy_inputs(validation_buffers, inputs)
            return cached.replay()

        calls["cached_fused"] = run_cached
        captures["cached_fused"] = cached.timing()
    tests = {}
    for extra in EXTRAS:
        name = f"shortlist_{extra}"
        run, screened, setup = shortlist.graph_shortlist(
            model, validation_buffers, pool, DEPTH, k + extra, k, guard, device, args.capture_warmup)

        def with_copy(inputs, replay=run):
            copy_inputs(validation_buffers, inputs)
            return replay()

        calls[name] = with_copy
        captures[name] = setup
        tests[name] = screened

    method_names = list(calls)
    known = {p.name: tuple(topk.top_index(scores, k) for scores in oracles[p.name])
             for p in panels}
    reports = {
        p.name: dict(panel=p.name, kind=p.kind, index_sha256=p.index_hash,
                     score_max_abs_error_fp32_vs_fp64=float(
                         (oracles[p.name][0] - oracles[p.name][1]).abs().amax()),
                     eager_fused_fp32_matches_cpu_fp64=torch.equal(*known[p.name]),
                     ordered_cpu_fp64_ids_sha256=sha256(
                         known[p.name][0].numpy().astype("<i8").tobytes()).hexdigest(),
                     samples_ms={n: [] for n in method_names},
                     fallbacks={n: 0 for n in tests},
                     fp32_mismatch_counts={n: 0 for n in method_names},
                     fp64_mismatch_counts={n: 0 for n in method_names})
        for p in panels
    }
    rng = np.random.default_rng(np.random.SeedSequence((PANEL_SEED, fixture.details["seed"], k)))
    for repeat in range(args.warmup + args.repeats):
        for position, index in enumerate(rng.permutation(len(panels))):
            panel = panels[int(index)]
            expected64, expected32 = known[panel.name]
            row = reports[panel.name]
            first = (repeat + position) % len(method_names)
            for name in method_names[first:] + method_names[:first]:
                elapsed, matches32, matches64 = timed_call(
                    calls[name], panel.device_inputs, expected32, expected64, device)
                row["fp32_mismatch_counts"][name] += int(not matches32)
                row["fp64_mismatch_counts"][name] += int(not matches64)
                if repeat >= args.warmup:
                    row["samples_ms"][name].append(elapsed)
                    if name in tests:
                        row["fallbacks"][name] += int(not bool(tests[name].output.passes.item()))

    case_rollup = summarize(reports.values(), captures, args.repeats, cache_setup_ms)
    graph_fp32_mismatches = sum(sum(p["fp32_mismatch_counts"].values()) for p in reports.values())
    graph_fp64_mismatches = sum(sum(p["fp64_mismatch_counts"].values()) for p in reports.values())
    distinct = len({p["ordered_cpu_fp64_ids_sha256"] for p in reports.values()})
    print(f"{fixture.name} k={k} panels={len(panels)} distinct_orders={distinct} "
          + " ".join(f"{n}:{r['median_panel_median_ms']:.3f}ms/"
                     f"{r.get('fallback_invocation_fraction', 0):.3f} fallback"
                     for n, r in case_rollup.items())
          + f" FP32/FP64 ID disagreements={graph_fp32_mismatches}/{graph_fp64_mismatches}", flush=True)
    return dict(k=k, distinct_cpu_fp64_orders=distinct,
                graph_id_mismatches_vs_eager_fp32=graph_fp32_mismatches,
                graph_id_mismatches_vs_cpu_fp64=graph_fp64_mismatches,
                setup_wall=captures, all_panel_summary=case_rollup,
                panels=list(reports.values()))


def capture_total(setup):
    if "shortlist" not in setup:
        return shortlist.setup_ms(setup)
    return (shortlist.setup_ms(setup["shortlist"]) + shortlist.setup_ms(setup["fallback"])
            + setup["initializing_screened_outputs_ms"])


def summarize(rows, captures, repeats, cache_setup_ms=0.0):
    rows = list(rows)
    baseline = [median(row["samples_ms"]["fused"]) for row in rows]
    cached_baseline = ([median(row["samples_ms"]["cached_fused"]) for row in rows]
                       if "cached_fused" in captures else None)
    result = {}
    for name, setup in captures.items():
        panel_medians = [median(row["samples_ms"][name]) for row in rows]
        differences = [a - b for a, b in zip(baseline, panel_medians, strict=True)]
        paired_panels = [median(a - b for a, b in zip(
            row["samples_ms"]["fused"], row["samples_ms"][name], strict=True)) for row in rows]
        summary = dict(median_panel_median_ms=median(panel_medians),
                       mean_panel_median_ms=mean(panel_medians),
                       median_paired_panel_difference_ms=median(paired_panels),
                       mean_difference_of_panel_medians_ms=mean(differences),
                       ratio_of_sums_of_panel_medians=sum(baseline) / sum(panel_medians),
                       panels_faster_than_fused_at_median=sum(d > 0 for d in differences))
        if cached_baseline is not None and name != "cached_fused":
            summary.update(
                ratio_of_sums_vs_cached_exact=sum(cached_baseline) / sum(panel_medians),
                panels_faster_than_cached_exact_at_median=sum(
                    b > m for b, m in zip(cached_baseline, panel_medians, strict=True)),
            )
        if name != "fused":
            extra = capture_total(setup) - capture_total(captures["fused"])
            candidate_setup = cache_setup_ms if name == "cached_fused" else 0.0
            charge = extra + candidate_setup
            saving = mean(differences)
            summary.update(
                additional_capture_and_warmup_ms=extra,
                candidate_cache_setup_ms_charged=candidate_setup,
                queries_to_repay_using_mean_panel_medians=(
                    max(1, int(charge // saving) + 1) if saving > 0 else None),
            )
        if name in rows[0]["fallbacks"]:
            fallback = [row["fallbacks"][name] for row in rows]
            summary.update(fallback_invocation_fraction=sum(fallback) / (repeats * len(rows)),
                           panels_with_fallback=sum(n > 0 for n in fallback))
        result[name] = summary
    return result


def evaluate(data, seed, device, args):
    frozen, parts, splits, seconds = cosine.wide_fixture(data, seed, WIDTH)
    fixture = t3.Fixture(f"digits_{seed}_w{WIDTH}", *frozen, parts[1], parts[2],
                         {"seed": seed, "width": WIDTH, "anchor_steps": 160,
                          "split_sha256": splits, "training_wall_seconds": seconds})
    model = cosine.moved_model(fixture, device, DTYPE)
    model64 = cosine.moved_model(fixture, "cpu", torch.float64)
    validation = cosine.moved(fixture.validation, device, DTYPE)
    pool = cosine.moved(fixture.pool, device, DTYPE)
    pool64 = cosine.moved(fixture.pool, "cpu", torch.float64)
    panels = make_panels(fixture.validation, validation, seed)
    oracles = score_oracles(panels, model64, model, pool64, pool)
    validation_buffers = tuple(torch.empty_like(t) for t in validation)
    cache, cache_ms, cache_details = None, 0.0, None
    if args.cached_fused:
        cache, cache_ms = t3.measure(lambda: cache_candidates(model, pool), device)
        cache_details = dict(build_wall_ms=cache_ms, **candidate_cache_bytes(cache, pool))
    cases = [audit_case(fixture, args, device, model, pool, panels, oracles, validation_buffers,
                        k, cache, cache_ms) for k in KS]
    return dict(fixture=fixture.name, details=fixture.details,
                checkpoint_sha256=cosine.checkpoint_hash(fixture),
                panel_count=len(panels), validation_rows=len(validation[0]),
                validation_copy_bytes=sum(t.numel() * t.element_size() for t in validation),
                candidate_cache=cache_details, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--threads", default=1, type=int)
    parser.add_argument("--warmup", default=3, type=int)
    parser.add_argument("--capture-warmup", default=3, type=int)
    parser.add_argument("--repeats", default=9, type=int)
    parser.add_argument("--cached-fused", action="store_true",
                        help="include the fixed-pool cached exact CUDA graph")
    args = parser.parse_args()
    device = torch.device(args.device)
    if device.type != "cuda":
        parser.error("expected a CUDA device")
    if min(args.threads, args.capture_warmup, args.repeats) < 1 or args.warmup < 0:
        parser.error("invalid thread or timing options")
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        parser.error("expected the pinned scikit-learn 1.7.2 digits.csv.gz")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    report = dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  shortlist_script_sha256=sha256(Path(shortlist.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, numpy=np.__version__, device=str(device), dtype="float32",
                  warmup=args.warmup, capture_warmup=args.capture_warmup, repeats=args.repeats,
                  seeds=SEEDS, width=WIDTH, ks=KS, extras=EXTRAS, depth=DEPTH,
                  bootstraps=BOOTSTRAPS, panel_seed=PANEL_SEED,
                  cached_fused=args.cached_fused,
                  class_panels="one per available label, sampled with replacement to validation size",
                  timing="shared static device buffers copied before every method replay",
                  results=[])
    data = np.loadtxt(args.digits, delimiter=",")
    with torch.no_grad():
        for seed in SEEDS:
            report["results"].append(evaluate(data, seed, device, args))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if any(c["graph_id_mismatches_vs_eager_fp32"] or c["graph_id_mismatches_vs_cpu_fp64"]
           for f in report["results"] for c in f["cases"]):
        raise ArithmeticError("a changing-panel graph result disagreed with an exact fused audit")


if __name__ == "__main__":
    main()
