#!/usr/bin/env python3
"""Measure chronological T3b fresh and retained exact ranking from host input."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch

import update_rank_refresh as rank


HELPER_SHA256 = "f7fc11bcc4860d73ad8a529bee6a1cf8174e9ffe4e41c23dd5f5e510c91149ff"
STEPS = (0, 1, 4, 16)
QUERIES_PER_STEP, ACTIVE, PANEL, STRIDE = 10, 384, 128, 17
QUERIES = len(STEPS) * QUERIES_PER_STEP
STOCK = rank.replay


def ms(start):
    return (perf_counter() - start) * 1000


def synchronize(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)


def select(data, indices):
    return tuple(t.index_select(0, torch.from_numpy(indices)) for t in data)


def admissions(query):
    start = ACTIVE + (query - 1) * rank.K
    return np.arange(start, start + rank.K, dtype=np.int64)


def load_tape(args):
    for path, expected in ((args.fixture, args.fixture_sha256),
                           (args.digits, STOCK.t3.DIGITS_SHA256),
                           (Path(rank.__file__), HELPER_SHA256),
                           (Path(STOCK.__file__), rank.PANEL_REPLAY)):
        if rank.digest(path) != expected:
            raise ValueError(f"unexpected input digest: {path}")

    data = np.loadtxt(args.digits, delimiter=",")
    train, val_ids, source_ids = np.split(np.random.default_rng(rank.SEED).permutation(len(data)),
                                          (900, 1200))
    if tuple(sha256(rows.astype("<i8").tobytes()).hexdigest()
             for rows in (train, val_ids, source_ids)) != rank.SPLITS:
        raise ArithmeticError("public split changed")
    features = data[:, :-1] / 16
    features -= features[train].mean(0)
    labels = data[:, -1].astype(np.int64)
    with np.load(args.fixture, allow_pickle=False) as archive:
        def read(name, shape, dtype):
            value = archive[name]
            if value.shape != shape or value.dtype != dtype or not np.isfinite(value).all():
                raise ValueError(f"invalid fixture array: {name}")
            return value

        cohorts = []
        for name, public_ids in (("source", source_ids), ("validation", val_ids)):
            ids = read(f"{name}_example_ids", (len(public_ids),), np.int64)
            x = read(f"{name}_features", (len(ids), 64), np.float32)
            y = read(f"{name}_labels", (len(ids),), np.int64)
            if not (np.array_equal(ids, np.sort(public_ids))
                    and np.array_equal(x, features[ids].astype(np.float32))
                    and np.array_equal(y, labels[ids])):
                raise ArithmeticError(f"{name} cohort disagreed with public Digits")
            cohorts.append(((torch.from_numpy(x), torch.from_numpy(y)), ids))
        layer_widths = (64, rank.WIDTH, rank.WIDTH, rank.WIDTH, 10)
        parameters = [
            (read(f"weight_{i}", (len(STEPS), fan_out, fan_in), np.float32),
             read(f"bias_{i}", (len(STEPS), fan_out), np.float32))
            for i, (fan_in, fan_out) in enumerate(zip(layer_widths, layer_widths[1:]))
        ]
        models = [tuple(tuple(torch.from_numpy(layer[group][epoch]) for layer in parameters)
                        for group in (0, 1)) for epoch in range(len(STEPS))]
        panels = read("panel_rows", (QUERIES, PANEL), np.int64)
        maps = read("state_maps", (QUERIES, ACTIVE), np.int64)
        winners = read("winner_slots", (QUERIES, rank.K), np.int64)
        schedule = read("checkpoint_index", (QUERIES,), np.int64)
    if not np.array_equal(schedule, np.repeat(np.arange(len(STEPS)), QUERIES_PER_STEP)):
        raise ArithmeticError("checkpoint schedule changed")
    return cohorts, models, panels, maps, winners


def cpu_reference(source, validation, models, panels, maps, winners):
    source64, validation64 = (STOCK.cosine.moved(cohort, "cpu", torch.float64)
                              for cohort in (source, validation))
    models64 = [tuple(tuple(t.double() for t in group) for group in model) for model in models]
    active = np.arange(ACTIVE, dtype=np.int64)
    ordered_sources = []
    gaps = []
    for query, (panel, mapping, order) in enumerate(zip(panels, maps, winners, strict=True)):
        if query:
            active[winners[query - 1]] = admissions(query)
        expected_panel = (STRIDE * query + np.arange(PANEL)) % len(validation[0])
        if not (np.array_equal(mapping, active) and np.array_equal(panel, expected_panel)):
            raise ArithmeticError(f"invalid panel or turnover ledger at query {query}")
        model = models64[query // QUERIES_PER_STEP]
        direction, _ = STOCK.cosine.validation_direction(model, select(validation64, panel))
        scores = rank.raw_scores(model, direction, STOCK.fused.fused_prepare(model, select(source64, active)))
        top = rank.ordered(scores)[:rank.K + 1]
        if not np.array_equal(order, top[:rank.K]):
            raise ArithmeticError(f"CPU FP64 did not reproduce the pinned order at query {query}")
        ordered_sources.extend(active[order].tolist())
        gaps.append(float(scores[top[rank.K - 1]] - scores[top[rank.K]]))
    if len(set(ordered_sources)) != QUERIES * rank.K:
        raise ArithmeticError("a selected source returned after retirement")
    return gaps


class Arm:
    """Own every fixed-address graph operand until the checkpoint is retired."""

    def __init__(self, name, device, source, validation):
        self.name, self.device = name, device
        self.source, self.validation = source, validation
        self.active = np.arange(ACTIVE, dtype=np.int64)
        self.previous = self.active[:rank.K].copy()
        self.capture = self.model = self.cache = self.pool = None
        self.update_buffers = self.panel_buffers = None

    def operation(self):
        rank.install(self.pool, self.update_buffers)
        if self.cache is None:
            return rank.fresh_rank(self.model, self.pool, self.panel_buffers)
        rank.refresh(self.cache, self.model, self.update_buffers)
        direction, _ = STOCK.cosine.validation_direction(self.model, self.panel_buffers)
        return STOCK.cached_exact_rank(self.cache, direction, rank.K)

    def retire_capture(self):
        if self.capture is not None:
            self.capture.graph.reset()
            self.capture = None

    def setup(self, model, panel):
        start = perf_counter()
        self.retire_capture()
        self.cache = self.model = None
        self.model = tuple(tuple(t.to(self.device, copy=True) for t in group) for group in model)
        if self.pool is None:
            self.pool = tuple(t.to(self.device, copy=True) for t in select(self.source, self.active))
        # The capture warmup uses current slot contents, so it cannot advance the tape.
        initial = (torch.from_numpy(self.previous), *select(self.source, self.active[self.previous]))
        self.update_buffers = tuple(t.to(self.device, copy=True) for t in initial)
        self.panel_buffers = tuple(t.to(self.device, copy=True) for t in select(self.validation, panel))
        synchronize(self.device)
        placement_ms = ms(start)
        if self.name == "retained":
            cache_start = perf_counter()
            self.cache = STOCK.cache_candidates(self.model, self.pool)
            synchronize(self.device)
            cache_ms = ms(cache_start)
            if self.cache.activations[0] is not self.pool[0]:
                raise ArithmeticError("retained activation zero must alias the resident features")
        else:
            cache_ms = 0.0
        capture_ms = 0.0
        if self.device.type == "cuda":
            capture_start = perf_counter()
            self.capture = rank.capture_rank(self.operation, self.device, self.name)
            capture_ms = ms(capture_start)
        total_ms = ms(start)
        cache_bytes = STOCK.candidate_cache_bytes(self.cache, self.pool) if self.cache else None
        owned = tuple(self.pool) + self.update_buffers + self.panel_buffers + sum(self.model, ())
        return dict(total_ms=total_ms, retire_allocate_and_upload_ms=placement_ms,
                    cache_build_ms=cache_ms, capture_with_warmup_ms=capture_ms,
                    capture=self.capture.timing() if self.capture else None,
                    owned_tensor_bytes=sum(t.numel() * t.element_size() for t in owned),
                    cache=cache_bytes)

    def run(self, query, panel):
        start = perf_counter()
        # Local source IDs arrive in tape order. This arm's actual prior result
        # supplies the physical slots, independently of the audit oracle.
        incoming = admissions(query) if query else self.active[self.previous]
        update = (torch.from_numpy(self.previous), *select(self.source, incoming))
        validation = select(self.validation, panel)
        staged = perf_counter()
        STOCK.copy_inputs(self.update_buffers, update)
        STOCK.copy_inputs(self.panel_buffers, validation)
        copied = perf_counter()
        result = self.operation() if self.capture is None else self.capture.replay()
        found = result.cpu().numpy().copy()
        self.active[self.previous] = incoming
        sources = self.active[found].tolist()
        self.previous = found
        end = perf_counter()
        return dict(host_construct_ms=(staged - start) * 1000, input_copy_ms=(copied - staged) * 1000,
                    rank_readback_map_ms=(end - copied) * 1000, query_ms=(end - start) * 1000,
                    slots=found.tolist(), source_ids=sources)

    def check_pool(self, mapping):
        expected = select(self.source, mapping)
        if not all(torch.equal(live.cpu(), host) for live, host in zip(self.pool, expected, strict=True)):
            raise ArithmeticError(f"{self.name} resident pool words disagreed with the tape")


def summary(samples, arms, setup):
    def stats(values):
        return dict(p50_ms=float(np.median(values)), p95_ms=float(np.quantile(values, 0.95)),
                    sum_ms=float(np.sum(values)))

    result = {}
    for name in arms:
        queries = [s["arms"][name]["query_ms"] for s in samples]
        charged = [s["arms"][name]["charged_ms"] for s in samples]
        result[name] = dict(query=stats(queries), charged=stats(charged),
                            setup_ms=sum(phase["arms"][name]["total_ms"] for phase in setup))
    deltas = [s["arms"]["retained"]["charged_ms"] - s["arms"]["fresh"]["charged_ms"] for s in samples]
    result["paired"] = dict(retained_minus_fresh_median_ms=float(np.median(deltas)),
                            retained_wins=sum(d < 0 for d in deltas), pairs=len(deltas))
    return result


def run(args):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    tick = perf_counter()
    cohorts, models, panels, maps, winners = load_tape(args)
    (source, source_csv_ids), (validation, _) = cohorts
    host_load_ms = ms(tick)
    tick = perf_counter()
    gaps = cpu_reference(source, validation, models, panels, maps, winners)
    oracle_ms = ms(tick)
    print(f"TURNOVER_REFERENCE_PASS queries={QUERIES} min_gap={min(gaps):.8g}", flush=True)
    device = torch.device(args.device)
    tick = perf_counter()
    gpu = None
    if device.type == "cuda":
        if torch.cuda.device_count() != 1:
            raise RuntimeError("this comparison expects exactly one visible GPU")
        torch.backends.cuda.matmul.allow_tf32 = False
        props = torch.cuda.get_device_properties(device)
        gpu = dict(name=props.name, memory_bytes=props.total_memory, capability=[props.major, props.minor])
        synchronize(device)
    shared_runtime_ms = ms(tick)
    arms = {name: Arm(name, device, source, validation) for name in ("fresh", "retained")}
    report = dict(status="running", device=args.device, gpu=gpu, pytorch=torch.__version__,
                  cuda=torch.version.cuda, python=platform.python_version(), numpy=np.__version__,
                  platform=platform.platform(), fixture_sha256=args.fixture_sha256,
                  digits_sha256=STOCK.t3.DIGITS_SHA256, split_sha256=rank.SPLITS,
                  helper_sha256=HELPER_SHA256, source_sha256=rank.digest(Path(__file__)),
                  checkpoint_sha256=[sha256(b"".join(t.numpy().astype("<f4", copy=False).tobytes()
                                                   for group in model for t in group)).hexdigest()
                                     for model in models],
                  host_load_and_input_check_ms=host_load_ms, untimed_cpu64_oracle_ms=oracle_ms,
                  shared_device_runtime_ms=shared_runtime_ms,
                  reference_min_fifth_sixth_gap=min(gaps), cpu64_reference_queries=len(gaps),
                  setup=[], samples=[])
    try:
        for query, (panel, mapping, expected) in enumerate(zip(panels, maps, winners, strict=True)):
            epoch, offset = divmod(query, QUERIES_PER_STEP)
            first = (epoch + offset) % len(arms)
            names = tuple(arms)
            order = names[first:] + names[:first]
            if offset == 0:
                setup = dict(query=query, continuation_step=STEPS[epoch], arms={})
                report["setup"].append(setup)
                for name in order:
                    setup["arms"][name] = arms[name].setup(models[epoch], panel)
            sample = dict(query=query, epoch=epoch, edit_rows=rank.K if query else 0,
                          order=order, reference_slots=expected.tolist(),
                          reference_source_ids=mapping[expected].tolist(),
                          reference_csv_ids=source_csv_ids[mapping[expected]].tolist(), arms={})
            report["samples"].append(sample)
            for name in order:
                arm = arms[name]
                result = arm.run(query, panel)
                result["charged_ms"] = result["query_ms"] + (setup["arms"][name]["total_ms"] if offset == 0 else 0)
                sample["arms"][name] = result
                if (result["slots"] != sample["reference_slots"]
                        or result["source_ids"] != sample["reference_source_ids"]
                        or not np.array_equal(arm.active, mapping)):
                    raise ArithmeticError(f"{name} ordered return or map mismatch at query {query}: {result}")
            if offset in (0, QUERIES_PER_STEP - 1):
                for arm in arms.values():
                    arm.check_pool(mapping)
                print(f"TURNOVER_ORDER_PASS query={query} step={STEPS[epoch]}", flush=True)
                rank.checkpoint(args.output, report)
        for name, arm in arms.items():
            tick = perf_counter()
            arm.retire_capture()
            synchronize(device)
            report.setdefault("final_capture_release_ms", {})[name] = ms(tick)
        report["pooled"] = summary(report["samples"], arms, report["setup"])
        for name in arms:
            stats = report["pooled"][name]
            stats["session_total_ms"] = (stats["charged"]["sum_ms"] + host_load_ms + shared_runtime_ms
                                         + report["final_capture_release_ms"][name])
        report["checkpoints"] = [
            dict(step=step, **summary(report["samples"][i * QUERIES_PER_STEP:(i + 1) * QUERIES_PER_STEP],
                                      arms, [report["setup"][i]]))
            for i, step in enumerate(STEPS)
        ]
        report.update(status="complete", ordered_returns=len(arms) * len(report["samples"]),
                      candidate_changes_per_arm=rank.K * (len(report["samples"]) - 1),
                      oracle_fallbacks=0)
    except Exception as failure:
        report.update(status="failed", error=f"{type(failure).__name__}: {failure}")
        rank.checkpoint(args.output, report)
        raise
    print("TURNOVER_REPORT_SHA", rank.checkpoint(args.output, report), flush=True)
    if device.type == "cuda":
        os._exit(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--fixture-sha256", required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    with torch.no_grad():
        run(parser.parse_args())


if __name__ == "__main__":
    main()
