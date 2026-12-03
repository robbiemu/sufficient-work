"""Pair fresh and map-retained native CPU64 fallback after the sealed table guard."""

import argparse
import os
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch

import make_boundary_mix as mix


table = mix.runner
refresh = table.refresh
stock = table.stock
FP64 = torch.float64
ARMS = ("fresh", "retained")
BOUNDARY = (56, 57, 58)
SCHEMA_SHA = "34bc03571eab3386c74329acff0600844dba6b5196190226ef6f34f1f432d611"
SCHEDULE_SHA = "d59479f19b4ee098cca32739621e4ed9e669d08c107dcf5d0a3d6b3834a40683"
CAPTURE_SHA = "f7fc11bcc4860d73ad8a529bee6a1cf8174e9ffe4e41c23dd5f5e510c91149ff"


def gather(dataset, ids):
    return tuple(t.index_select(0, ids) for t in dataset)


def native_direction(model, validation, panel):
    return stock.cosine.validation_direction(model, gather(validation, panel))[0]


def fresh_scores(model, source, validation, panel, slots):
    pool = gather(source, slots)
    direction = native_direction(model, validation, panel)
    prepared = stock.fused.fused_prepare(model, pool)
    return stock.fused.fused_reverse_scores(model[0], direction, prepared)


class ActiveMap:
    """Store the CPU64 candidate operands for one exact ordered physical map."""

    def __init__(self, model, source):
        self.model = model
        self.source = source
        self.slots = None
        self.cache = None

    def select_map(self, slots):
        if self.slots is None or not torch.equal(self.slots, slots):
            self.cache = None
            self.slots = slots.clone()

    def ensure(self):
        if self.cache is not None:
            return None
        start = perf_counter()
        self.cache = stock.cache_candidates(self.model, gather(self.source, self.slots))
        return (perf_counter() - start) * 1000

    def scores(self, validation, panel):
        build_ms = self.ensure()
        dw, db = native_direction(self.model, validation, panel)
        cache = self.cache
        dots = torch.zeros_like(cache.norm_squares)
        layers = zip(cache.activations, cache.cotangents, dw, db, strict=True)
        for activation, cotangent, weight, bias in reversed(list(layers)):
            local = torch.addmm(bias, activation, weight.T)
            dots.add_(local.mul_(cotangent).sum(1))
        norm = cache.norm_squares
        return (stock.cosine.cosine_score(dots, norm), dots, norm), build_ms


def rank(scores):
    return stock.topk.top_index(scores[0], refresh.K).tolist()


def summarize(values):
    samples = np.sort(values)
    return dict(n=len(samples), p50_ms=float(np.median(samples)),
                p95_linear_ms=float(np.quantile(samples, .95)),
                p95_nearest_rank_ms=float(samples[int(np.ceil(.95 * len(samples))) - 1]))


def unchanged_words(fresh, retained):
    for old, new in zip(fresh, retained, strict=True):
        if not bool(torch.isfinite(old).all()) or not torch.equal(old.view(torch.int64), new.view(torch.int64)):
            raise ArithmeticError("native score, dot, or norm words changed on the retained path")


def load_fixture(args):
    if refresh.digest(args.digits) != stock.t3.DIGITS_SHA256:
        raise ValueError("wrong public Digits archive")
    if refresh.digest(args.fixture) != args.fixture_sha256:
        raise ValueError("unexpected mixed fixture hash")
    if refresh.digest(Path(table.__file__)) != mix.witness.RUNNER_SHA256:
        raise ValueError("unexpected sealed table runner")
    with np.load(args.fixture, allow_pickle=False) as fixture:
        arrays = {name: fixture[name] for name in fixture.files}
    if mix.schema_digest(arrays) != SCHEMA_SHA or mix.schedule_digest(arrays) != SCHEDULE_SHA:
        raise ValueError("unexpected mixed fixture schema or schedule")
    if (arrays["checkpoint_sha256"].item() != refresh.CHECKPOINT
            or arrays["digits_sha256"].item() != stock.t3.DIGITS_SHA256
            or tuple(arrays["split_sha256"]) != refresh.SPLITS):
        raise ValueError("unexpected mixed fixture checkpoint or Digits provenance")
    weights, biases = [tuple(torch.from_numpy(arrays[f"{group}_{i}"]) for i in range(4))
                      for group in ("weight", "bias")]
    source, validation = [tuple(torch.from_numpy(arrays[f"{group}_{kind}"]) for kind in ("features", "labels"))
                          for group in ("source", "validation")]
    data = stock.t3.Fixture("digits_37_w1024", weights, biases, validation, source, {})
    if stock.cosine.checkpoint_hash(data) != refresh.CHECKPOINT:
        raise ValueError("stored checkpoint words changed")
    return arrays, data


def run(args):
    device = torch.device(args.device)
    if device.type == "cuda" and (os.environ.get("NVIDIA_TF32_OVERRIDE") != "0"
                                  or torch.cuda.device_count() != 1
                                  or torch.cuda.get_device_name(0) != "NVIDIA A100-SXM4-80GB"):
        raise ValueError("the comparison requires one A100 with TF32 disabled")
    arrays, data = load_fixture(args)
    rows, maps, expected = (arrays[name] for name in
                            ("panel_rows", "directed_state_maps", "directed_native_orders"))
    tables, pad = table.validate_inputs(arrays["table_lo"], arrays["table_hi"], rows, maps, expected)
    panels, base_map = torch.from_numpy(rows), torch.from_numpy(maps[0])
    tie_map = torch.from_numpy(arrays["tie_state_map"])
    tie_panel = panels[int(arrays["tie_panel_index"])]
    expected = expected[0].tolist()
    panels_device, base_device = panels.to(device), base_map.to(device)
    panel_buf, map_buf = panels_device[0].clone(), base_device.clone()
    (tables_device, pad_device), upload_ms = stock.t3.measure(
        lambda: tuple(torch.from_numpy(a).to(device) for a in (tables, pad)), device)
    guard = table.make_table_op(tables_device, pad_device, panel_buf, map_buf)
    graph_setup = None
    if device.type == "cuda":
        import update_rank_refresh as capture

        if refresh.digest(Path(capture.__file__)) != CAPTURE_SHA:
            raise ValueError("unexpected CUDA graph helper")
        graph = capture.capture_rank(guard, device, "table")
        graph_setup = graph.timing()
        guard = graph.replay

    model = stock.cosine.moved_model(data, "cpu", FP64)
    source, validation = (stock.cosine.moved(dataset, "cpu", FP64) for dataset in (data.pool, data.validation))
    active = ActiveMap(model, source)
    start = perf_counter()
    active.select_map(base_map)
    active.ensure()
    eager_ms = (perf_counter() - start) * 1000
    cache_bytes = stock.candidate_cache_bytes(active.cache, source)
    cache_bytes["map_bytes"] = active.slots.numel() * active.slots.element_size()
    print("NATIVE_MAP_CACHE_READY", eager_ms, cache_bytes, flush=True)

    def paired(panel, slots, panel_device, map_device, retained_first, refusal, truth=None, cache_miss=False):
        result = {}
        order_of_arms = reversed(ARMS) if retained_first else ARMS
        for arm in order_of_arms:
            build_ms = None
            start = perf_counter()
            if arm == "retained":
                active.select_map(slots)
            panel_buf.copy_(panel_device)
            map_buf.copy_(map_device)
            accepted, *order = guard().cpu().tolist()
            if not accepted:
                if arm == "fresh":
                    scores = fresh_scores(model, source, validation, panel, slots)
                else:
                    scores, build_ms = active.scores(validation, panel)
                order = rank(scores)
            wall_ms = (perf_counter() - start) * 1000
            if bool(accepted) == refusal or (truth is not None and order != truth):
                raise ArithmeticError(f"{arm} guard decision or native order changed")
            if arm == "retained" and (build_ms is not None) != cache_miss:
                raise ArithmeticError("unexpected active-map cache hit or miss")
            result[arm] = dict(wall_ms=wall_ms, order=order, build_ms=build_ms)
        if result["fresh"]["order"] != result["retained"]["order"]:
            raise ArithmeticError("retained rank differs from the fresh native rank")
        return dict(refused=refusal, **result)

    samples = []
    rng = np.random.default_rng(7038)
    for round_id in range(table.WARMUP_ROUNDS + args.rounds):
        for pos, p in enumerate(rng.permutation(len(panels))):
            row = paired(panels[p], base_map, panels_device[p], base_device, (pos + round_id) % 2,
                         int(p) in BOUNDARY, expected[p])
            if round_id >= table.WARMUP_ROUNDS:
                samples.append(dict(round=round_id - table.WARMUP_ROUNDS, panel=int(p), **row))
    print("NATIVE_MIX_PASS", len(samples), sum(row["refused"] for row in samples), flush=True)

    # Preserve the histogram so the table still refuses, without reusing any ordered panel.
    rng = np.random.default_rng(2026120203)
    unseen = [panels[56][torch.from_numpy(rng.permutation(300))] for _ in range(10)]
    unseen_ids = [mix.witness.index_digest(p) for p in unseen]
    if len(set(unseen_ids)) != len(unseen) or set(unseen_ids).intersection(
            mix.witness.index_digest(p) for p in panels):
        raise ArithmeticError("the novel panel sequence repeats an ordered panel")
    novel = []
    for i, panel in enumerate(unseen[:6]):
        row = paired(panel, base_map, panel.to(device), base_device, i % 2, True, expected[56])
        novel.append(dict(panel_sha256=unseen_ids[i], **row))

    # All eight replacements resolve the cutoff with the same validation histogram.
    quiet_map = base_map.clone()
    quiet_map[list(refresh.SLOTS)] = torch.arange(refresh.ACTIVE_ROWS, len(source[0]))
    moved = expected[56][0]
    quiet_map[[3, moved]] = quiet_map[[moved, 3]]
    quiet_panel = unseen[-1]
    quiet = paired(quiet_panel, quiet_map, quiet_panel.to(device), quiet_map.to(device), False, False)
    if active.cache is not None:
        raise ArithmeticError("an accepted map change should release the inactive cache")

    # Restoring the slot containing source 590 keeps the deliberate cutoff overlap.
    changed = quiet_map.clone()
    changed[refresh.SLOTS[1]] = base_map[refresh.SLOTS[1]]
    changed_device = changed.to(device)
    changed_rows = [paired(panel, changed, panel.to(device), changed_device, i % 2, True, cache_miss=i == 0)
                    for i, panel in enumerate(unseen[6:8])]
    if any(row["fresh"]["order"] == expected[56] or row["fresh"]["order"][0] != 3 for row in changed_rows):
        raise ArithmeticError("map replacement control does not move the native winner to slot 3")
    duplicate = paired(tie_panel, tie_map, tie_panel.to(device), tie_map.to(device), True, True,
                       arrays["tie_native_order"].tolist(), cache_miss=True)
    restored = paired(unseen[8], base_map, unseen[8].to(device), base_device, False, True,
                      expected[56], cache_miss=True)
    quiet_native = rank(fresh_scores(model, source, validation, quiet_panel, quiet_map))
    if quiet_native != quiet["fresh"]["order"]:
        raise ArithmeticError("the accepted map change did not match native CPU64")
    map_controls = dict(accepted_invalidation=quiet, first_miss=changed_rows[0], next_hit=changed_rows[1],
                        duplicate=duplicate, restored=restored)

    # Check all 589 native scores, dot accumulations and squared norms on each test query.
    varied = [torch.from_numpy(rng.integers(0, 300, size=300)) for _ in range(3)]
    checks = [(p, slots) for slots in (base_map, changed) for p in (*panels[56:], *unseen, *varied)]
    checks.append((tie_panel, tie_map))
    for panel, slots in checks:
        fresh = fresh_scores(model, source, validation, panel, slots)
        active.select_map(slots)
        retained, _ = active.scores(validation, panel)
        unchanged_words(fresh, retained)
    print("NATIVE_WORDS_PASS", len(checks), flush=True)

    summary = {}
    for label, group in (("all", samples), ("accepted", [s for s in samples if not s["refused"]]),
                         ("refused", [s for s in samples if s["refused"]]), ("novel_refused", novel)):
        summary[label] = {arm: summarize([s[arm]["wall_ms"] for s in group]) for arm in ARMS}
    return dict(
        source_sha256=refresh.digest(Path(__file__)), sealed_table_sha256=mix.witness.RUNNER_SHA256,
        fixture_sha256=args.fixture_sha256, fixture_schedule_sha256=SCHEDULE_SHA,
        digits_sha256=stock.t3.DIGITS_SHA256, checkpoint_sha256=refresh.CHECKPOINT,
        platform=platform.platform(), torch=torch.__version__, numpy=np.__version__, threads=torch.get_num_threads(),
        cuda=torch.version.cuda, gpu=torch.cuda.get_device_name(0) if device.type == "cuda" else None,
        graph_setup=graph_setup, capture_helper_sha256=CAPTURE_SHA if graph_setup is not None else None,
        table_upload_ms=upload_ms, active_cache_eager_ms=eager_ms,
        active_cache_bytes=cache_bytes, max_resident_candidate_maps=1, inactive_map_cache_bytes=0,
        bitwise_queries=len(checks), bitwise_native_scores=len(checks) * len(base_map),
        summary=summary, samples=samples, novel_refusals=novel, map_controls=map_controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--fixture-sha256", required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    if not 1 <= arguments.rounds <= 3 or arguments.output.exists():
        parser.error("use one to three measured rounds and a new output path")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        report = run(arguments)
    print("NATIVE_FALLBACK_REUSE_PASS", refresh.checkpoint(arguments.output, report), flush=True)
    if arguments.device == "cuda":
        os._exit(0)
