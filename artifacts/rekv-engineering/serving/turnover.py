"""Exploratory synchronized request replacement in a two-slot Qwen graph.

Run with the same checkpoint and seventh token manifest as run_panel.py.
One arm at a time, prefill both long requests, then replace slot 1 twice.
Teacher-forced tokens keep the workload fixed across arms. Each phase ends
with a barrier. Admission pauses both slots. No scheduling or overlap.
"""

import argparse
from copy import copy
import json
from pathlib import Path
from time import perf_counter_ns

import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
import triton

import decode
from growing import GrowingGroup, _raw_page
from promotion import promote


ARMS = ("raw_split", "compact_stagger")
NAMES = ("pg19-test-29973-32768", "ruler-niah_multikey_1-seed-37-32768",
         "pg19-test-30312-32768", "ruler-niah_multikey_1-seed-38-32768")


def schedule(long, short, steps, warmup):
    if not (0 < short < long and 0 < warmup < long and steps > 0
            and long + 3 * steps < 32768):
        raise ValueError("invalid prefix, warmup or steps")
    return [(long - warmup, long - warmup, steps + warmup),
            (long + steps, short, steps), (long + 2 * steps, long, steps)]


def install(group, k, v):
    """Rebuild exactly the visible prefix on the synchronized parent stream.

    The graph retains all allocation addresses. Inactive raw rows, packed
    tiles and scratch are deliberately left dirty to exercise visibility.
    """
    n = len(k)
    if not 0 < n < len(group.k):
        raise ValueError(f"admission length {n} must leave append room in {len(group.k)} rows")
    if k.shape != (n, 128) or v.shape != k.shape:
        raise ValueError("expected two admission tensors of shape [n,128]")
    group.k[:n].copy_(k)
    group.v[:n].copy_(v)
    if isinstance(group, GrowingGroup):
        sealed = max(0, n - group.promotion_delay) // 128
        group.geometry.zero_()
        group.scales.zero_()
        promote(group, 0, sealed, tight=group.tight)
        start = sealed * 128
        if start < n:
            _raw_page[(triton.cdiv(n - start, 32),)](
                group.k, group.v, group.k, group.v, group.geometry, group.scales, group.cursor,
                start, n, group.pages, False, num_warps=4, enable_fp_fusion=False)
        group.rows, group.sealed_tiles = n, sealed
        group._active[0].fill_(n)
        group._active[1].fill_(sealed)
        group._active[2].fill_(-1)
        group.cursor.fill_(n)


class Slot:
    """Route one group without changing GroupLayer's four-stream dispatch."""

    def __init__(self, group, slot):
        self.group, self.slot = group, slot

    def append_and_enqueue_at(self, q, k, v, positions):
        return self.group.append_and_enqueue_at(q, k, v, positions[self.slot])

    def step(self, q, k, v, positions, graphed):
        return self.group.step(q, k, v, positions[self.slot], graphed)


class Pair(decode.DecoderStep):
    def __init__(self, model, cache, capacity, arm):
        super().__init__(model, cache, capacity, arm, False, None, "raw_split")
        for layer in self.layers:
            layer.groups = [Slot(group, i // 2) for i, group in enumerate(layer.groups)]

    def forward(self, token, position, *, graphed=False):
        for layer, state in zip(self.model.model.layers, self.layers):
            layer.self_attn.rekv_step = state.step, position, True, None
        logits = self.model(input_ids=token, position_ids=position.view(2, 1),
                            use_cache=False, logits_to_keep=1).logits[:, 0]
        predicted = logits.argmax(-1)
        if self.groups:
            n = len(self.groups)
            decode._certificates[(1,)](self.pointers, self.stats, n, triton.next_power_of_2(6*n),
                                      triton.next_power_of_2(8*n), num_warps=4)
        return logits, predicted

    def replace(self, cache):
        for layer, src in zip(self.layers, cache.layers):
            for head, slot in enumerate(layer.groups[2:]):
                install(slot.group, src.keys[0, head], src.values[0, head])

    def check_lengths(self, rows):
        if self.groups:
            active = torch.stack([g._active for g in self.groups]).tolist()
            cursors = torch.stack([g.cursor for g in self.groups]).tolist()
            for j, (group, live, cursor) in enumerate(zip(self.groups, active, cursors)):
                n = rows[(j % 4) // 2]
                due = max(-1, n - 1 - group.promotion_delay)
                if cursor != n or live != [n, (due + 1) // 128, due]:
                    raise ArithmeticError(f"unexpected live state of group {j} at {rows}")


def fresh_check(model, caches, inputs, saved, capacity, arm):
    """Replay outside timing with independent slot dispatch and fresh arrivals."""
    state = decode.DecoderStep(model, caches[0], capacity, arm, False, None, "raw_split")
    pairs = []
    for layer in state.layers:
        pair = [copy(layer), copy(layer)]
        for i, part in enumerate(pair):
            part.groups = layer.groups[2*i:2*i+2]
            part.streams = layer.streams[2*i:2*i+2]
        pairs.append(pair)
    del state

    def dispatch(pair):
        def step(q, k, v, positions, graphed):
            return torch.cat([part.step(q[i:i+1], k[i:i+1], v[i:i+1], positions[i], True)
                              for i, part in enumerate(pair)])
        return step

    readers = [dispatch(pair) for pair in pairs]
    count = 0
    for phase, (positions, tokens) in enumerate(inputs):
        if phase:
            for (_, part), src in zip(pairs, caches[phase].layers):
                for h, old in enumerate(part.groups):
                    k, v = src.keys[0, h], src.values[0, h]
                    part.groups[h] = (GrowingGroup(k, v, capacity=capacity,
                                                   promotion_delay=old.promotion_delay)
                                      if part.compact else decode.RawGroup(k, v, capacity))
        for i, position in enumerate(positions):
            for layer, reader in zip(model.model.layers, readers):
                layer.self_attn.rekv_step = reader, position, True, None
            logits = model(input_ids=tokens[i, :, None], position_ids=position[:, None],
                           use_cache=False, logits_to_keep=1).logits[:, 0]
            if not torch.equal(logits.view(torch.uint8), saved[phase][i].view(torch.uint8)):
                delta = (logits.float() - saved[phase][i].float()).abs().max().item()
                raise ArithmeticError(f"fresh {arm} differs at phase {phase} step {i} by {delta}")
            count += logits.numel()
    for layer in model.model.layers:
        del layer.self_attn.rekv_step
    return count


def elapsed(start):
    torch.cuda.synchronize()
    return (perf_counter_ns() - start) / 1000


def run(model, ids, plan, inputs, arm, warmup):
    phases, caches, saved = [], [], []
    capacity = plan[-1][0] + plan[-1][2]
    # RawGroup trusts the device index. Check both slots before binding the graph.
    # The token at capacity is a target only and never enters the KV buffers.
    if ids.size(1) <= capacity or any(max(a, b) + n > capacity for a, b, n in plan):
        raise ValueError("phase exceeds the KV capacity or lacks a next-token target")
    begin, end = (torch.cuda.Event(enable_timing=True) for _ in range(2))
    for phase, (a, b, length) in enumerate(plan):
        positions, tokens = inputs[phase]
        torch.cuda.synchronize()
        start = perf_counter_ns()
        arrivals = ids[:2] if phase == 0 else ids[phase+1:phase+2]
        cache, prefill_us = decode.prefill(model, arrivals, b)
        caches.append(cache)
        model.config._attn_implementation = decode.BACKEND
        install_start = perf_counter_ns()
        if phase:
            runner.replace(cache)
        else:
            runner = Pair(model, cache, capacity, arm)
        install_us = elapsed(install_start)
        admission_us = (perf_counter_ns() - start) / 1000
        if not phase:
            start = perf_counter_ns()
            replay = runner.capture(tokens[0, :, None], positions[0], a)
            capture_us = elapsed(start)
        samples = []
        outputs = []
        for i in range(length):
            token, position = tokens[i, :, None], positions[i]
            torch.cuda.synchronize()
            start = perf_counter_ns()
            begin.record()
            logits, predicted = replay(token, position)
            end.record()
            end.synchronize()
            wall = (perf_counter_ns() - start) / 1000
            pressure, bad, fallback, repairs = runner.stats.tolist()
            if bad or not torch.isfinite(logits).all().item():
                raise ArithmeticError(f"invalid {arm} at phase {phase} step {i}")
            if i == 0 or i == length - 1:
                runner.check_lengths([a+i+1, b+i+1])
            outputs.append(logits.clone())
            if phase or i >= warmup:
                nll = torch.nn.functional.cross_entropy(
                    logits.float(), tokens[i+1], reduction="none").tolist()
                samples.append(dict(rows=[a+i+1, b+i+1], wall_us=wall,
                                    gpu_us=1000 * begin.elapsed_time(end),
                                    pressure_max=pressure if runner.groups else None,
                                    fallback_heads=int(fallback), repairs=int(repairs),
                                    top1=predicted.tolist(), next_nll=nll))
        saved.append(outputs)
        phases.append(dict(phase=phase, prefill_us=prefill_us, install_us=install_us,
                           admission_us=admission_us,
                           wall_us=sum(s["wall_us"] for s in samples),
                           gpu_us=sum(s["gpu_us"] for s in samples),
                           checked_heads=6 * len(runner.groups) * len(samples),
                           pressure_max=(max(s["pressure_max"] for s in samples)
                                         if runner.groups else None), samples=samples))
    for layer in model.model.layers:
        del layer.self_attn.rekv_step
    del replay, runner
    checked = fresh_check(model, caches, inputs, saved, capacity, arm)
    return dict(arm=arm, capture_us=capture_us, phases=phases,
                equal_fresh_logits_including_warmup=checked), saved


def emit(**record):
    print(json.dumps(record, allow_nan=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--long", type=int, default=31615)
    parser.add_argument("--short", type=int, default=7935)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--warmup", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=1)
    args = parser.parse_args()
    plan = schedule(args.long, args.short, args.steps, args.warmup)
    if args.repeats < 1:
        parser.error("repeats must be positive")
    protocol = json.loads((decode.HERE / "protocol.json").read_bytes())
    manifest = decode.sha_file(args.capture / "manifest.json")
    if manifest != protocol["capture_sha256"]:
        raise ValueError("expected the pinned seventh manifest")
    sources = {name: decode.sha_file(decode.HERE / name)
               for name in (*protocol["sources_sha256"], "turnover.py", "protocol.json")}
    emit(run=dict(checkpoint=decode.CHECKPOINT, revision=decode.REVISION, manifest=manifest,
                  prompts=NAMES, schedule=plan, warmup=args.warmup, repeats=args.repeats,
                  sources_sha256=sources, device=torch.cuda.get_device_name(),
                  torch=torch.__version__, cuda=torch.version.cuda, triton=triton.__version__,
                  transformers=decode.transformers.__version__))
    model = decode.load_model(args.checkpoint)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        ids = decode.read_tokens(args.capture, NAMES, args.long + 3 * args.steps + 1)
        inputs = []
        for phase, (a, b, length) in enumerate(plan):
            positions = torch.arange(length, device="cuda")[:, None] + ids.new_tensor([a, b])
            tokens = torch.stack((ids[0, a:a+length+1], ids[phase+1, b:b+length+1]), dim=1)
            inputs.append((positions, tokens))
        for repeat in range(args.repeats):
            results = {}
            for arm in (ARMS if repeat % 2 == 0 else ARMS[::-1]):
                result, results[arm] = run(model, ids, plan, inputs, arm, args.warmup)
                emit(repeat=repeat, **result)
            for phase in range(3):
                skip = args.warmup if phase == 0 else 0
                x, y = (torch.stack(results[arm][phase][skip:]) for arm in ARMS)
                emit(repeat=repeat, phase=phase,
                     max_abs_logit_difference=(x.float()-y.float()).abs().amax((0, 2)).tolist(),
                     top1_disagreements=(x.argmax(-1) != y.argmax(-1)).sum(0).tolist())


if __name__ == "__main__":
    main()
