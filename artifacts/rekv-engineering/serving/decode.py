"""Replay growing KV caches through the full pinned Qwen2.5 decoder."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn.attention import SDPBackend, sdpa_kernel
from torch.nn.functional import cross_entropy, scaled_dot_product_attention
from transformers import AttentionInterface, AutoModelForCausalLM
import transformers
import triton
import triton.language as tl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "controls"))
from growing import GrowingGroup
from lossless_control import LosslessGroup
from packed_exact import LOG2_E, SCORE_SCALE, _merge_splits, _split_kv


BACKEND = "rekv_serving_replay"
REVISION = "989aa7980e4cf806f80c7fef2b1adb7bc71aa306"
CHECKPOINT = {
    "config.json": "98d2ff8cc47488d08a2b0b3acf4eb99ef210779b42bd48605f6b8e36acdbf670",
    "model.safetensors": "dd924a11b4c220f385b51ffa522daea7c9f3d850e31b162bb5661df483c6d3ee",
}
ARMS = ("flash", "raw_split", "packed_lossless", "compact", "compact_frozen",
        "compact_frobenius", "compact_stagger", "mixed")


@triton.jit
def _append_control(Key, Value, K, V, Position):
    c = tl.arange(0, 128)
    at = tl.load(Position).to(tl.int32) * 128 + c
    tl.store(K + at, tl.load(Key + c))
    tl.store(V + at, tl.load(Value + c))


@triton.jit
def _raw_segments(Q, K, V, Pivot, Mass, Num, Position,
                  SCALE: tl.constexpr, E: tl.constexpr):
    n = tl.load(Position).to(tl.int32) + 1
    t = tl.cdiv(n, 128)
    if tl.program_id(0) < t:
        _split_kv(Q, K, V, K, K, V, V, Pivot, Mass, Num, n, 0, t, 128, 0, SCALE, E)


@triton.jit
def _raw_reduce(Pivot, Mass, Num, Out, Position, CAP: tl.constexpr, E: tl.constexpr):
    t = tl.cdiv(tl.load(Position).to(tl.int32) + 1, 128)
    _merge_splits(Pivot, Mass, Num, Out, t, CAP, 8, E)


@triton.jit
def _certificates(Pointers, Stats, GROUPS: tl.constexpr, HEAD_BLOCK: tl.constexpr,
                  REPAIR_BLOCK: tl.constexpr):
    h = tl.arange(0, HEAD_BLOCK)
    exists = h < 6 * GROUPS
    pp = tl.load(Pointers + h // 6, exists, 0).to(tl.pointer_type(tl.float32))
    fp = tl.load(Pointers + GROUPS + h // 6, exists, 0).to(tl.pointer_type(tl.int32))
    p = tl.load(pp + h % 6, exists, 0.)
    failed = ~((p >= 0.) & (p <= 0.04999999701976776))
    fallback = tl.load(fp + h % 6, exists, 0)
    r = tl.arange(0, REPAIR_BLOCK)
    present = r < 8 * GROUPS
    rp = tl.load(Pointers + 2 * GROUPS + r // 8, present, 0).to(tl.pointer_type(tl.int32))
    repaired = tl.load(rp + r % 8, present, -1) >= 0
    tl.store(Stats, tl.max(tl.where(failed, 0.0, p), 0))
    tl.store(Stats + 1, tl.sum(failed.to(tl.int32), 0).to(tl.float32))
    tl.store(Stats + 2, tl.sum(fallback, 0).to(tl.float32))
    tl.store(Stats + 3, tl.sum(repaired.to(tl.int32), 0).to(tl.float32))


class FlashLayer:
    def __init__(self, k, v, capacity):
        self.rows = k.size(2)
        shape = (k.size(0), 2, capacity, 128)
        self.k = k.new_empty(shape)
        self.v = v.new_empty(shape)
        self.k[:, :, :self.rows].copy_(k)
        self.v[:, :, :self.rows].copy_(v)

    def step(self, q, k, v, position, graphed):
        self.k[:, :, self.rows].copy_(k[:, :, 0])
        self.v[:, :, self.rows].copy_(v[:, :, 0])
        self.rows += 1
        return scaled_dot_product_attention(
            q, self.k[:, :, :self.rows], self.v[:, :, :self.rows],
            dropout_p=0., is_causal=False, enable_gqa=True,
        ).transpose(1, 2)


class RawGroup:
    def __init__(self, k, v, capacity):
        self.k = k.new_empty((capacity, 128))
        self.v = v.new_empty((capacity, 128))
        self.k[:len(k)].copy_(k)
        self.v[:len(v)].copy_(v)
        self.tiles = triton.cdiv(capacity, 128)
        self.block = triton.next_power_of_2(self.tiles)
        self.pivot, self.mass, self.num = (
            k.new_empty(shape, dtype=torch.float32)
            for shape in ((6 * self.tiles,), (6 * self.tiles,), (6 * self.tiles, 128))
        )
        self.out = k.new_empty((6, 128))

    def step(self, q, k, v, position, graphed):
        _append_control[(1,)](k, v, self.k, self.v, position, num_warps=1)
        _raw_segments[(self.tiles,)](q, self.k, self.v, self.pivot, self.mass, self.num,
                                     position, SCORE_SCALE, LOG2_E, num_warps=4, num_stages=1)
        _raw_reduce[(6, 16)](self.pivot, self.mass, self.num, self.out, position,
                             self.block, LOG2_E, num_warps=4)
        return self.out


class GroupLayer:
    def __init__(self, k, v, capacity, streams, arm, layer_index):
        self.streams = streams
        self.compact = arm.startswith("compact")
        operands = [(k[b, g], v[b, g]) for b in range(k.size(0)) for g in range(2)]
        if self.compact:
            self.groups = [
                GrowingGroup(x, y, capacity=capacity, promotion=arm != "compact_frozen",
                             tight=arm != "compact_frobenius",
                             promotion_delay=(128 * (len(operands) * layer_index + i) //
                                              (28 * len(operands))) if arm == "compact_stagger" else 0)
                for i, (x, y) in enumerate(operands)
            ]
        else:
            reader = LosslessGroup if arm == "packed_lossless" else RawGroup
            self.groups = [reader(x, y, capacity) for x, y in operands]

    def step(self, q, k, v, position, graphed):
        parent = torch.cuda.current_stream(q.device)
        parts = []
        for i, (group, stream) in enumerate(zip(self.groups, self.streams)):
            batch, head = divmod(i, 2)
            stream.wait_stream(parent)
            with torch.cuda.stream(stream):
                operands = (q[batch, head * 6:(head + 1) * 6, 0],
                            k[batch, head, 0], v[batch, head, 0])
                if self.compact:
                    if graphed:
                        out, _ = group.append_and_enqueue_at(*operands, position)
                    else:
                        out, _ = group.append_and_enqueue(*operands)
                else:
                    out = group.step(*operands, position, graphed)
                parts.append(out)
        for stream in self.streams:
            parent.wait_stream(stream)
        return torch.stack(parts).view(q.size(0), 1, 12, 128)


def _attention(module, q, k, v, mask, *, dropout, scaling, sliding_window=None, **kwargs):
    if (q.shape[1:] != (12, 1, 128) or k.shape[1:] != (2, 1, 128)
            or v.shape != k.shape or mask is not None or dropout != 0. or sliding_window
            or not math.isclose(scaling, 128 ** -.5)):
        raise ValueError("the replay backend requires one unmasked causal decode row")
    step, position, graphed, events = module.rekv_step
    if events is not None:
        events[0].record()
    out = step(q, k, v, position, graphed)
    if events is not None:
        events[1].record()
    return out, None


class DecoderStep:
    def __init__(self, model, cache, capacity, arm, profile_layers, compact_layers, mixed_baseline):
        self.model, self.arm = model, arm
        self.layers = []
        self.b = cache.layers[0].keys.size(0)
        streams = [torch.cuda.Stream() for _ in range(2 * self.b)]
        for index, layer in enumerate(cache.layers):
            pair = layer.keys, layer.values
            choice = arm
            if arm == "mixed":
                choice = "compact_stagger" if index in compact_layers else mixed_baseline
            self.layers.append(FlashLayer(*pair, capacity) if choice == "flash" else
                               GroupLayer(*pair, capacity, streams, choice, index))
        self.events = [None] * len(self.layers)
        if profile_layers:
            self.events = [tuple(torch.cuda.Event(enable_timing=True, external=True) for _ in range(2))
                           for _ in self.layers]
        self.stats = torch.zeros(4, device="cuda", dtype=torch.float32)
        self.groups = [group for layer in self.layers if isinstance(layer, GroupLayer)
                       and layer.compact for group in layer.groups]
        if self.groups:
            pointers = [getattr(g, field).data_ptr()
                        for field in ("pressure", "need", "selected") for g in self.groups]
            self.pointers = torch.tensor(pointers, dtype=torch.int64, device="cuda")
        self.promotion_delays = [g.promotion_delay for g in self.groups if g.promotion]

    def forward(self, token, position, *, graphed=False):
        for layer, state, events in zip(self.model.model.layers, self.layers, self.events):
            layer.self_attn.rekv_step = state.step, position, graphed, events
        logits = self.model(input_ids=token, position_ids=position.view(1, 1).expand(self.b, 1),
                            use_cache=False, logits_to_keep=1).logits[:, 0]
        predicted = logits.argmax(-1)
        if self.groups:
            n = len(self.groups)
            _certificates[(1,)](self.pointers, self.stats, n, triton.next_power_of_2(6*n),
                                triton.next_power_of_2(8*n), num_warps=4)
        return logits, predicted

    def capture(self, token, position, first_row):
        """Warm kernels and bind one graph with a mutable absolute row index."""
        saved = [(g.geometry.clone(), g.scales.clone()) for g in self.groups]
        static_token = token.contiguous().clone()
        static_position = position.clone()
        stream = torch.cuda.Stream()
        stream.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(stream):
            self.forward(static_token, static_position, graphed=True)
            for group, (geometry, scales) in zip(self.groups, saved):
                group.cursor.fill_(first_row)
                group.geometry.copy_(geometry)
                group.scales.copy_(scales)
        torch.cuda.current_stream().wait_stream(stream)
        torch.cuda.synchronize()
        graph = torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph, stream=stream):
            logits, predicted = self.forward(static_token, static_position, graphed=True)

        def replay(token, position):
            static_token.copy_(token)
            static_position.copy_(position)
            graph.replay()
            return logits, predicted

        return replay


def sha_file(path):
    with path.open("rb") as stream:
        digest = sha256()
        for chunk in iter(lambda: stream.read(2**22), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tokens(root, names, stop):
    manifest = json.loads((root / "manifest.json").read_bytes())
    if manifest["revision"] != REVISION:
        raise ValueError("capture checkpoint mismatch")
    entries = {entry["id"]: entry for entry in manifest["prompts"]}
    prompts = []
    for name in names:
        entry = entries[name]
        ids = np.load(root / name / "token_ids.npy", allow_pickle=False)
        if (ids.ndim != 1 or len(ids) < stop or len(ids) != entry["rows"]
                or sha256(ids.astype("<u4").tobytes()).hexdigest() != entry["token_ids_sha256_le_u32"]):
            raise ValueError(f"invalid pinned token sequence {name}")
        prompts.append(ids[:stop].astype(np.int64))
    return torch.tensor(np.stack(prompts), device="cuda")


def load_model(checkpoint):
    for filename, digest in CHECKPOINT.items():
        if sha_file(checkpoint / filename) != digest:
            raise ValueError(f"checkpoint hash mismatch in {filename}")
    model = AutoModelForCausalLM.from_pretrained(checkpoint, local_files_only=True,
                                                dtype=torch.bfloat16, attn_implementation="sdpa")
    model.eval().to("cuda")
    config = model.config
    if (config.model_type, config.num_hidden_layers, config.num_attention_heads,
            config.num_key_value_heads, config.hidden_size) != ("qwen2", 28, 12, 2, 1536):
        raise ValueError("unexpected decoder configuration")
    AttentionInterface.register(BACKEND, _attention)
    return model


def prefill(model, tokens, size):
    model.config._attn_implementation = "sdpa"
    torch.cuda.synchronize()
    start = perf_counter_ns()
    cache = model.model(input_ids=tokens[:, :size].contiguous(), use_cache=True).past_key_values
    torch.cuda.synchronize()
    return cache, (perf_counter_ns() - start) / 1e3


def run_arm(model, cache, tokens, args, arm):
    allocated = torch.cuda.memory_allocated()
    start = perf_counter_ns()
    step = DecoderStep(model, cache, args.prefix + args.steps, arm, args.profile_layers,
                       args.compact_layers, args.mixed_baseline)
    torch.cuda.synchronize()
    initialize_us = (perf_counter_ns() - start) / 1e3
    initialized_bytes = torch.cuda.memory_allocated() - allocated
    model.config._attn_implementation = BACKEND
    start_event, end_event = (torch.cuda.Event(enable_timing=True) for _ in range(2))
    samples = []
    begin = args.prefix - args.warmup
    stop = args.prefix + args.steps
    positions = torch.arange(begin, stop, dtype=torch.int64, device="cuda")
    forward = step.forward
    capture_us = None
    graph_bytes = None
    if args.execution == "graph":
        allocated = torch.cuda.memory_allocated()
        start = perf_counter_ns()
        forward = step.capture(tokens[:, begin:begin+1], positions[0], begin)
        torch.cuda.synchronize()
        capture_us = (perf_counter_ns() - start) / 1e3
        graph_bytes = torch.cuda.memory_allocated() - allocated
    previous = None
    for i, row in enumerate(range(begin, stop)):
        token = (previous[:, None] if args.feedback == "greedy" and row > args.prefix else
                 tokens[:, row:row+1].contiguous())
        target = tokens[:, row+1].contiguous()
        position = positions[i]
        start = perf_counter_ns()
        start_event.record()
        logits, predicted = forward(token, position)
        end_event.record()
        end_event.synchronize()
        wall = (perf_counter_ns() - start) / 1e3
        gpu = 1e3 * start_event.elapsed_time(end_event)
        pressure, bad, fallback, repair = step.stats.tolist()
        if bad or not torch.isfinite(logits).all().item():
            raise ArithmeticError(f"{arm} returned an invalid result at row {row}")
        previous = predicted
        if row >= args.prefix:
            nll = (cross_entropy(logits.float(), target, reduction="none").tolist()
                   if args.feedback == "teacher" else None)
            promoted = sum(row + 1 - delay >= 128 and (row + 1 - delay) % 128 == 0
                           for delay in step.promotion_delays)
            samples.append({"rows": row + 1, "boundary": (row + 1) % 128 == 0,
                            "wall_us": wall, "gpu_us": gpu, "pressure_max": pressure,
                            "fallback_heads": int(fallback), "repairs": int(repair), "promoted": promoted,
                            "top1": predicted.tolist(), "next_nll": nll})
            if args.profile_layers:
                samples[-1]["layer_attention_us"] = [1000. * a.elapsed_time(b) for a, b in step.events]
    for layer in model.model.layers:
        del layer.self_attn.rekv_step
    return {"arm": arm, "initialize_us": initialize_us, "initialize_bytes": initialized_bytes,
            "capture_us": capture_us, "graph_bytes": graph_bytes, "samples": samples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--prompt", nargs="+", action="append", required=True)
    parser.add_argument("--prefix", type=int, default=32511)
    parser.add_argument("--steps", type=int, default=256)
    parser.add_argument("--warmup", type=int, default=8)
    parser.add_argument("--arms", nargs="+", choices=ARMS,
                        default=("flash", "raw_split", "packed_lossless", "compact"))
    parser.add_argument("--execution", choices=("eager", "graph"), default="eager")
    parser.add_argument("--feedback", choices=("teacher", "greedy"), default="teacher")
    parser.add_argument("--profile-layers", action="store_true")
    parser.add_argument("--compact-layers", nargs="+", type=int)
    parser.add_argument("--mixed-baseline", choices=("raw_split", "packed_lossless"), default="raw_split")
    args = parser.parse_args()
    if not 0 < args.warmup < args.prefix or not 0 < args.steps or args.prefix + args.steps >= 32768:
        parser.error("invalid warmup, prefix or continuation length")
    if args.execution == "graph" and "flash" in args.arms:
        parser.error("the native Flash arm uses a host-visible slice and requires eager execution")
    if "mixed" in args.arms and (not args.compact_layers
                                 or not all(0 <= layer < 28 for layer in args.compact_layers)):
        parser.error("mixed requires layer indices between zero and 27")
    sources = (HERE / filename for filename in
               ("decode.py", "growing.py", "promotion.py", "lossless_control.py"))
    print(json.dumps({"run": {"checkpoint": CHECKPOINT, "revision": REVISION,
                              "manifest": sha_file(args.capture / "manifest.json"),
                              "prefix": args.prefix, "steps": args.steps, "warmup": args.warmup,
                              "arms": list(args.arms), "execution": args.execution,
                              "feedback": args.feedback, "profile_layers": args.profile_layers,
                              "compact_layers": args.compact_layers, "mixed_baseline": args.mixed_baseline,
                              "sources_sha256": {path.name: sha_file(path) for path in sources},
                              "torch": torch.__version__,
                              "transformers": transformers.__version__, "triton": triton.__version__,
                              "cuda": torch.version.cuda, "device": torch.cuda.get_device_name()}}),
          flush=True)
    model = load_model(args.checkpoint)
    with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
        for index, names in enumerate(args.prompt):
            tokens = read_tokens(args.capture, names, args.prefix + args.steps + 1)
            cache, prefill_us = prefill(model, tokens, args.prefix - args.warmup)
            for arm in (args.arms if index % 2 == 0 else tuple(reversed(args.arms))):
                result = run_arm(model, cache, tokens, args, arm)
                print(json.dumps({"prompts": names, "prefill_us": prefill_us, **result}, allow_nan=False),
                      flush=True)


if __name__ == "__main__":
    main()
