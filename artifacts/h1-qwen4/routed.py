"""Block-zero routed sensitivity. Use the same upstream FP32 inputs in both weight arms."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn import functional as F
from transformers.models.qwen4_moe.configuration_qwen4_moe import Qwen4MoeTextConfig

from bench import crest, machine, signs, signature
from fetch import digest, LAYER
from fp8_weights import HEADERS, PREFIX
from select_mask import LIB, load_greedy, select
from tables import check, mixed, walsh

HERE = Path(__file__).resolve().parent


def array_hash(a):
    return sha256(a.tobytes()).hexdigest()


def bf16(path, shape, i=0):
    n = math.prod(shape)
    words = np.fromfile(path, dtype="<u2", count=n, offset=i * n * 2)
    return torch.from_numpy((words.astype("<u4") << 16).view("<f4").reshape(shape))


class Weights:
    def __init__(self, root):
        self.root = root
        self.meta = json.loads((root / "routed_tensors.json").read_text())
        self.fp8 = root / "fp8"
        self.ranges = json.loads((self.fp8 / "fp8.json").read_text())["ranges"]
        self.headers = {}
        for i in (11, 12):
            path = self.fp8 / f"{i}.json"
            if digest(path) != HEADERS[i]:
                raise ValueError("shard header")
            self.headers[i] = json.loads(path.read_text())
        for path, rec in self.ranges.items():
            if digest(self.fp8 / path) != rec["sha256"]:
                raise ValueError(path)
        for name, shape in (("gate_up_proj", [256, 1024, 2048]), ("down_proj", [256, 2048, 512])):
            key = PREFIX + name
            path = self.root / (key + ".bin")
            meta = self.meta[key]
            if meta["dtype"] != "BF16" or meta["shape"] != shape or digest(path) != meta["sha256"]:
                raise ValueError(key)

    def read_fp8(self, i, proj):
        index = 12 if proj == "down" else 11

        def read(kind):
            name = f"{PREFIX}{i}.{proj}_proj.{kind}"
            entry = self.headers[index][name]
            start, end = entry["data_offsets"]
            for path, rec in self.ranges.items():
                if path.startswith(f"{index}-") and rec["offset"] <= start and end <= rec["stop"]:
                    dtype = torch.float8_e4m3fn if kind == "weight" else torch.float32
                    raw = np.fromfile(
                        self.fp8 / path, dtype=np.uint8, count=end - start, offset=start - rec["offset"]
                    )
                    return torch.from_numpy(raw).view(dtype).reshape(entry["shape"]).float()
            raise ValueError(f"missing expert tensor {name}")

        w, scale = read("weight"), read("weight_scale_inv")
        if not (torch.isfinite(scale).all() and torch.all(scale > 0) and torch.isfinite(w).all()):
            raise ValueError("invalid FP8 weights")
        rows, cols = w.shape
        w.view(rows // 128, 128, cols // 128, 128).mul_(scale[:, None, :, None])
        return w

    def pair(self, i):
        gate, up = bf16(self.root / (PREFIX + "gate_up_proj.bin"), (1024, 2048), i).chunk(2)
        down = bf16(self.root / (PREFIX + "down_proj.bin"), (2048, 512), i)
        f8 = tuple(self.read_fp8(i, name) for name in ("gate", "up", "down"))
        return (gate, up, down), f8


def capture(directory, root):
    meta = json.loads((directory / "capture.json").read_text())

    def load(name, shape):
        p = directory / (name + ".npy")
        if digest(p) != meta["outputs"][p.name]["sha256"]:
            raise ValueError(name)
        return torch.from_numpy(np.load(p, allow_pickle=False)).reshape(shape)

    hidden = load("hidden", (5760, 2048))
    index = load("indices", (5760, 8))
    scores = load("scores", (5760, 8))
    name = LAYER + "mlp.gate.weight"
    path = root / (name + ".bin")
    if digest(path) != meta["tensors"][name]["sha256"]:
        raise ValueError("routing weights")
    router = bf16(path, (256, 2048))
    values, ix = torch.topk(F.linear(hidden, router).softmax(-1), 8)
    if Qwen4MoeTextConfig.from_dict(meta["text_config"]).norm_topk_prob:
        values = values / values.sum(-1, keepdim=True)
    if not torch.equal(index, ix) or not torch.allclose(scores, values, atol=1e-5, rtol=1e-4):
        raise ValueError("router replay")
    return hidden, index, float((scores - values).abs().max())


def test(h, bank, later, func):
    packed = select(h, bank, func)
    dense = select(h, bank, func, "dense")
    if signature(packed) != signature(dense):
        raise ArithmeticError("integer check disagreement")

    def peaks(a, s):
        x = a.astype(np.float64)
        return crest(x @ (h * s).astype(np.float64).T, x)

    mask = signs(packed)
    initial = peaks(bank, np.ones(512, np.int8))
    selected = peaks(bank, mask)
    future = peaks(later, mask)
    lam = math.sqrt(2 * math.log(4 * len(bank) * 512))
    if not selected.max() < lam:
        raise ArithmeticError("raw peak failed")
    limit = packed["limit"]
    return dict(
        q=packed["q"],
        limit=limit,
        beta=packed["beta"],
        peak0=float(initial.max()),
        initial_raw_misses=int((initial > lam).sum()),
        peak=float(selected.max()),
        later_peak=float(future.max(initial=0)),
        later_misses=int((future > lam).sum()),
        fallback=packed["fallback"],
        packed_ns=packed["total_ns"],
        dense_ns=dense["total_ns"],
        attempts=[
            dict(
                kind=v["kind"],
                peak=v["peak"],
                failures=v["failures"],
                active=v["active"],
                mask=None if v["kind"] == "plain" else v["signs"],
            )
            for v in packed["attempts"]
        ],
    )


def evaluate(expert, weights, hidden, index, tables, func):
    where = torch.nonzero(index == expert, as_tuple=True)[0]
    counts = np.histogram(where.numpy(), [0, 576, 2304, 4032, 5760])[0].tolist()
    if len(where) != len(torch.unique(where)):
        raise ValueError("duplicate expert")
    bf, fp = weights.pair(expert)
    deltas = [
        float(torch.linalg.vector_norm(b - a) / torch.linalg.vector_norm(a)) for a, b in zip(bf, fp)
    ]
    result = dict(
        expert=expert, token_counts=counts, positions=array_hash(where.numpy()), relative_l2=deltas
    )
    for kind, (gate, up, down) in (("bf16", bf), ("fp8", fp)):

        def inputs(indices):
            x = hidden[indices]
            return (F.silu(F.linear(x, gate)) * F.linear(x, up)).numpy()

        cal = inputs(where[where < 576])
        later = inputs(where[where >= 576])
        bank = np.concatenate((cal, down.numpy()))
        runs = {name: test(h, bank, later, func) for name, h in tables.items()}
        result[kind] = dict(bank=array_hash(bank), later=array_hash(later), tests=runs)
    return result


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("first", type=int, choices=range(0, 256, 32))
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    root = args.root
    if args.out.exists():
        parser.error("use a fresh path")
    func = load_greedy()
    start = perf_counter_ns()
    weights = Weights(root)
    hidden, index, delta = capture(root / "capture", root)
    tables = {"walsh": walsh(512), "mixed": mixed(512)}
    sources = [
        "routed.py",
        "fp8_weights.py",
        "fetch.py",
        "tables.py",
        "select_mask.py",
        "bench.py",
        "followup.md",
        "greedy.cpp",
    ]
    result = dict(
        versions=machine(),
        torch=torch.__version__,
        lib=digest(LIB),
        sources={k: digest(HERE / k) for k in sources},
        tables={k: check(h) for k, h in tables.items()},
        inputs={
            p.name: digest(p)
            for p in (root / "capture/capture.json", root / "fp8/fp8.json", root / "routed_tensors.json")
        },
        max_router_delta=delta,
        first=args.first,
        setup_ns=perf_counter_ns() - start,
    )
    runs = []
    for e in range(args.first, args.first + 32):
        runs.append(evaluate(e, weights, hidden, index, tables, func))
    result.update(runs=runs, elapsed_ns=perf_counter_ns() - start)
    with args.out.open("x") as f:
        json.dump(result, f, sort_keys=True, allow_nan=False, separators=(",", ":"))
        f.write("\n")
    print(
        "Experts",
        args.first,
        args.first + 31,
        "nontrivial masks",
        sum(
            len(s["attempts"]) > 1
            for r in runs
            for kind in ("bf16", "fp8")
            for s in r[kind]["tests"].values()
        ),
        "receipt",
        digest(args.out),
        flush=True,
    )


if __name__ == "__main__":
    main()
