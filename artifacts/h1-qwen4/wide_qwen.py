"""The first real top-eight gate/up product at inner width 2048."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import torch

from bench import digest, machine
from routed import Weights, capture
from tables import check, mixed, walsh
from wide import bounded, score

HERE = Path(__file__).resolve().parent


def table(name):
    return walsh(2048) if name == "walsh" else np.kron(mixed(512), walsh(4))


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("kind", choices=["bf16", "fp8"])
    parser.add_argument("name", choices=["walsh", "mixed"])
    args = parser.parse_args()
    root, kind, name = args.root, args.kind, args.name
    path = root / f"wide-{kind}-{name}.json"
    if path.exists():
        parser.error("fresh outputs only")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    start = perf_counter_ns()
    weights = Weights(root)
    hidden, index, diff = capture(root / "capture", root)
    ids = index[0].tolist()
    if diff or len(set(ids)) != 8:
        raise ValueError("inconsistent routing")
    blocks = [weights.pair(e)[int(kind == "fp8")][:2] for e in ids]
    x = np.vstack([hidden[:1].numpy()] + [a.numpy() for pair in blocks for a in pair]).astype(float)
    if x.shape != (8193, 2048):
        raise ValueError("shape")
    loaded = perf_counter_ns()
    a = table(name)
    info = check(a)
    checked = perf_counter_ns()
    s, run = bounded(a, x)
    alt, control = bounded(a, x, "dense")
    if control["attempts"] != run["attempts"] or not np.array_equal(alt, s):
        raise ValueError("inconsistent decisions")

    app = perf_counter_ns()
    x1, y1, peak2 = score(a, x, 1, s)
    got = x1 @ y1
    elapsed = perf_counter_ns() - app
    ref = np.concatenate([(x[0] @ block.numpy().astype(float).T) for pair in blocks for block in pair])
    err = float(np.linalg.norm(got - ref) / np.linalg.norm(ref))
    limit2 = float(2 * np.log(4 * x.size))
    if not err < 1e-11 or (run["passed"] and not peak2 <= limit2):
        raise ArithmeticError("wide product check")
    sources = [
        "wide_qwen.py",
        "benchmark.md",
        "wide.py",
        "bench.py",
        "tables.py",
        "select_mask.py",
        "routed.py",
        "fetch.py",
        "fp8_weights.py",
    ]
    inputs = [root / "capture/capture.json", root / "routed_tensors.json", root / "fp8/fp8.json"]
    result = dict(
        machine=machine(),
        torch=torch.__version__,
        kind=kind,
        name=name,
        ids=ids,
        table=info,
        sources={k: digest(HERE / k) for k in sources},
        inputs={p.name: digest(p) for p in inputs},
        shape=list(x.shape),
        bank=sha256(memoryview(x)).hexdigest(),
        load_ns=loaded - start,
        generate_check_ns=checked - loaded,
        transform_check_ns=elapsed,
        packed=run,
        dense=control,
        peak2=peak2,
        limit2=limit2,
        relative_l2=err,
    )
    with path.open("x") as f:
        json.dump(result, f, allow_nan=False, indent=2)
        f.write("\n")
    print(
        path,
        "peak / limit",
        np.sqrt(peak2),
        np.sqrt(limit2),
        "attempts",
        len(run["attempts"]),
        "certified",
        run["passed"],
        "product error",
        err,
        "packed and dense seconds",
        run["total_ns"] / 1e9,
        control["total_ns"] / 1e9,
        flush=True,
    )


if __name__ == "__main__":
    main()
