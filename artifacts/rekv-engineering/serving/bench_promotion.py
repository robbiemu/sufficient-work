"""Time only the two promotion kernels on the pinned sixth Qwen captures."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch
import triton

from check_promotion import allocate
from promotion import promote, promote_at
from replay import MANIFEST, cases
from seal import seal_tiles


HERE = Path(__file__).resolve().parents[1]


def graph(r, initial, call):
    call()
    torch.cuda.synchronize()
    g = torch.cuda.CUDAGraph()
    a, b = [torch.cuda.Event(enable_timing=True, external=True) for _ in range(2)]
    with torch.cuda.graph(g):
        r.scales.copy_(initial)
        a.record()
        call()
        b.record()
    g.replay()
    torch.cuda.synchronize()
    return g, a, b


def collect(graphs, repeats, warmup, scrub):
    names = list(graphs)
    samples = {name: [] for name in names}
    for iteration in range(-warmup, repeats):
        shift = iteration % len(names)
        order = names[shift:] + names[:shift]
        if iteration // len(names) % 2:
            order.reverse()
        for name in order:
            g, a, b = graphs[name]
            if scrub is None:
                g.replay()
            else:
                scrub.add_(1)
            g.replay()
            torch.cuda.current_stream().synchronize()
            if iteration >= 0:
                samples[name].append(a.elapsed_time(b) * 1000.)
    return samples


def run(case, args, scrub):
    n, prefix = len(case.k) // 128, case.sealed // 128
    k, v = [x[:128*n].reshape(n, 128, 128) for x in (case.k, case.v)]
    r = allocate(k, v)
    boundary = torch.tensor(128*n - 1, dtype=torch.int32, device="cuda")
    miss = boundary - 1
    zero = r.scales.clone()
    promote(r, 0, n-1)
    prior = r.scales.clone()
    # Include the last raw tile's scale endpoints before simulating a seal.
    x = r.v[-128:].float()
    peak = torch.sqrt((x*x).sum(1).max())
    lower = peak * (1. - 2.**-14)
    raw = torch.stack((peak * (1. + 2.**-14), lower, (lower * .05) * (1. + 2.**-20)))
    prior = torch.maximum(prior, raw)
    cpu = seal_tiles(k[-1:], v[-1:], mode="frobenius")
    graphs = {}
    for tight, mode in ((False, "frobenius"), (True, "gram4")):
        for count, name in ((32, "prefix4096"), (prefix, "prefill")):
            graphs[f"{name}_{mode}"] = graph(r, zero, lambda: promote(r, 0, count, tight=tight))
        for position, name in ((miss, "no_seal"), (boundary, "seal")):
            graphs[f"{name}_{mode}"] = graph(r, prior, lambda: promote_at(r, position, tight=tight))
        if not torch.isfinite(r.scales).all() or not torch.isfinite(r.geometry).all():
            raise ArithmeticError("unsupported capture or nonfinite seal")
        np.testing.assert_array_equal(r._key_hi[-1].cpu().numpy(), cpu.key_high[0])
        np.testing.assert_array_equal(r._shared[-1].cpu().numpy(), cpu.shared[0])
    record = {**case.provenance(), "prefill_tiles": prefix, "boundary_row": 128*n - 1,
              "boundary_in_decode": 128*n > case.sealed}
    if not args.smoke:
        record["event_us"] = {
            label: collect(graphs, args.repeats, args.warmup, buf)
            for label, buf in (("reuse", None), ("after_64MiB", scrub))
        }
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="sixth-bf16 directory")
    parser.add_argument("--repeats", type=int, default=48)
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--smoke", action="store_true", help="verify one case without timing")
    args = parser.parse_args()
    if args.repeats < 1 or args.warmup < 0:
        parser.error("expected positive repetitions and nonnegative warmup")
    files = ("serving/bench_promotion.py", "serving/check_promotion.py", "serving/promotion.py",
             "device/fixed_reader.py", "panel/cases.py", "seal/seal.py", "seal/replay.py")
    config = {
        "manifest": MANIFEST, "gpu": torch.cuda.get_device_name(),
        "torch": torch.__version__, "triton": triton.__version__, "smoke": args.smoke,
        "repeats": args.repeats, "warmup": args.warmup,
        "scope": "in-graph GPU events around packing and page measurement for one KV group",
        "sources_sha256": {f: sha256((HERE / f).read_bytes()).hexdigest() for f in files},
    }
    print(json.dumps({"run": config}), flush=True)
    scrub = torch.zeros(64*1024*1024, dtype=torch.uint8, device="cuda")
    first, count = {}, 0
    for case in cases(args.capture, MANIFEST, offsets=(63,)):
        if first.setdefault(case.workload, case.prompt) != case.prompt:
            continue
        print(json.dumps(run(case, args, scrub), allow_nan=False), flush=True)
        count += 1
        if args.smoke or count == 8:
            return
    raise ValueError("expected two layers and two groups from each workload")


if __name__ == "__main__":
    main()
