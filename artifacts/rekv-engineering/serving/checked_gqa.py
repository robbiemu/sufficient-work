"""Checked successor to the frozen paired_gqa.py. Same benchmark and --audit CLI.

Keep the measured kernels and numerical audit in the pinned driver. Both entry
points check compact decisions before the original NumPy code can cast tile IDs.
"""
import argparse
from base64 import b64decode, b64encode
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct
from time import perf_counter_ns

FROZEN = "d5a0a041318c3bfc9a5466439a4acc2511706bf1d63652b6875d7dd3c9478463"
PASS = 0.04999999701976776
OUTPUT_BYTES = 64 * 12 * 128 * 2
GROUP = struct.Struct("<32f")


def sources(original):
    if sha256(json.dumps(original, sort_keys=True).encode()).hexdigest() != FROZEN:
        raise ValueError("unexpected measured sources")
    return original | {"checked_gqa.py": sha256(Path(__file__).read_bytes()).hexdigest()}


def check_telemetry(payload, first):
    """Check the panel's extra invariants before any conversion to integers."""
    if len(payload) != OUTPUT_BYTES + 64 * 2 * GROUP.size:
        raise ValueError("compact payload length")
    for i, t in enumerate(GROUP.iter_unpack(payload[OUTPUT_BYTES:])):
        n = first + i // 2 + 1
        ids = t[12:20]
        wave = ids != (-1,) * 8
        if wave and (len(set(ids)) != 8 or not all(x.is_integer() and 0 <= x < n // 128 for x in ids)):
            raise ValueError("tile IDs")
        # Every capture here already has nonzero values in each group's prefix.
        # dense_triton._merge therefore uses 1/128 for a completed head.
        for p, need, prior in zip(t[:6], t[6:12], t[24:30]):
            # _pressure has a positive term for nonzero scale. Rejected
            # inputs can carry +inf without entering the repair planner.
            if not prior > 0:
                raise ValueError("provisional pressure")
            failed = prior > PASS
            if failed and prior != float("inf") and not wave:
                raise ValueError("missing repair")
            if need != failed or p != (1/128 if failed else prior):
                raise ValueError("completion")


def unpack(payload, first, arm):
    if arm == "compact":
        check_telemetry(payload, first)
    elif arm != "raw_split":
        raise ValueError("unknown arm")
    import paired_gqa
    return paired_gqa.unpack(payload, first, arm)


def verify(case, q, k, v, row, index, repeats):
    check_telemetry(b64decode(row["payload_b64"]["compact"], validate=True), case["first"])
    import paired_gqa
    return paired_gqa.verify(case, q, k, v, row, index, repeats)


def benchmark(args, pins):
    import paired_gqa as driver
    import torch
    import transformers
    import triton
    import triton.language as tl

    # The frozen driver normally initializes these globals inside benchmark().
    driver.torch, driver.triton, driver.tl = torch, triton, tl
    consume = driver.consumer_kernel()
    driver.emit({"run": dict(manifest=driver.MANIFEST, sources=pins, repeats=args.repeats, smoke=args.smoke,
                             torch=torch.__version__, triton=triton.__version__, cuda=torch.version.cuda,
                             transformers=transformers.__version__, device=torch.cuda.get_device_name())})
    with torch.inference_mode():
        for index, (case, q, k, v) in enumerate(driver.cases(args.capture, args.smoke)):
            def gpu(x):
                return torch.from_numpy(x.view(driver.np.int16)).view(torch.bfloat16).cuda()

            first = case["first"]
            prefix = [gpu(x[:first].transpose(1, 0, 2).copy())[None] for x in (k, v)]
            operands = gpu(driver.np.concatenate((q, k[first:], v[first:]), axis=1))
            positions = torch.arange(first, case["stop"], device="cuda")
            samples, evidence = [], {}
            for repeat in range(-1, args.repeats):
                for arm in driver.order(index, repeat):
                    sample, payload = driver.measure(case, prefix, operands, positions, arm, consume)
                    if repeat == -1:
                        unpack(payload, first, arm)
                        evidence[arm] = payload
                    elif payload != evidence[arm]:
                        raise ArithmeticError(f"{case} {arm}: outputs or decisions changed on pair {repeat}")
                    samples.append(dict(repeat=repeat, **sample))
            driver.emit(dict(**case, samples=samples,
                             payload_b64={arm: b64encode(data).decode() for arm, data in evidence.items()}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--smoke", action="store_true", help="first prompt and layer only")
    parser.add_argument("--repeats", type=int, default=4, choices=range(2, 13, 2))
    parser.add_argument("--audit", type=Path, help="verify an existing JSONL or JSONL.gz on CPU")
    args = parser.parse_args()
    import paired_gqa as driver

    original = driver.sources()
    pins = sources(original)
    if args.audit is None:
        benchmark(args, pins)
        return
    loader = gzip.open if args.audit.suffix == ".gz" else open
    with loader(args.audit, "rb") as receipt:
        run = json.loads(next(receipt))["run"]
        if (run["manifest"] != driver.MANIFEST or run["sources"] not in (original, pins)
                or run["repeats"] not in range(2, 13, 2)):
            raise ValueError("unexpected source, manifest or repetition count")
        driver.emit(dict(run=run, audit="panel_oracle.audit + dense.checked_dense spot", audit_sources=pins))
        for index, (case, q, k, v) in enumerate(driver.cases(args.capture, run["smoke"])):
            line = next(receipt)
            start = perf_counter_ns()
            result = verify(case, q, k, v, json.loads(line), index, run["repeats"])
            driver.emit(dict(**result, audit_ns=perf_counter_ns()-start, row_sha256=sha256(line).hexdigest()))
        if receipt.read(1):
            raise ValueError("unexpected extra receipt data")


if __name__ == "__main__":
    main()
