"""Paired 64-row walks on the seventh BF16 panel. One request, one GQA layer.

python -B paired_gqa.py CAPTURE [--smoke] [--repeats 4] > walks.jsonl
OPENBLAS_NUM_THREADS=1 python -B paired_gqa.py CAPTURE --audit walks.jsonl > audit.jsonl

One priming pair per case, then alternating measured pairs. Each arm installs
and captures afresh, including warm launches and any first-use compilation.
The synchronized walk consumes all 64 assembled outputs on device. Copies
to host, hashing and the independent NumPy audit are outside those timings.
"""
import argparse
from base64 import b64decode, b64encode
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from time import perf_counter_ns
from types import SimpleNamespace

import numpy as np

from run_panel import check_sources, load_protocols

HERE = Path(__file__).resolve().parent
SPARK = HERE.parents[1] / "rekv-solve" / "spark"
for path in (HERE.parent / "arithmetic", SPARK, SPARK / "integer", HERE.parents[2] / "scripts"):
    sys.path.insert(0, str(path))

from dense import checked_dense, decode
from panel_oracle import audit

ARMS = ("raw_split", "compact")
PASS = 0.04999999701976776
MANIFEST = "dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b"


def emit(value):
    print(json.dumps(value, allow_nan=False, separators=(",", ":")), flush=True)


def sources():
    _, protocol = load_protocols()
    check_sources(protocol)
    extra = ("paired_gqa.py", "../arithmetic/dense.py", "../../../scripts/kv_cert_intervals.py",
             "../../rekv-solve/spark/integer/panel_oracle.py",
             "../../rekv-solve/spark/integer/integer_oracle.py",
             "../../rekv-solve/spark/fused_guard_fast.py")
    return protocol["sources_sha256"] | {f: sha256((HERE / f).read_bytes()).hexdigest() for f in extra}


def cases(root, smoke):
    raw = (root / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != MANIFEST:
        raise ValueError("expected the seventh BF16 panel")
    manifest = json.loads(raw)
    # panel.cases intentionally restricts offsets to eight primary snapshots.
    for p in manifest["prompts"]:
        for layer in manifest["layers"]:
            name = f"layer_{layer:02d}.npz"
            data = (root / p["id"] / name).read_bytes()
            digest = sha256(data).hexdigest()
            if digest != p["layer_file_sha256"][name]:
                raise ValueError(f"capture digest mismatch for {p['id']}/{name}")
            with np.load(BytesIO(data), allow_pickle=False) as archive:
                q, k, v, positions = (archive[key] for key in ("q", "k", "v", "query_positions"))
            first, stop = p["prefill_length"], p["rows"]
            if (positions.tolist() != p["query_positions"] or positions.tolist() != list(range(first, stop))
                    or stop - first != 64 or (first + 1) % 128 == 0
                    or q.shape != (64, 12, 128) or k.shape != (stop, 2, 128) or v.shape != k.shape
                    or any(x.dtype != np.dtype("<u2") for x in (q, k, v))):
                raise ValueError("expected 64 contiguous final BF16 rows with no first-row seal")
            yield dict(prompt=p["id"], layer=layer, first=first, stop=stop, capture_sha256=digest), q, k, v
            if smoke:
                return


def consumer_kernel():
    # The same output sink runs for both arms. Save the live compact decisions
    # before the next replay overwrites the reader's borrowed buffers.
    @triton.jit(do_not_specialize=["first"])
    def consume(Out, Position, Archive, Trace, Fields, Stats, first, COMPACT: tl.constexpr):
        row = tl.load(Position).to(tl.int32) - first
        i = tl.arange(0, 2048)
        valid = i < 1536
        if COMPACT:
            valid = valid & (tl.load(Stats + 1) == 0.)
            h = tl.arange(0, 8)
            for g in tl.static_range(2):
                pressure, need, selected, checks, active, prior = Fields[g]
                at = Trace + (2 * row + g) * 32
                tl.store(at + h, tl.load(pressure + h, h < 6, 0.), h < 6)
                tl.store(at + 6 + h, tl.load(need + h, h < 6, 0), h < 6)
                tl.store(at + 12 + h, tl.load(selected + h))
                tl.store(at + 20, tl.load(checks))
                tl.store(at + 21, tl.load(active))
                tl.store(at + 22, tl.load(active + 1))
                tl.store(at + 23, tl.load(Stats + 1))
                tl.store(at + 24 + h, tl.load(prior + h, h < 6, 0.), h < 6)
                tl.store(at + 30, tl.load(Stats + 2))
                tl.store(at + 31, tl.load(Stats + 3))
        tl.store(Archive + row * 1536 + i, tl.load(Out + i, valid, 0.), valid)
    return consume


def measure(case, prefix, operands, positions, arm, consume):
    from decode import GroupLayer, _certificates

    torch.cuda.synchronize()
    allocated = torch.cuda.memory_allocated()
    start = perf_counter_ns()
    first = case["first"]
    layer = GroupLayer(*prefix, case["stop"], [torch.cuda.Stream() for _ in range(2)],
                       arm, case["layer"])
    static, pos = operands[0].clone(), positions[0].clone()
    archive = torch.empty((64, 12, 128), device="cuda", dtype=torch.bfloat16)
    trace = torch.empty((64, 2, 32), device="cuda")
    stats = torch.zeros(4, device="cuda")
    fields = ()
    if layer.compact:
        fields = tuple((g.pressure, g.need, g.selected, g.checks, g._active, g.compact_pressure)
                       for g in layer.groups)
        pointers = torch.tensor([f[i].data_ptr() for i in range(3) for f in fields],
                                dtype=torch.int64, device="cuda")
    torch.cuda.synchronize()
    installed = perf_counter_ns()
    installed_bytes = torch.cuda.memory_allocated() - allocated

    def launch():
        q, k, v = (x.view(1, -1, 1, 128) for x in static.split((12, 2, 2)))
        out = layer.step(q, k, v, pos, True)
        if layer.compact:
            _certificates[(1,)](pointers, stats, 2, 16, 16, num_warps=4)
        consume[(1,)](out, pos, archive, trace, fields, stats, first, layer.compact, num_warps=4)

    # As in DecoderStep.capture, the first row warms the actual kernels. It
    # never seals. Restore all prefix-dependent state before the walk.
    saved = [(g.geometry.clone(), g.scales.clone()) for g in layer.groups if layer.compact]

    def restore():
        for g, (geometry, scales) in zip(layer.groups, saved):
            g.cursor.fill_(first)
            g.geometry.copy_(geometry)
            g.scales.copy_(scales)

    stream = torch.cuda.Stream()
    stream.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(stream):
        launch()
        restore()
    torch.cuda.synchronize()
    graph = torch.cuda.CUDAGraph()
    with torch.cuda.graph(graph, stream=stream):
        launch()
    graph.replay()
    restore()
    archive.fill_(float("nan"))
    trace.fill_(float("nan"))
    torch.cuda.synchronize()
    ready = perf_counter_ns()
    for i in range(64):
        static.copy_(operands[i])
        pos.copy_(positions[i])
        graph.replay()
    torch.cuda.synchronize()
    done = perf_counter_ns()
    sample = dict(arm=arm, install_ns=installed-start, capture_warm_ns=ready-installed,
                  walk_ns=done-ready, total_ns=done-start, install_bytes=installed_bytes,
                  live_bytes=torch.cuda.memory_allocated()-allocated)
    words = archive.view(torch.int16).cpu().numpy().view("<u2")
    decisions = trace.cpu().numpy() if layer.compact else None
    if layer.compact and any(g.cursor.item() != case["stop"] for g in layer.groups):
        raise ArithmeticError("incomplete growing-cache walk")
    for group, cache in enumerate(layer.groups):
        for i, x in enumerate((cache.k, cache.v)):
            if not (torch.equal(x[:first], prefix[i][0, group])
                    and torch.equal(x[first:], operands[:, 12 + 2*i + group])):
                raise ArithmeticError("installed or appended BF16 operands differ")
    payload = words.tobytes() + (decisions.tobytes() if layer.compact else b"")
    return sample | {"sha256": sha256(payload).hexdigest()}, payload


def unpack(payload, first, arm):
    words = np.frombuffer(payload[:64*1536*2], "<u2").reshape(64, 12, 128)
    decode(words)  # Reject poison and nonfinite returns in either arm.
    tail = payload[words.nbytes:]
    if arm == "raw_split":
        if tail:
            raise ValueError("unexpected raw diagnostics")
        return words, None
    t = np.frombuffer(tail, "<f4").reshape(64, 2, 32)
    p, need, tiles, prior = t[:, :, :6], t[:, :, 6:12], t[:, :, 12:20], t[:, :, 24:30]
    n = np.arange(first + 1, first + 65)[:, None]
    opened = (tiles >= 0).sum(axis=-1)
    failed = ~((prior >= 0.) & (prior <= PASS))
    if not (np.all((p >= 0.) & (p <= PASS)) and np.all(need == failed)
            and np.all(p[~failed] == prior[~failed]) and np.all(t[:, :, 23] == 0)
            and np.all(t[:, :, 21] == n) and np.all(t[:, :, 22] == n // 128)
            and np.all(t[:, :, 20] == 1 + (opened > 0))
            and np.all(t[:, :, 30] == failed.sum(axis=(1, 2))[:, None])
            and np.all(t[:, :, 31] == opened.sum(axis=1)[:, None])
            and np.all((tiles >= -1) & (tiles < (n // 128)[:, :, None]))
            and all(np.all(ids == -1) or (np.all(ids >= 0) and len(set(ids)) == 8)
                    for ids in tiles.reshape(-1, 8))):
        raise ArithmeticError("invalid guard, fallback, promotion or repair telemetry")
    return words, t


def order(index, repeat):
    return ARMS if (index + repeat) % 2 == 0 else ARMS[::-1]


def benchmark(args, pins):
    global torch, triton, tl
    import torch
    import transformers
    import triton
    import triton.language as tl

    consume = consumer_kernel()
    emit({"run": dict(manifest=MANIFEST, sources=pins, repeats=args.repeats, smoke=args.smoke,
                      torch=torch.__version__, triton=triton.__version__, cuda=torch.version.cuda,
                      transformers=transformers.__version__, device=torch.cuda.get_device_name())})
    with torch.inference_mode():
        for index, (case, q, k, v) in enumerate(cases(args.capture, args.smoke)):
            def gpu(x):
                return torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).cuda()

            first = case["first"]
            prefix = [gpu(x[:first].transpose(1, 0, 2).copy())[None] for x in (k, v)]
            operands = gpu(np.concatenate((q, k[first:], v[first:]), axis=1))
            positions = torch.arange(first, case["stop"], device="cuda")
            samples, evidence = [], {}
            for repeat in range(-1, args.repeats):
                for arm in order(index, repeat):
                    sample, payload = measure(case, prefix, operands, positions, arm, consume)
                    if repeat == -1:
                        unpack(payload, first, arm)
                        evidence[arm] = payload
                    elif payload != evidence[arm]:
                        raise ArithmeticError(f"{case} {arm}: outputs or decisions changed on pair {repeat}")
                    samples.append(dict(repeat=repeat, **sample))
            emit(dict(**case, samples=samples,
                      payload_b64={arm: b64encode(data).decode() for arm, data in evidence.items()}))


def verify(case, q, k, v, row, index, repeats):
    if any(row[key] != value for key, value in case.items()):
        raise ValueError("incorrect case identity")
    payload = {a: b64decode(row["payload_b64"][a], validate=True) for a in ARMS}
    expected = [(r, a) for r in range(-1, repeats) for a in order(index, r)]
    if [(s["repeat"], s["arm"]) for s in row["samples"]] != expected:
        raise ValueError("incomplete paired timing")
    for s in row["samples"]:
        times = [s[key] for key in ("install_ns", "capture_warm_ns", "walk_ns")]
        if (s["sha256"] != sha256(payload[s["arm"]]).hexdigest()
                or min(times) <= 0 or sum(times) != s["total_ns"]):
            raise ValueError("timing or output digest mismatch")
    first = case["first"]
    outputs = {a: unpack(payload[a], first, a) for a in ARMS}
    trace = outputs["compact"][1]
    pressure = trace[:, :, :6].reshape(64, 12)
    need = trace[:, :, 6:12].reshape(64, 12).astype(int)
    upper = {a: np.empty_like(pressure, dtype=np.float64) for a in ARMS}
    # Use the frozen panel's directed FP64 audit, sharing only the reference
    # across arms. Slice the original capture anew at each causal prefix.
    for g in range(2):
        heads = slice(6*g, 6*g+6)
        keys, values = (decode(x[:, g].copy()) for x in (k, v))
        if not np.any(values[:first]):
            raise ValueError("expected a positive value scale on this panel")
        for i in range(64):
            n = first + i + 1
            ref = SimpleNamespace(q64=decode(q[i, heads]), k64=keys[:n], v64=values[:n])
            bounds = audit(ref)({a: decode(outputs[a][0][i, heads]) for a in ARMS})
            for a in ARMS:
                upper[a][i, heads] = bounds[a]
    if any(not np.all((0 <= b) & (b <= (pressure if a == "compact" else PASS)))
           for a, b in upper.items()):
        raise ArithmeticError(f"{case}: directed audit exceeds certificate or target")
    # One exact integer-dot spot per case and arm. Prefer a dense completion,
    # otherwise the promotion row, otherwise the last row.
    seals = np.flatnonzero((np.arange(first+1, first+65) % 128) == 0)
    i, h = map(int, np.argwhere(need)[0]) if need.any() else (int(seals[0]) if seals.size else 63, 0)
    n, g = first+i+1, h//6
    spot = dict(rows=n, head=h)
    for a in ARMS:
        _, bound = checked_dense(q[i, h:h+1], k[:n, g], v[:n, g], outputs[a][0][i, h:h+1])
        if not 0 <= bound[0] <= (pressure[i, h] if a == "compact" else PASS):
            raise ArithmeticError("exact audit exceeds certificate or target")
        spot[a] = float(bound[0])
    return dict(**case, upper={a: b.tolist() for a, b in upper.items()}, exact_spot=spot,
                pressure=pressure.tolist(), need=need.tolist(), seals=(seals+first+1).tolist(),
                checks=trace[:, :, 20].astype(int).tolist(), selected=trace[:, :, 12:20].astype(int).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--smoke", action="store_true", help="first prompt and layer only")
    parser.add_argument("--repeats", type=int, default=4, choices=range(2, 13, 2))
    parser.add_argument("--audit", type=Path, help="verify an existing JSONL or JSONL.gz on CPU")
    args = parser.parse_args()
    pins = sources()
    if args.audit is None:
        benchmark(args, pins)
        return
    loader = gzip.open if args.audit.suffix == ".gz" else open
    with loader(args.audit, "rb") as receipt:
        header = next(receipt)
        run = json.loads(header)["run"]
        if run["manifest"] != MANIFEST or run["sources"] != pins or run["repeats"] not in range(2, 13, 2):
            raise ValueError("unexpected source, manifest or repetition count")
        emit(dict(run=run, audit="panel_oracle.audit + dense.checked_dense spot"))
        for index, (case, q, k, v) in enumerate(cases(args.capture, run["smoke"])):
            line = next(receipt)
            start = perf_counter_ns()
            result = verify(case, q, k, v, json.loads(line), index, run["repeats"])
            emit(dict(**result, audit_ns=perf_counter_ns()-start, row_sha256=sha256(line).hexdigest()))
        if receipt.read(1):
            raise ValueError("unexpected extra receipt data")


if __name__ == "__main__":
    main()
