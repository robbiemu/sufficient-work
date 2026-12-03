#!/usr/bin/env python3
"""Checkpoint wide-head Metal timings, then audit strict decisions on CPU."""

import argparse
from decimal import Decimal
from hashlib import file_digest, sha256
import json
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter_ns

import numpy as np
import torch
from torch.nn.functional import linear


sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "scripts"))
from audit_tc_t2_cutoff import audit as directed_audit  # noqa: E402
from replay_tc_t2_signed_labels import full_scores, mask_labels  # noqa: E402


DOMAINS = ("code", "prose")
MODES = ("fp32", "bf16_operands_f32", "fp32_output_bf16", "bf16_native", "fp16_native")
REVISION = "060db6499f32faf8b98477b0a26969ef7d8b9987"
QUERIES = 4


def digest(path):
    with path.open("rb") as file:
        return file_digest(file, "sha256").hexdigest()


def write_json(path, value):
    with path.open("x") as file:
        json.dump(value, file, indent=2, allow_nan=False)
        file.write("\n")


def capture(args, domain):
    name = f"head_public_{domain}.npz"
    path = args.capture / name
    expected = json.loads(args.capture_manifest.read_text())["files"][name]["sha256"]
    if digest(path) != expected:
        raise ValueError(f"captured head digest mismatch for {domain}")
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["manifest"]))
        if meta["revision"] != REVISION or meta["domain"] != domain or meta["capture_device"] != "cpu":
            raise ValueError("unexpected pinned corpus or model provenance")
        w = data["W"]
        b = data["b"] if "b" in data else None
        x, y = data["candidate_h"], data["candidate_labels"]
        v, vy = data["validation_h"][:QUERIES], data["validation_labels"][:QUERIES]
        tune, ty = data["tune_h"], data["tune_labels"]
    if (x.shape != (1152, 896) or w.shape != (151936, 896) or len(v) != QUERIES or len(tune) != 144
            or any(z.dtype != np.float32 or not np.isfinite(z).all() for z in (w, x, v, tune))):
        raise ValueError("the capture differs from the fixed wide-head case")
    return expected, (w, b, x, y, v, vy, tune, ty)


def elapsed(start):
    return (perf_counter_ns() - start) / 1e6


def make_reference(w, b, v, vy):
    w64 = torch.from_numpy(w).double()
    b64 = torch.from_numpy(b).double() if b is not None else None
    v64, vy = torch.from_numpy(v).double(), torch.from_numpy(vy).long()
    validation = linear(v64, w64, b64).softmax(1)
    return w64, b64, v64, vy, validation


def grouped_cpu(rows, labels, reference, chunk):
    w64, b64, v64, vy, validation = reference
    result = []
    for start in range(0, len(rows), chunk):
        x = torch.from_numpy(rows[start:start+chunk]).double()
        y = torch.from_numpy(labels[start:start+chunk]).long()
        result.append(full_scores(x, w64, b64, y, validation, vy, v64))
    return torch.cat(result)


def gpu_methods(mx, w, b, x, y, v64, validation, vy, tau, chunk):
    q_pos, q_tail = mask_labels(validation, vy)
    features = torch.from_numpy(x).double() @ v64.T + int(b is not None)
    base_w, rows, labels, val_labels, val, positive, tail, features, cutoff = (mx.array(a) for a in (
        w, x, y.astype(np.int32), vy.numpy().astype(np.int32), validation.float().numpy(),
        q_pos.float().numpy(), q_tail.float().numpy(), features.float().numpy(), tau.astype(np.float32),
    ))
    bias = mx.array(b) if b is not None else None
    vocabulary = mx.arange(len(w), dtype=mx.int32)
    matrix = {"fp32": base_w.T, "bf16_operands_f32": base_w.astype(mx.bfloat16).astype(mx.float32).T,
              "bf16_native": base_w.astype(mx.bfloat16).T, "fp16_native": base_w.astype(mx.float16).T}
    matrix["fp32_output_bf16"] = matrix["fp32"]
    mx.eval(*matrix.values(), rows, labels, val_labels, val, positive, tail, features, cutoff, vocabulary)

    def score(mode):
        blocks = []
        for start in range(0, len(rows), chunk):
            block = rows[start:start+chunk]
            yb = labels[start:start+chunk]
            if mode in ("bf16_operands_f32", "bf16_native"):
                block = block.astype(mx.bfloat16)
            elif mode == "fp16_native":
                block = block.astype(mx.float16)
            logits = block.astype(matrix[mode].dtype) @ matrix[mode]
            if mode == "fp32_output_bf16":
                logits = logits.astype(mx.bfloat16)
            logits = logits.astype(mx.float32)
            if bias is not None:
                logits = logits + bias
            p = mx.softmax(logits, axis=1, precise=True)
            same = yb[:, None] == val_labels[None, :]
            py = p[mx.arange(len(yb), dtype=mx.int32), yb]
            small_tail = p.sum(axis=1) - py
            direct_tail = mx.where(yb[:, None] == vocabulary[None, :], 0.0, p).sum(axis=1)
            p_tail = mx.where((py > .5) & same.any(axis=1), direct_tail, small_tail)
            label = mx.where(same, p_tail[:, None], -p[:, val_labels]) * tail[None, :]
            correction = mx.where(same, 0.0, val[:, yb].T)
            result = features[start:start+chunk] * ((p @ positive.T) + label - correction)
            mx.eval(result)
            blocks.append(result)
        scores = mx.concatenate(blocks, axis=0)
        accepted = scores[None, :, :] > cutoff[:, None, :]
        mx.eval(scores, accepted)
        mx.synchronize()
        return scores, accepted

    return score


def measure(args):
    import mlx.core as mx

    mx.set_default_device(mx.gpu)
    if not mx.is_available(mx.gpu):
        raise RuntimeError("Metal GPU unavailable")
    for domain in DOMAINS:
        source_sha, values = capture(args, domain)
        w, b, x, y, v, vy, tune, ty = values
        start = perf_counter_ns()
        reference = make_reference(w, b, v, vy)
        tune_scores = grouped_cpu(tune, ty, reference, args.cpu_chunk)
        tau = np.stack((np.zeros(QUERIES, dtype=np.float32),
                        torch.quantile(tune_scores, .90, dim=0).float().numpy()))
        freeze = dict(domain=domain, capture_sha256=source_sha, queries=QUERIES, offset=0,
                      cutoffs={name: row.tolist() for name, row in zip(("zero", "q90"), tau)},
                      cutoff_words_sha256=sha256(tau.astype("<f4", copy=False).tobytes()).hexdigest(),
                      reference_and_tune_ms=elapsed(start))
        write_json(args.output / f"{domain}-frozen.json", freeze)
        _, _, v64, vy, validation = reference
        start = perf_counter_ns()
        score = gpu_methods(mx, w, b, x, y, v64, validation, vy, tau, args.chunk)
        preparation = elapsed(start)
        del reference

        for _ in range(args.warmup):
            warm = {name: tuple(np.array(value) for value in score(name)) for name in MODES}
        raw = {name: [] for name in MODES}
        for trial in range(args.repeats):
            order = MODES[trial % len(MODES):] + MODES[:trial % len(MODES)]
            for name in order:
                begin = perf_counter_ns()
                result = score(name)
                raw[name].append(elapsed(begin))
                for gpu, expected in zip(result, warm[name]):
                    if not np.array_equal(np.array(gpu), expected):
                        raise ArithmeticError(f"nondeterministic output in {domain}/{name}")
        compact = args.output / f"{domain}-operator.npz"
        with compact.open("xb") as file:
            np.savez_compressed(file, cutoffs=tau,
                                **{f"score_{method}": warm[method][0] for method in MODES},
                                **{f"flag_{method}": warm[method][1] for method in MODES})
        write_json(args.output / f"{domain}-timing.json", dict(
            domain=domain, operator_sha256=digest(compact), operator_ms=raw, gpu_setup_ms=preparation,
            device=mx.device_info(), mlx=mx.__version__, numpy=np.__version__, torch=torch.__version__,
            macos=platform.mac_ver()[0], python=platform.python_version(), argv=sys.argv,
            classes=len(w), rows=len(x), chunk=args.chunk, warmup=args.warmup, repeats=args.repeats,
        ))
        print(f"{domain} timing and decision snapshots saved", flush=True)


def audit(args):
    for domain in DOMAINS:
        source_sha, values = capture(args, domain)
        w, b, x, y, v, vy, _, _ = values
        freeze = json.loads((args.output / f"{domain}-frozen.json").read_text())
        timing = json.loads((args.output / f"{domain}-timing.json").read_text())
        compact = args.output / f"{domain}-operator.npz"
        if freeze["capture_sha256"] != source_sha or timing["operator_sha256"] != digest(compact):
            raise ValueError("capture or decision snapshot hash changed")
        with np.load(compact, allow_pickle=False) as data:
            threshold = data["cutoffs"].astype(np.float64)
            gpu = {name: (data[f"score_{name}"], data[f"flag_{name}"]) for name in MODES}
        if not np.array_equal(threshold, np.array(list(freeze["cutoffs"].values()))):
            raise ValueError("frozen cutoff words differ from the recorded snapshot")

        start = perf_counter_ns()
        reference = make_reference(w, b, v, vy)
        truth = grouped_cpu(x, y, reference, args.cpu_chunk).numpy()
        reference_ms = elapsed(start)
        expected = truth[None, :, :] > threshold[:, None, :]
        disagreements = []
        report = {}
        for name, (score, flags) in gpu.items():
            if not np.array_equal(flags, score[None, :, :] > threshold[:, None, :]):
                raise ArithmeticError(f"saved {name} flags do not match its scores")
            for cutoff, row, query in np.argwhere(flags != expected):
                disagreements.append(dict(method=name, cutoff=int(cutoff), row=int(row), query=int(query),
                                          score=float(score[row, query]), cpu=float(truth[row, query]),
                                          gpu_accept=bool(flags[cutoff, row, query])))
            report[name] = dict(disagreements=[int(n) for n in (flags != expected).sum(axis=(1, 2))],
                                largest_absolute_error=float(np.max(abs(score-truth))),
                                p50_ms=median(timing["operator_ms"][name]))

        # First cover the native BF16 errors, then the closest remaining boundary cases.
        ranked = sorted(disagreements, key=lambda row: (row["method"] != "bf16_native",
                        abs(row["cpu"]-threshold[row["cutoff"], row["query"]])))
        witnesses = list(dict.fromkeys((r["cutoff"], r["row"], r["query"]) for r in ranked))
        write_json(args.output / f"{domain}-cpu-comparison.json", dict(
            names=("zero", "q90"), cpu_reference_ms=reference_ms, methods=report, disagreements=disagreements,
            distinct_disagreement_pairs=len(witnesses), directed_limit=args.witnesses,
        ))
        del reference
        with (args.output / f"{domain}-directed.jsonl").open("x") as stream:
            for cutoff, row, query in witnesses[:args.witnesses]:
                result = directed_audit(w, b, x[row], v[query], int(y[row]), int(vy[query]),
                                        Decimal.from_float(float(threshold[cutoff, query])))
                stream.write(json.dumps(dict(cutoff=cutoff, row=row, query=query, **result)) + "\n")
                stream.flush()
                print(f"{domain} directed row={row} query={query} cutoff={cutoff} {result['decision']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("measure", "audit"))
    for name in ("capture", "capture-manifest", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--chunk", type=int, default=256)
    parser.add_argument("--cpu-chunk", type=int, default=64)
    parser.add_argument("--cpu-threads", type=int, default=4)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--witnesses", type=int, default=6)
    args = parser.parse_args()
    if min(args.chunk, args.cpu_chunk, args.cpu_threads, args.warmup, args.repeats) < 1 or args.witnesses < 0:
        parser.error("use positive timing and chunk sizes and a nonnegative witness count")
    torch.set_num_threads(args.cpu_threads)
    with torch.inference_mode():
        (measure if args.phase == "measure" else audit)(args)


if __name__ == "__main__":
    main()
