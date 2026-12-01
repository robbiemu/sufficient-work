#!/usr/bin/env python3
"""Measure native lattice pack, random access, and a fused six-head V reduction on pinned rows."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from multiprocessing import get_context
import os
from pathlib import Path
import platform
import resource
from statistics import median
import sys
from time import perf_counter_ns, process_time_ns

import numpy as np

from kv_lattice_native import NativeLatticeCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer


SOURCES = ("kv_decoder_lattice_finite_sample_16k.json", "kv_decoder_selective_lattice_audit_16k.json",
           "kv_decoder_lattice_checkpoint_benchmark_16k.json")


def digest(data):
    return sha256(data).hexdigest()


def f64(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def sample_specs(artifacts):
    read = lambda name: json.loads((artifacts / name).read_bytes())
    specs = []
    for r in read(SOURCES[0])["groups"]:
        specs.append({"source": "finite", "cohort": r["cohort"], "workload": r["workload"],
                      "prompt": r["prompt"], "layer": r["layer"], "group": r["group"], "rows": r["position"],
                      "source_layer_sha256": r["source_layer_sha256"], "expected_payload": r["value_payload_sha256"],
                      "python_pack_cpu_s": r["cpu_seconds"]["encode_rows"],
                      "python_decode_cpu_s": r["cpu_seconds"]["decode_rows"]})
    for r in read(SOURCES[1])["full_pilot_checks"]:
        cohort, prompt, layer, group = r["stream"].split("__")
        specs.append({"source": "selective", "cohort": cohort, "prompt": prompt, "layer": int(layer),
                      "group": int(group), "rows": r["rows"], "source_layer_sha256": r["source_sha256"],
                      "expected_payload": r["packed_sha256"], "expected_decoded": r["decoded_sha256"]})
    for r in read(SOURCES[2])["streams"]:
        specs.append({"source": "checkpoint", "cohort": r["cohort"], "workload": r["workload"],
                      "prompt": r["prompt"], "layer": r["layer"], "group": r["group"],
                      "source_layer_sha256": r["source_sha256"], "sample_rows": r["rows"],
                      "expected_sample_payload": r["pack_sha256"], "expected_sample_decoded": r["decode_sha256"],
                      "python_direct_sample_cpu_s": r["cpu_seconds"]["direct_decode"]})
    if len(specs) != 12:
        raise ArithmeticError("incorrect benchmark panel")
    return specs


def stream(spec, args):
    root = {"original": args.original, "follow-up": args.follow_up}[spec["cohort"]]
    pinned = cohort_manifest(args.artifacts, spec["cohort"])
    folder = root / spec["prompt"]
    meta = json.loads((folder / "prompt.json").read_bytes())
    if (meta["id"] != spec["prompt"] or meta["split"] != "evaluation"
            or spec.get("workload", meta["workload"]) != meta["workload"]):
        raise ValueError("benchmark prompt mismatch")
    hashes = prompt_layer_hashes(folder, meta, pinned)
    filename = f'layer_{spec["layer"]:02}.npz'
    if hashes[filename] != spec["source_layer_sha256"]:
        raise ValueError("archive and trace do not identify the same layer")
    with verified_layer(folder / filename, hashes) as layer:
        slots = layer["query_positions"].tolist()
        if slots != meta["query_positions"]:
            raise ValueError("trace positions differ")
        n = spec.get("rows", slots[0])
        if n not in slots:
            raise ValueError("benchmark has no corresponding local query")
        head = spec["group"]
        src, key, q = (layer[name] for name in ("v", "k", "q"))
        if (src.shape != (meta["length"], 2, 128) or key.shape != src.shape or q.shape != (4, 12, 128)
                or any(x.dtype != np.uint16 for x in (src, key, q))):
            raise ValueError("unexpected BF16 K/V/Q shape")
        words = np.ascontiguousarray(src[:n, head])
        local = f64(src[n, head])
        query = f64(q[slots.index(n), 6 * head:6 * (head + 1)])
        logits = f64(key[:n + 1, head]) @ query.T / np.sqrt(128.)
    weights = np.exp(logits - logits.max(axis=0))
    weights /= weights.sum(axis=0)
    return words, local, np.ascontiguousarray(weights), meta["workload"]


def timed(call):
    wall, cpu = perf_counter_ns(), process_time_ns()
    value = call()
    return value, {"cpu_s": (process_time_ns() - cpu) * 1e-9, "wall_s": (perf_counter_ns() - wall) * 1e-9}


def summary(trials):
    return {key: {"median": median(trial[key] for trial in trials),
                  "min": min(trial[key] for trial in trials), "max": max(trial[key] for trial in trials)}
            for key in trials[0]}


def trace_check(spec, packed, decoded):
    n = len(packed)
    phash, dhash = digest(packed.tobytes()), digest(decoded.astype("<f8", copy=False).tobytes())
    if spec.get("expected_payload", phash) != phash or spec.get("expected_decoded", dhash) != dhash:
        raise ArithmeticError("full independent archive does not match native data")
    if spec["source"] == "checkpoint":
        count = spec["sample_rows"]
        indices = np.arange(count) * n // count
        if (digest(packed[indices].tobytes()) != spec["expected_sample_payload"]
                or digest(decoded[indices].astype("<f8").tobytes()) != spec["expected_sample_decoded"]):
            raise ArithmeticError("published Python checkpoint sample does not match native rows")
    return phash, dhash


def windows(codec, packed, decoded, length, seed, repeats):
    rng = np.random.default_rng(seed)
    # Uniform random single rows; for full records pick aligned, sealed 128s.
    starts = (rng.integers(0, len(packed), size=256) if length == 1 else
              128 * rng.integers(0, len(packed) // 128, size=32))
    out = np.empty((length, 128), dtype=np.float64)
    views = [packed[i:i + length] for i in starts]
    for i, view in zip(starts, views, strict=True):
        codec.decode_into(view, out)
        if not np.array_equal(out, decoded[i:i + length]):
            raise ArithmeticError("independent window differs from full decoding")

    def run():
        for view in views:
            codec.decode_into(view, out)
    trials = [timed(run)[1] for _ in range(repeats)]
    return {"calls_per_trial": len(views), "rows_per_call": length, "timing": summary(trials),
            "wall_us_per_call": 1e6 * median(row["wall_s"] for row in trials) / len(views),
            "cpu_us_per_call": 1e6 * median(row["cpu_s"] for row in trials) / len(views)}


def benchmark(codec, spec, args, compact):
    words, local, weight, workload = stream(spec, args)
    weights = weight[:-1]
    packed, wide = codec.pack_with_stats(words)
    decoded = codec.decode(packed)
    phash, dhash = trace_check(spec, packed, decoded)
    out = {k: v for k, v in spec.items() if not k.startswith("expected")}
    out.update(workload=workload, rows=len(words), payload_sha256=phash, decoded_sha256=dhash,
               wide_integer_rows=wide, payload_bytes=packed.nbytes, source_bf16_bytes=words.nbytes,
               decoded_matrix_bytes=decoded.nbytes)
    tmp = np.empty_like(decoded)
    operations = {"pack": lambda: codec.pack(words), "decode_to_reused_buffer": lambda: codec.decode_into(packed, tmp)}
    if not compact:
        bf16 = codec.weighted("bf16", words, weights)
        fused = codec.weighted("lattice", packed, weights)
        represented = codec.weighted("decoded", decoded, weights)
        if not np.array_equal(represented, fused):
            raise ArithmeticError("fusing the lattice decoder changed a six-head output word")
        original = f64(words)
        # Native dense and decoded input share the accumulation loop and row order.
        if not np.array_equal(codec.weighted("decoded", original, weights), bf16):
            raise ArithmeticError("native BF16 expansion changed a dense six-head output word")
        local_term = weight[-1, :, None] * local
        independent = weights.T @ original + local_term
        maximum = np.linalg.norm(np.vstack((original, local)), axis=1).max()
        if not maximum:
            raise ArithmeticError("unexpected zero reference history")
        compare = float(np.linalg.norm((bf16 + local_term) - independent, axis=1).max() / maximum)
        if compare >= 1e-12:
            raise ArithmeticError("dense kernel and independent NumPy disagree")
        out.update(weights_sha256=digest(weight.astype("<f8", copy=False).tobytes()),
                   dense_output_sha256=digest((bf16 + local_term).astype("<f8").tobytes()),
                   lattice_output_sha256=digest((fused + local_term).astype("<f8").tobytes()),
                   normalized_dense_vs_numpy_max=compare,
                   normalized_lattice_vs_dense_per_head=(
                        np.linalg.norm((fused + local_term) - (bf16 + local_term), axis=1) / maximum).tolist())
        operations.update(weighted_lattice=lambda: codec.weighted("lattice", packed, weights),
                          weighted_bf16=lambda: codec.weighted("bf16", words, weights),
                          weighted_decoded=lambda: codec.weighted("decoded", decoded, weights))
    trials = defaultdict(list)
    names = list(operations)
    # All stages have executed once for validation. Rotate their measurement
    # order each repeat. Each elapsed time includes the Python-to-C call.
    for rep in range(args.repeats):
        for name in names[rep % len(names):] + names[:rep % len(names)]:
            _, timing = timed(operations[name])
            trials[name].append(timing)
    out["timing"] = {name: summary(times) for name, times in trials.items()}
    if not compact:
        out["random_windows"] = {str(length): windows(codec, packed, decoded, length, 4579 + length, args.repeats)
                                 for length in (1, 128)}
    return out


def fresh_variant(job):
    library, args, compact = job
    multiplier = 1 if sys.platform == "darwin" else 1024
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    codec, setup = timed(lambda: NativeLatticeCodec(library))
    after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    specs = sample_specs(args.artifacts)
    streams = [benchmark(codec, s, args, compact) for s in specs if not compact or s["source"] == "finite"]
    return {"stride": codec.stride, "compiler": codec.compiler, "gmp": codec.gmp, "index_setup": setup,
            "table_vector_capacity_bytes": codec.table_bytes, "peak_rss_before_bytes": before * multiplier,
            "peak_rss_after_bytes": after * multiplier, "streams": streams}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("original", type=Path)
    ap.add_argument("follow_up", type=Path)
    ap.add_argument("library", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--variant", type=Path, action="append", default=[],
                    help="Compile with another KV79_CHECKPOINT_STRIDE for matched finite-panel comparisons.")
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--repeats", type=int, default=5)
    args = ap.parse_args()
    if args.repeats < 1:
        ap.error("repeats must be positive")
    env = {k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    if any(v != "1" for v in env.values()):
        ap.error("set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and VECLIB_MAXIMUM_THREADS to 1 for timing")
    results = []
    for path, compact in [(args.library, False), *((p, True) for p in args.variant)]:
        # Isolate the warm lookup tables for each stride; process reuse would
        # overstate footprint and keep multiple native indexes resident together.
        with get_context("spawn").Pool(1) as worker:
            result = worker.apply(fresh_variant, ((path, args, compact),))
        results.append(result)
        print(f'Finished stride {result["stride"]} on {len(result["streams"])} streams', flush=True)
    report = {"platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
              "numpy": np.__version__, "single_thread_environment": env, "repeats": args.repeats,
              "primary": results[0], "alternative_strides": results[1:],
              "input_sha256": {n: digest((args.artifacts / n).read_bytes()) for n in SOURCES},
              "protocol": ("Cold setup in a fresh process per stride. Warm prepared index and inputs. "
                           "Each trial records both process CPU and monotonic wall seconds. Pack allocates "
                           "its 79-byte result; pure decode writes a reusable float64 output. Six frozen "
                           "weights per historical row come from all BF16 keys including the local one. "
                           "Both native V reductions use the same multiply/add loop. Key reads, softmax, "
                           "the local contribution and certification are outside the staged kernel. "
                           "Random windows are independent C calls with Python validation and reusable "
                           "output, gathered in a seeded order. Buffer capacities and RSS are separate.")}
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
