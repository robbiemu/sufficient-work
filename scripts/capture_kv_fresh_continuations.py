#!/usr/bin/env python3
"""Capture post-RoPE Q/K and V from fresh greedy Qwen continuations near 32K.

Prepare the pinned context ladder with capture_kv_context_ladder.py. Run

    python scripts/capture_kv_fresh_continuations.py capture --checkpoint CHECKPOINT \
        --prompts LADDER --output RAW --manifest MANIFEST

Use the same paths with the audit stage to check the recorded token prefixes
and NPZ files without Metal or the checkpoint. Keep RAW outside the repository.
The recorded queries consume already sampled tokens on single-token forwards.
At position p, history is k[:p], v[:p], with the local pair at k[p], v[p].
"""

import argparse
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import numpy as np

from kv_trace_provenance import verified_layer
from prepare_kv_decoder_prompts import MODEL_ID, MODEL_REVISION, atomic_write, sha256_file, verify_files, write_json


CONTEXT = 32768
PREFILL_LIMIT = CONTEXT - 32
QUERY_OFFSETS = (0, 1, 3, 7)
CAPTURE_LAYERS = (0, 13, 27)
LAYOUT = {"query_heads": 12, "kv_heads": 2, "dimension": 128}
STRATA = (("original", "pg19"), ("original", "ruler"), ("follow-up", "pg19"), ("follow-up", "ruler"))
LADDER_MANIFEST = Path(__file__).resolve().parents[1] / "artifacts" / "kv_decoder_context_ladder_manifest.json"
SOURCE_FIELDS = ("id", "cohort", "workload", "split", "length", "token_ids_sha256_le_u32")


def source_panel(ladder_path):
    ladder = json.loads(ladder_path.read_text())
    if (ladder["model"], ladder["revision"]) != (MODEL_ID, MODEL_REVISION):
        raise ValueError("Context ladder differs from the pinned Qwen checkpoint")
    panel = []
    for cohort, workload in STRATA:
        row, = (p for p in ladder["prompts"] if (
            p["nominal_context_length"], p["cohort"], p["workload"], p["split"], p["split_index"]
        ) == (CONTEXT, cohort, workload, "evaluation", 1))
        panel.append({field: row[field] for field in SOURCE_FIELDS})
    return panel


def digest(ids):
    return sha256(ids.tobytes()).hexdigest()


def source_ids(root, prompt):
    path = root / prompt["id"] / "token_ids.npy"
    ids = np.load(path, allow_pickle=False)
    if ids.dtype != np.dtype("<u4") or ids.shape != (prompt["length"],):
        raise ValueError(f"Invalid token array in {path}")
    if digest(ids) != prompt["token_ids_sha256_le_u32"]:
        raise ValueError(f"Token array differs from the pinned context ladder in {path}")
    return ids


def bf16_bits(mx, *tensors):
    if any(t.dtype != mx.bfloat16 for t in tensors):
        raise TypeError("Expected BF16 attention inputs")
    bits = tuple(mx.contiguous(t.view(mx.uint16)) for t in tensors)
    mx.eval(*bits)
    return tuple(np.asarray(t, dtype="<u2") for t in bits)


def greedy(mx, model, ids):
    from capture_kv_decoder_traces import LAYERS
    from diagnose_kv_generated_anchor_tokens import logits

    current = mx.array(ids, dtype=mx.int32)
    cos, sin = model.rotary_factors(len(ids) + QUERY_OFFSETS[-1] + 1)
    cache = [None] * LAYERS
    generated = []
    queries = {layer: [] for layer in CAPTURE_LAYERS}
    terminal = None
    for offset in range(-1, QUERY_OFFSETS[-1] + 1):
        # The prefill samples token zero. Each later forward consumes the
        # preceding argmax at its absolute position and may sample the next.
        rotary = slice(None, len(ids)) if offset == -1 else slice(len(ids) + offset, len(ids) + offset + 1)
        x = model.weights["model.embed_tokens.weight"][current]
        for layer in range(LAYERS):
            prefix = f"model.layers.{layer}."
            q, k, v = model.attention_inputs(x, prefix, cos[rotary], sin[rotary])
            if offset >= 0:
                old_k, old_v = cache[layer]
                k = mx.concatenate((old_k, k), axis=2)
                v = mx.concatenate((old_v, v), axis=2)
            x = model.next_hidden(x, prefix, q, k, v)
            mx.eval(x, k, v)
            cache[layer] = k, v
            if offset in QUERY_OFFSETS and layer in queries:
                bits, = bf16_bits(mx, q[0, :, 0, :])
                queries[layer].append(bits)
        if offset == QUERY_OFFSETS[-1]:
            break
        word = int(mx.argmax(logits(model, x), axis=-1).item())
        if word == model.config["eos_token_id"]:
            terminal = word
            break
        generated.append(word)
        current = mx.array([word], dtype=mx.int32)

    shapes = LAYOUT["query_heads"], LAYOUT["dimension"]
    traces = {}
    for layer, qs in queries.items():
        k, v = (t[0].transpose(1, 0, 2) for t in cache[layer])
        k, v = bf16_bits(mx, k, v)
        q = np.stack(qs) if qs else np.empty((0, *shapes), dtype="<u2")
        traces[layer] = q, k, v
    return generated, terminal, traces


def query_rows(tokens, prefill):
    return [
        {
            "generated_token_offset": offset,
            "position": prefill + offset,
            "token_id": int(tokens[prefill + offset]),
            "prefix_sha256_le_u32_through_local_token": digest(tokens[:prefill + offset + 1]),
        }
        for offset in QUERY_OFFSETS if prefill + offset < len(tokens)
    ]


def layer_hashes(paths):
    return sha256(b"".join(bytes.fromhex(paths[name]) for name in sorted(paths))).hexdigest()


def capture_prompt(mx, model, output, prompt, source):
    start = time.perf_counter()
    mx.reset_peak_memory()
    prefill = source[:PREFILL_LIMIT]
    generated, terminal, traces = greedy(mx, model, prefill)
    tokens = np.concatenate((prefill, np.asarray(generated, dtype="<u4")))
    rows = query_rows(tokens, len(prefill))
    positions = np.asarray([r["position"] for r in rows], dtype="<i8")
    directory = output / prompt["id"]
    token_path = directory / "token_ids.npy"
    atomic_write(token_path, lambda stream: np.save(stream, tokens, allow_pickle=False))
    paths = {}
    for layer, (q, k, v) in traces.items():
        path = directory / f"layer_{layer:02d}.npz"
        atomic_write(path, lambda stream: np.savez(stream, q=q, k=k, v=v, query_positions=positions))
        paths[path.name] = sha256_file(path)
    row = {
        **{field: prompt[field] for field in ("id", "cohort", "workload", "split")},
        "source_length": prompt["length"],
        "source_token_ids_sha256_le_u32": prompt["token_ids_sha256_le_u32"],
        "length": len(tokens),
        "prefill_length": len(prefill),
        "prefill_sha256_le_u32": digest(prefill),
        "generated_ids": generated,
        "terminal_token_id": terminal,
        "query_positions": positions.tolist(),
        "queries": rows,
        "token_file_sha256": sha256_file(token_path),
        "layer_file_sha256": paths,
        "layers_sha256": layer_hashes(paths),
        "elapsed_seconds": time.perf_counter() - start,
        "mlx_peak_active_bytes": mx.get_peak_memory(),
    }
    print(f"{prompt['id']}: {len(rows)} query positions, {row['elapsed_seconds']:.1f}s", flush=True)
    mx.clear_cache()
    return row


def audit(manifest, fixed, panel, prompts, output):
    if any(manifest[key] != value for key, value in fixed.items()):
        raise ValueError("Capture manifest differs from the frozen continuation protocol")
    expected_files = {f"layer_{layer:02d}.npz" for layer in CAPTURE_LAYERS}
    if len(manifest["prompts"]) != len(panel):
        raise ValueError("Capture manifest does not contain every frozen stratum")
    for prompt, row in zip(panel, manifest["prompts"]):
        recorded_source = {
            **{field: row[field] for field in ("id", "cohort", "workload", "split")},
            "length": row["source_length"],
            "token_ids_sha256_le_u32": row["source_token_ids_sha256_le_u32"],
        }
        if prompt != recorded_source:
            raise ValueError("Capture manifest records a different source prompt")
        prefill = source_ids(prompts, prompt)[:PREFILL_LIMIT]
        generated = row["generated_ids"]
        terminal = row["terminal_token_id"]
        complete = len(generated) == QUERY_OFFSETS[-1] + 1 and terminal is None
        censored = len(generated) <= QUERY_OFFSETS[-1] and terminal == manifest["eos_token_id"]
        if not (complete or censored) or any(
            not 0 <= t < manifest["vocab_size"] or t == manifest["eos_token_id"] for t in generated
        ):
            raise ValueError(f"Invalid greedy token sequence for {prompt['id']}")
        expected = np.concatenate((prefill, np.asarray(generated, dtype="<u4")))
        directory = output / row["id"]
        token_path = directory / "token_ids.npy"
        verify_files(directory, {token_path.name: row["token_file_sha256"]})
        tokens = np.load(token_path, allow_pickle=False)
        if tokens.dtype != np.dtype("<u4") or not np.array_equal(tokens, expected):
            raise ValueError(f"Captured token stream differs from its sources in {directory}")
        rows = query_rows(tokens, len(prefill))
        positions = [r["position"] for r in rows]
        provenance = {
            "length": len(tokens),
            "prefill_length": len(prefill),
            "prefill_sha256_le_u32": digest(prefill),
            "queries": rows,
            "query_positions": positions,
        }
        if any(row[key] != value for key, value in provenance.items()):
            raise ValueError(f"Query or token-prefix provenance mismatch in {directory}")
        paths = row["layer_file_sha256"]
        if set(paths) != expected_files or layer_hashes(paths) != row["layers_sha256"]:
            raise ValueError(f"Incorrect layer list in {directory}")
        for name in expected_files:
            with verified_layer(directory / name, paths) as layer:
                expected_shape = {
                    "q": (len(rows), LAYOUT["query_heads"], LAYOUT["dimension"]),
                    "k": (len(tokens), LAYOUT["kv_heads"], LAYOUT["dimension"]),
                    "v": (len(tokens), LAYOUT["kv_heads"], LAYOUT["dimension"]),
                }
                if layer["query_positions"].dtype != np.dtype("<i8") or not np.array_equal(
                    layer["query_positions"], positions
                ):
                    raise ValueError(f"Incorrect positions in {directory / name}")
                for key, shape in expected_shape.items():
                    bits = layer[key]
                    if (bits.dtype != np.dtype("<u2") or bits.shape != shape
                            or np.any((bits & 0x7F80) == 0x7F80)):
                        raise ValueError(f"Invalid BF16 {key} in {directory / name}")
    print("Verified token prefixes and every captured layer file", flush=True)


def capture(args, fixed, panel):
    import mlx.core as mx

    from capture_kv_decoder_traces import CHECKPOINT_SHA256, DIM, KV_HEADS, Q_HEADS, QwenAttentionInputs
    from diagnose_kv_generated_anchor_tokens import inference

    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    if not mx.is_available(mx.gpu):
        raise RuntimeError("The fresh capture requires MLX Metal")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    if (model.config["max_position_embeddings"] != CONTEXT or not model.config["tie_word_embeddings"]
            or LAYOUT != {"query_heads": Q_HEADS, "kv_heads": KV_HEADS, "dimension": DIM}):
        raise ValueError("Checkpoint configuration differs from the frozen capture")
    sources = [source_ids(args.prompts, prompt) for prompt in panel]
    fixture = sources[0][:29]
    generated, terminal, _ = greedy(mx, model, fixture)
    observed = generated + ([terminal] if terminal is not None else [])
    if observed != inference(model, fixture, len(observed), use_cache=False):
        raise ArithmeticError("Cached and whole-prefix greedy generation disagree on the short fixture")

    return {
        **fixed,
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "backend": "MLX Metal, fused causal attention, unquantized BF16",
        "device": mx.device_info()["device_name"],
        "macos": platform.mac_ver()[0],
        "python": platform.python_version(),
        "mlx": importlib.metadata.version("mlx"),
        "numpy": np.__version__,
        "eos_token_id": model.config["eos_token_id"],
        "vocab_size": model.config["vocab_size"],
        "short_uncached_check": {"prompt_length": len(fixture), "argmax_ids": observed},
        "prompts": [capture_prompt(mx, model, args.output, p, s) for p, s in zip(panel, sources)],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("capture", "audit"))
    parser.add_argument("--checkpoint", type=Path)
    parser.add_argument("--ladder-manifest", type=Path, default=LADDER_MANIFEST)
    parser.add_argument("--prompts", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    args = parser.parse_args()
    if args.stage == "capture" and args.checkpoint is None:
        parser.error("capture requires --checkpoint")
    paths = (
        Path(__file__), Path(__file__).with_name("capture_kv_decoder_traces.py"),
        Path(__file__).with_name("diagnose_kv_generated_anchor_tokens.py"),
    )
    fixed = {
        "model": MODEL_ID,
        "revision": MODEL_REVISION,
        "ladder_manifest_sha256": sha256_file(args.ladder_manifest),
        "script_sha256": {path.name: sha256_file(path) for path in paths},
        "panel_selection": "second pinned 32K ladder evaluation prompt in each origin and workload stratum",
        "nominal_context_length": CONTEXT,
        "prefill_token_limit": PREFILL_LIMIT,
        "generated_query_offsets": list(QUERY_OFFSETS),
        "layers": list(CAPTURE_LAYERS),
        "layout": LAYOUT,
        "dtype": "little-endian uint16 bit patterns of unquantized BF16",
        "generation": "greedy argmax from tied Qwen embedding head, stop before consuming EOS",
    }
    panel = source_panel(args.ladder_manifest)
    if args.stage == "capture":
        manifest = capture(args, fixed, panel)
        audit(manifest, fixed, panel, args.prompts, args.output)
        write_json(args.manifest, manifest)
    else:
        audit(json.loads(args.manifest.read_text()), fixed, panel, args.prompts, args.output)


if __name__ == "__main__":
    main()
