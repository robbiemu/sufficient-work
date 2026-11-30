#!/usr/bin/env python3
"""Capture full causal Qwen2.5 BF16 attention inputs for the frozen 16K prompts.

Prepare the prompt directory with prepare_kv_decoder_prompts.py. Download
config.json, model.safetensors, tokenizer.json, and tokenizer_config.json
from Qwen/Qwen2.5-1.5B-Instruct at the pinned MODEL_REVISION. Then run

    python scripts/capture_kv_decoder_traces.py --checkpoint CHECKPOINT \
        --output TRACES --split evaluation

Apple Silicon, MLX 0.32.5 and NumPy 2.5.5 were used. Each layer file stores
post-RoPE q[4,12,128], post-RoPE k[T,2,128], and v[T,2,128] as little-endian
uint16 bit patterns of BF16. Positions and layer indices are zero-based.
For a query at p, history is k[:p], v[:p] and its local pair is k[p], v[p].
"""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import mlx.core as mx
import numpy as np

from prepare_kv_decoder_prompts import (
    MODEL_ID, MODEL_REVISION, NOMINAL_LENGTH, QUERIES, TOKENIZER_SHA256, atomic_write, sha256_file,
    verify_files, write_json,
)


CHECKPOINT_SHA256 = {
    **TOKENIZER_SHA256,
    "config.json": "98d2ff8cc47488d08a2b0b3acf4eb99ef210779b42bd48605f6b8e36acdbf670",
    "model.safetensors": "dd924a11b4c220f385b51ffa522daea7c9f3d850e31b162bb5661df483c6d3ee",
}
LAYERS = 28
Q_HEADS = 12
KV_HEADS = 2
DIM = 128
SCALE = DIM ** -0.5


class QwenAttentionInputs:
    def __init__(self, checkpoint):
        config = json.loads((checkpoint / "config.json").read_text())
        expected = {
            "model_type": "qwen2",
            "num_hidden_layers": LAYERS,
            "num_attention_heads": Q_HEADS,
            "num_key_value_heads": KV_HEADS,
            "hidden_size": Q_HEADS * DIM,
            "hidden_act": "silu",
            "use_sliding_window": False,
            "attention_dropout": 0.0,
            "torch_dtype": "bfloat16",
        }
        if any(config.get(key) != value for key, value in expected.items()):
            raise ValueError("Unexpected pinned Qwen checkpoint configuration")
        self.config = config
        self.weights = mx.load(str(checkpoint / "model.safetensors"))
        if any(tensor.dtype != mx.bfloat16 for tensor in self.weights.values()):
            raise TypeError("Every original checkpoint tensor must be BF16")
        dims = np.arange(0, DIM, 2, dtype=np.float32) / DIM
        self.inv_freq = np.float32(1.0) / np.float32(config["rope_theta"]) ** dims

    def rms_norm(self, x, name):
        wide = x.astype(mx.float32)
        norm = wide * mx.rsqrt(mx.mean(mx.square(wide), axis=-1, keepdims=True) + self.config["rms_norm_eps"])
        return norm.astype(mx.bfloat16) * self.weights[name + ".weight"]

    def projected_heads(self, x, name, heads):
        y = mx.addmm(self.weights[name + ".bias"], x, self.weights[name + ".weight"].T)
        return y.reshape(x.shape[0], heads, DIM).transpose(1, 0, 2)[None]

    def rotary_factors(self, length):
        phase = np.arange(length, dtype=np.float32)[:, None] * self.inv_freq
        phase = np.concatenate((phase, phase), axis=-1)
        return mx.array(np.cos(phase)).astype(mx.bfloat16), mx.array(np.sin(phase)).astype(mx.bfloat16)

    def attention_inputs(self, x, prefix, cos, sin):
        def rotate(projection):
            left, right = mx.split(projection, 2, axis=-1)
            return projection * cos + mx.concatenate((-right, left), axis=-1) * sin

        x = self.rms_norm(x, prefix + "input_layernorm")
        q = rotate(self.projected_heads(x, prefix + "self_attn.q_proj", Q_HEADS))
        k = rotate(self.projected_heads(x, prefix + "self_attn.k_proj", KV_HEADS))
        v = self.projected_heads(x, prefix + "self_attn.v_proj", KV_HEADS)
        return q, k, v

    def next_hidden(self, x, prefix, q, k, v):
        attention = mx.fast.scaled_dot_product_attention(q, k, v, scale=SCALE, mask="causal")
        merged = attention[0].transpose(1, 0, 2).reshape(x.shape)
        x = x + merged @ self.weights[prefix + "self_attn.o_proj.weight"].T
        y = self.rms_norm(x, prefix + "post_attention_layernorm")
        gate = (y @ self.weights[prefix + "mlp.gate_proj.weight"].T).astype(mx.float32)
        activated = (gate * mx.sigmoid(gate)).astype(mx.bfloat16)
        up = y @ self.weights[prefix + "mlp.up_proj.weight"].T
        down = (activated * up) @ self.weights[prefix + "mlp.down_proj.weight"].T
        return x + down

    def layers(self, ids, positions):
        x = self.weights["model.embed_tokens.weight"][mx.array(ids, dtype=mx.int32)]
        cos, sin = self.rotary_factors(len(ids))
        mx.eval(x, cos, sin)
        for layer in range(LAYERS):
            prefix = f"model.layers.{layer}."
            q, k, v = self.attention_inputs(x, prefix, cos, sin)
            captured = (
                q[0, :, positions[0]:positions[-1] + 1].transpose(1, 0, 2),
                k[0].transpose(1, 0, 2),
                v[0].transpose(1, 0, 2),
            )
            # Preserve the exact BF16 representation, including signed zero.
            if any(tensor.dtype != mx.bfloat16 for tensor in captured):
                raise TypeError(f"Layer {layer} produced a non-BF16 attention input")
            bits = tuple(mx.contiguous(tensor.view(mx.uint16)) for tensor in captured)
            if layer < LAYERS - 1:
                x = self.next_hidden(x, prefix, q, k, v)
                mx.eval(x, *bits)
            else:
                mx.eval(*bits)
            yield layer, tuple(np.asarray(tensor, dtype="<u2") for tensor in bits)


def capture_prompt(model, prompt, output):
    directory = output / prompt["id"]
    if json.loads((directory / "prompt.json").read_text()) != prompt:
        raise ValueError(f"{directory} does not match the prepared manifest")
    ids = np.load(directory / "token_ids.npy", allow_pickle=False)
    if ids.dtype != np.dtype("<u4") or ids.shape != (prompt["length"],):
        raise ValueError(f"Unexpected token array in {directory}")
    if hashlib.sha256(ids.tobytes()).hexdigest() != prompt["token_ids_sha256_le_u32"]:
        raise ValueError(f"Token checksum mismatch in {directory}")
    if np.any(ids >= model.config["vocab_size"]):
        raise ValueError(f"Out-of-vocabulary token in {directory}")
    positions = np.asarray(prompt["query_positions"], dtype="<i8")
    if not np.array_equal(positions, np.arange(len(ids) - QUERIES, len(ids))):
        raise ValueError(f"{directory} does not use the final four teacher-forced positions")

    complete_path = directory / "complete.json"
    if complete_path.exists():
        complete = json.loads(complete_path.read_text())
        expected_names = [f"layer_{layer:02d}.npz" for layer in range(LAYERS)]
        if complete["prompt_id"] != prompt["id"] or list(complete["layer_file_sha256"]) != expected_names:
            raise ValueError(f"Invalid completion record for {directory}")
        verify_files(directory, complete["layer_file_sha256"])
        print(f"{prompt['id']}: verified existing complete capture", flush=True)
        return

    started = time.perf_counter()
    mx.reset_peak_memory()
    files = {}
    for layer, (q, k, v) in model.layers(ids, positions):
        if q.shape != (QUERIES, Q_HEADS, DIM) or k.shape != (len(ids), KV_HEADS, DIM) or k.shape != v.shape:
            raise ValueError(f"Unexpected attention input shape in layer {layer}")
        if any(np.any((bits & 0x7F80) == 0x7F80) for bits in (q, k, v)):
            raise FloatingPointError(f"Nonfinite BF16 attention input in layer {layer}")
        path = directory / f"layer_{layer:02d}.npz"
        atomic_write(path, lambda stream: np.savez(stream, q=q, k=k, v=v, query_positions=positions))
        files[path.name] = sha256_file(path)
        if layer in (0, 13, LAYERS - 1):
            elapsed = time.perf_counter() - started
            print(f"{prompt['id']}: wrote {path.name} after {elapsed:.1f}s", flush=True)
    write_json(complete_path, {
        "prompt_id": prompt["id"],
        "length": len(ids),
        "query_positions": positions.tolist(),
        "layer_file_sha256": files,
        "elapsed_seconds": time.perf_counter() - started,
        "mlx_peak_active_bytes": mx.get_peak_memory(),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--split", choices=("evaluation", "calibration", "all"), default="evaluation")
    parser.add_argument("--workload", choices=("pg19", "ruler", "all"), default="all")
    parser.add_argument("--prompt", action="append", help="limit to named prepared prompt IDs")
    args = parser.parse_args()
    manifest = json.loads((args.output / "manifest.json").read_text())
    if (
        manifest["model"] != MODEL_ID or manifest["revision"] != MODEL_REVISION
        or manifest["nominal_history_length"] != NOMINAL_LENGTH
    ):
        raise ValueError("Prepared prompts differ from the frozen model or nominal length")
    prompts = [
        row for row in manifest["prompts"]
        if args.split in (row["split"], "all") and args.workload in (row["workload"], "all")
        and (not args.prompt or row["id"] in args.prompt)
    ]
    if not prompts or (args.prompt and {row["id"] for row in prompts} != set(args.prompt)):
        parser.error("one or more requested prompts is missing from the prepared manifest or selected split")

    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    if not mx.is_available(mx.gpu):
        raise RuntimeError("This capture requires the MLX Metal backend")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    metadata = {
        "model": MODEL_ID,
        "revision": MODEL_REVISION,
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "capture_script_sha256": sha256_file(Path(__file__)),
        "backend": "MLX Metal, fused causal scaled dot-product attention, one sequence per forward",
        "device": mx.device_info()["device_name"],
        "macos": platform.mac_ver()[0],
        "python": platform.python_version(),
        "mlx": importlib.metadata.version("mlx"),
        "numpy": np.__version__,
        "layers": LAYERS,
        "query_heads": Q_HEADS,
        "kv_heads": KV_HEADS,
        "head_dim": DIM,
        "q_head_to_kv_head": [head // (Q_HEADS // KV_HEADS) for head in range(Q_HEADS)],
        "dtype": "unquantized BF16, stored as little-endian uint16 bit patterns",
        "rope": "half-split Qwen2 rotation, float32 trig rounded to BF16 before applying to Q and K",
        "positions": "zero-based; for query p, historical K/V are [0,p) and the local pair is at p",
        "layout": {
            "q": ["query_position", "query_head", "head_dimension"],
            "k": ["position", "kv_head", "head_dimension"],
            "v": ["position", "kv_head", "head_dimension"],
            "query_positions": ["query_position"],
        },
    }
    info_path = args.output / "capture_metadata.json"
    if info_path.exists() and json.loads(info_path.read_text()) != metadata:
        raise ValueError("Existing trace directory has a different capture configuration")
    write_json(info_path, metadata)
    for prompt in prompts:
        capture_prompt(model, prompt, args.output)


if __name__ == "__main__":
    main()
