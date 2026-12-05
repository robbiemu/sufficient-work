#!/usr/bin/env python3
"""Capture a disjoint layer-0 teacher-forced panel without running attention."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile

import numpy as np
from safetensors import safe_open
import torch
from torch.nn.functional import embedding, linear
import transformers
from transformers.models.qwen2 import modeling_qwen2 as qwen

SOURCE = Path("artifacts/kv_decoder_context_ladder_manifest.json")
PINS = (
    "pg19-test-3340-8192",
    "pg19-test-3340-32768",
    "ruler-niah_multikey_1-seed-04-8192",
    "ruler-niah_multikey_1-seed-04-32768",
)
PREFIX = "model.layers.0."


def digest_file(path):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def bf16_words(x):
    if x.dtype != torch.bfloat16 or not bool(torch.isfinite(x).all()):
        raise ValueError("unrepresentable operands at the BF16 attention boundary")
    return x.contiguous().view(torch.int16).numpy().view("<u2")


def encode(tokens, positions, config, weights, norm, rope):
    hidden = norm(embedding(torch.from_numpy(tokens.astype(np.int64)), weights["embedding"]))
    width = config.hidden_size // config.num_attention_heads
    layer = {}
    for kind in ("q", "k", "v"):
        selected = hidden[positions] if kind == "q" else hidden
        vector = linear(selected, weights[f"{kind}_weight"], weights[f"{kind}_bias"])
        layer[kind] = vector.reshape(1, len(selected), -1, width).transpose(1, 2)
    pos = torch.arange(len(tokens), dtype=torch.int64).unsqueeze(0)
    cos, sin = rope(layer["k"], pos)

    def apply_rope(x, c, s):
        return x * c.unsqueeze(1) + qwen.rotate_half(x) * s.unsqueeze(1)

    layer["k"] = apply_rope(layer["k"], cos, sin)
    layer["q"] = apply_rope(layer["q"], cos[:, positions], sin[:, positions])
    return {key: bf16_words(value[0].transpose(0, 1)) for key, value in layer.items()}


@torch.inference_mode()
def capture(args):
    source = json.loads(SOURCE.read_text())
    checkpoint = source["checkpoint_sha256"]
    paths = {"config.json": args.config, "model.safetensors": args.weights}
    for name, path in paths.items():
        if digest_file(path) != checkpoint[name]:
            raise ValueError(f"checkpoint does not match the original pin for {name}")
    config = qwen.Qwen2Config.from_json_file(str(args.config))
    if (config.model_type, config.hidden_size, config.num_attention_heads, config.num_key_value_heads) != (
        "qwen2", 1536, 12, 2
    ):
        raise ValueError("unexpected decoder shape for the holdout")
    norm = qwen.Qwen2RMSNorm(config.hidden_size, eps=config.rms_norm_eps).to(torch.bfloat16)
    rope = qwen.Qwen2RotaryEmbedding(config)
    with safe_open(str(args.weights), framework="pt", device="cpu") as checkpoint_file:
        norm.weight.copy_(checkpoint_file.get_tensor(PREFIX + "input_layernorm.weight"))
        weights = {"embedding": checkpoint_file.get_tensor("model.embed_tokens.weight")}
        for kind in ("q", "k", "v"):
            for field in ("weight", "bias"):
                weights[f"{kind}_{field}"] = checkpoint_file.get_tensor(PREFIX + f"self_attn.{kind}_proj.{field}")
        if any(w.dtype != torch.bfloat16 for w in weights.values()):
            raise ValueError("prefix projections are expected as BF16")

    cells = {p["id"]: p for p in source["prompts"]}
    rows = []
    args.output.mkdir(parents=True, exist_ok=True)
    for name in PINS:
        pin = cells[name]
        token_file = args.tokens / name / "token_ids.npy"
        tokens = np.load(token_file, allow_pickle=False)
        positions = pin["query_positions"]
        if (tokens.dtype != np.dtype("<u4") or tokens.shape != (pin["length"],)
                or sha256(tokens.tobytes()).hexdigest() != pin["token_ids_sha256_le_u32"]
                or tokens[positions].tolist() != pin["query_token_ids"]):
            raise ValueError(f"pinned input mismatch for {name}")
        operands = encode(tokens, positions, config, weights, norm, rope)
        folder = args.output / name
        folder.mkdir(exist_ok=True)
        archive = folder / "layer_00.npz"
        np.savez(archive, **operands, query_positions=np.array(positions, dtype=np.int64))
        copyfile(token_file, folder / "token_ids.npy")
        rows.append({
            "id": name, "workload": pin["workload"], "rows": len(tokens),
            "prefill_length": positions[0], "query_positions": positions,
            "token_ids_sha256_le_u32": pin["token_ids_sha256_le_u32"],
            "layer_file_sha256": {archive.name: digest_file(archive)},
            "operand_sha256_le_u16": {
                key: sha256(value.tobytes()).hexdigest() for key, value in operands.items()
            },
        })
        print(name, len(tokens), flush=True)
    receipt = {
        "schema": 1, "kind": "layer-0 teacher-forced Qwen2 attention prefix",
        "model": source["model"], "revision": source["revision"],
        "checkpoint_sha256": {name: checkpoint[name] for name in paths},
        "ladder_manifest_sha256": digest_file(SOURCE),
        "capture_sha256": digest_file(Path(__file__)),
        "torch": torch.__version__, "transformers": transformers.__version__,
        "numpy": np.__version__, "threads": torch.get_num_threads(), "layers": [0],
        "prompts": rows,
    }
    (args.output / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--tokens", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    torch.set_num_threads(args.threads)
    capture(args)


if __name__ == "__main__":
    main()
