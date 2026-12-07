"""Regenerate Layer 0 projections from checkpoint files before reading any stored oracle."""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path

import mlx.core as mx
import numpy as np


def bits(a):
    return np.asarray(mx.contiguous(a.view(mx.uint16)), dtype="<u2").copy()


def main(args):
    manifest = json.loads(args.manifest.read_text())
    for filename, expected in manifest["checkpoint_sha256"].items():
        with (args.checkpoint / filename).open("rb") as source:
            assert file_digest(source, "sha256").hexdigest() == expected
    cfg = json.loads((args.checkpoint / "config.json").read_text())
    assert cfg["rope_theta"] == 1_000_000 and cfg["model_type"] == "qwen2"
    assert mx.is_available(mx.gpu) and mx.device_info()["device_name"] == manifest["device"]
    mx.set_default_device(mx.gpu)
    weights = mx.load(str(args.checkpoint / "model.safetensors"))
    norm_weight = weights["model.layers.0.input_layernorm.weight"]
    idx = "model.layers.0.self_attn."
    embedded = weights["model.embed_tokens.weight"]
    epsilon = cfg["rms_norm_eps"]

    def one_batch(ids):
        x = embedded[mx.array(ids.astype("i4"))].astype(mx.float32)
        mean_square = mx.mean(x * x, axis=1, keepdims=True)
        standardized = (x * mx.rsqrt(mean_square + epsilon)).astype(mx.bfloat16)
        inp = standardized * norm_weight
        result = []
        for which in ("k", "v"):
            bias = weights[idx + which + "_proj.bias"]
            proj = weights[idx + which + "_proj.weight"]
            result.append(bits(mx.addmm(bias, inp, proj.T)).reshape(-1, 2, 128))
        return tuple(result)

    for job in manifest["prompts"]:
        name = job["id"]
        if args.prompt and name not in args.prompt:
            continue
        ids = np.load(args.capture / name / "token_ids.npy", allow_pickle=False)
        assert sha256(ids.tobytes()).hexdigest() == job["token_ids_sha256_le_u32"]
        limit = len(ids) if args.teacher else job["prefill_length"]
        batch = [one_batch(ids[:limit])]
        batch.extend(one_batch(ids[i:i+1]) for i in range(limit, len(ids)))
        key, value = [np.concatenate(part) for part in zip(*batch)]
        with np.load(args.projected / f"{name}-pre-rope.npz") as frozen:
            np.testing.assert_array_equal(key, frozen["key"])
            np.testing.assert_array_equal(value, frozen["value"])
        print(name, len(ids), len(ids)-limit, sha256(key.tobytes()).hexdigest(),
              sha256(value.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("manifest", "capture", "checkpoint", "projected"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--teacher", action="store_true")
    parser.add_argument("--prompt", nargs="+")
    main(parser.parse_args())
