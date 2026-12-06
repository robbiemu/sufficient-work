"""Capture unseen deeper attention layers on the second ReKV validation prompts."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import mlx.core as mx
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts"))
from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs, sha256_file


LAYERS = (4, 13, 27)
LAYER0_RECEIPT = Path(__file__).with_name("holdout-layer0-second.json")
LAYER0_SHA256 = "e4f1bfc61b77595694bfa9e60a0935a82392ec40e532e3dc6206605a0639020e"


def prompt_operands(model, pin, tokens, output):
    name = pin["id"]
    ids = np.load(tokens / name / "token_ids.npy", allow_pickle=False)
    if (ids.dtype != np.dtype("<u4") or ids.shape != (pin["rows"],)
            or sha256(ids.tobytes()).hexdigest() != pin["token_ids_sha256_le_u32"]):
        raise ValueError(f"{name} differs from the pinned public tokens")
    positions = np.asarray(pin["query_positions"], dtype="<i8")
    directory = output / name
    directory.mkdir()
    hashes = {}
    digests = {}
    for layer, arrays in model.layers(ids, positions):
        if layer not in LAYERS:
            continue
        q, k, v = arrays
        if q.shape != (4, 12, 128) or k.shape != (len(ids), 2, 128) or v.shape != k.shape:
            raise ValueError(f"unexpected tensor shape for {name}, layer {layer}")
        for array in arrays:
            if array.dtype != np.dtype("<u2") or np.any((array & 0x7f80) == 0x7f80):
                raise ValueError(f"unexpected BF16 operand for {name}, layer {layer}")
        archive = directory / f"layer_{layer:02d}.npz"
        np.savez(archive, q=q, k=k, v=v, query_positions=positions)
        hashes[archive.name] = sha256_file(archive)
        digests[str(layer)] = {key: sha256(array.tobytes()).hexdigest()
                               for key, array in zip(("q", "k", "v"), arrays)}
        print(name, "layer", layer, flush=True)
    meta = dict(pin)
    meta["layer_file_sha256"] = hashes
    meta["operand_sha256_le_u16"] = digests
    return meta


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--tokens", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    raw_manifest = LAYER0_RECEIPT.read_bytes()
    if sha256(raw_manifest).hexdigest() != LAYER0_SHA256:
        raise ValueError("source panel does not match its pin")
    parent = json.loads(raw_manifest)
    for name in ("config.json", "model.safetensors"):
        if sha256_file(args.checkpoint / name) != CHECKPOINT_SHA256[name]:
            raise ValueError(f"checkpoint file {name} does not match its pin")
    if not mx.is_available(mx.gpu):
        raise RuntimeError("the deeper capture uses an MLX Metal device")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as tmp:
        stage = Path(tmp) / "captures"
        stage.mkdir()
        cases = [prompt_operands(model, pin, args.tokens, stage) for pin in parent["prompts"]]
        manifest = {
            "schema": 1,
            "kind": "deeper teacher-forced Qwen2 attention inputs",
            "parent_panel_sha256": LAYER0_SHA256,
            "capture_sha256": sha256_file(Path(__file__)),
            "reference_capture_sha256": sha256_file(ROOT / "scripts/capture_kv_decoder_traces.py"),
            "model": parent["model"],
            "revision": parent["revision"],
            "checkpoint_sha256": parent["checkpoint_sha256"],
            "mlx": version("mlx"),
            "numpy": np.__version__,
            "device": mx.device_info()["device_name"],
            "layers": list(LAYERS),
            "prompts": cases,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print("manifest SHA-256", sha256_file(stage / "manifest.json"), flush=True)
        stage.rename(args.output)


if __name__ == "__main__":
    main()
