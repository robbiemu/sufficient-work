"""Reproduce the second held-out Qwen layer-0 operand panel."""
from argparse import ArgumentParser, Namespace
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import torch


ROOT = Path(__file__).resolve().parents[3]
RECORDED = Path(__file__).with_name("holdout-layer0-second.json")
MANIFEST_SHA256 = "e4f1bfc61b77595694bfa9e60a0935a82392ec40e532e3dc6206605a0639020e"
sys.path.insert(0, str(ROOT / "scripts"))
import capture_kv_rekv_holdout_layer0 as layer0


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True, type=Path)
    parser.add_argument("--tokens", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    recorded = RECORDED.read_bytes()
    if sha256(recorded).hexdigest() != MANIFEST_SHA256:
        raise ValueError("second panel receipt digest changed")
    expected = json.loads(recorded)
    layer0.PINS = tuple(prompt["id"] for prompt in expected["prompts"])
    torch.set_num_threads(expected["threads"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as temporary:
        stage = Path(temporary) / "captures"
        layer0.capture(Namespace(config=args.checkpoint / "config.json",
                                 weights=args.checkpoint / "model.safetensors",
                                 tokens=args.tokens, output=stage))
        rebuilt = json.loads((stage / "manifest.json").read_bytes())
        for key, value in rebuilt.items():
            if value != expected.get(key):
                raise ValueError(f"capture differs from the recorded panel for {key}")
        (stage / "manifest.json").write_bytes(recorded)
        stage.rename(args.output)


if __name__ == "__main__":
    main()
