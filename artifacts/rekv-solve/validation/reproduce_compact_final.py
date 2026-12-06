"""Reproduce the final compact-reader panel from public source pins."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
SELECTED = (
    ("original", "pg19-test-4047"), ("original", "pg19-test-5396"),
    ("follow-up", "pg19-test-6941"), ("follow-up", "pg19-test-7412"),
    ("original", "ruler-niah_multikey_1-seed-08"), ("original", "ruler-niah_multikey_1-seed-09"),
    ("follow-up", "ruler-niah_multikey_1-seed-16"), ("follow-up", "ruler-niah_multikey_1-seed-17"),
)
TOKEN_RECEIPT = HERE / "tokens-compact-final.json"
CAPTURE_RECEIPT = HERE / "holdout-compact-final.json"
TOKEN_SHA256 = "a721ae76a9d9af550a4f2e1da7ae2340c2f34629a806fb576ecd398c84d37c4f"
CAPTURE_SHA256 = "4ff12b6cc06cf8d9de8cc0cb041f101559f2c02bd4216da9e6224a6a325cbed6"


def pinned(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"pinned receipt changed at {path}")
    return data


def verify_tokens(root, manifest):
    for case in manifest["prompts"]:
        tokens = np.load(root / case["id"] / "token_ids.npy", allow_pickle=False)
        positions = case["query_positions"]
        if (tokens.dtype != np.dtype("<u4") or tokens.shape != (case["rows"],)
                or sha256(tokens.tobytes()).hexdigest() != case["token_ids_sha256_le_u32"]
                or tokens[positions].tolist() != case["query_token_ids"]):
            raise ValueError(f"token or position mismatch for {case['id']}")


def verify_captures(root, manifest):
    verify_tokens(root, manifest)
    for case in manifest["prompts"]:
        for file, expected in case["layer_file_sha256"].items():
            actual = root / case["id"] / file
            if sha256(actual.read_bytes()).hexdigest() != expected:
                raise ValueError(f"represented BF16 archive differs from the final pin for {actual}")


def prepare(args, raw, manifest, stage):
    import prepare_expanded

    if args.sources is None:
        raise ValueError("--sources is required for token preparation")
    prepare_expanded.PROMPTS = SELECTED
    sys.argv[1:] = ["--checkpoint", str(args.checkpoint), "--sources", str(args.sources),
                   "--output", str(stage)]
    prepare_expanded.main()
    verify_tokens(stage, manifest)
    (stage / "prepared.json").write_bytes(raw)


def capture(args, raw, manifest, stage):
    import capture_deeper

    if args.tokens is None:
        raise ValueError("--tokens is required for capture")
    pinned(args.tokens / "prepared.json", TOKEN_SHA256)
    capture_deeper.LAYER0_RECEIPT = args.tokens / "prepared.json"
    capture_deeper.LAYER0_SHA256 = TOKEN_SHA256
    capture_deeper.LAYERS = (0, 27)
    sys.argv[1:] = ["--checkpoint", str(args.checkpoint), "--tokens", str(args.tokens),
                   "--output", str(stage)]
    capture_deeper.main()
    for case in manifest["prompts"]:
        relative = Path(case["id"]) / "token_ids.npy"
        copyfile(args.tokens / relative, stage / relative)
    verify_captures(stage, manifest)
    (stage / "manifest.json").write_bytes(raw)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("prepare", "capture", "verify"))
    ap.add_argument("--checkpoint", type=Path)
    ap.add_argument("--sources", type=Path)
    ap.add_argument("--tokens", type=Path)
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    capture_manifest = pinned(CAPTURE_RECEIPT, CAPTURE_SHA256)
    if args.stage == "verify":
        pinned(args.output / "manifest.json", CAPTURE_SHA256)
        verify_captures(args.output, json.loads(capture_manifest))
        print("Final panel inputs and BF16 archives verified")
        return
    if args.checkpoint is None:
        ap.error("--checkpoint is required to prepare or capture a panel")
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as temporary:
        stage = Path(temporary) / "panel"
        if args.stage == "prepare":
            tokens = pinned(TOKEN_RECEIPT, TOKEN_SHA256)
            prepare(args, tokens, json.loads(tokens), stage)
        else:
            capture(args, capture_manifest, json.loads(capture_manifest), stage)
        stage.rename(args.output)


if __name__ == "__main__":
    main()
