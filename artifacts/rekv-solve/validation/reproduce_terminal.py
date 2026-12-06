"""Capture a fresh public 64-token Qwen2.5 decode window at two layers."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(HERE), str(ROOT / "scripts")]
TOKEN_PIN = HERE / "terminal-holdout-tokens.json"
CAPTURE_PIN = HERE / "terminal-holdout-captures.json"
TOKEN_SHA = "52795038845c4b0f926548ce5df501d8841e5d4dfe943b217b93c1d78724f073"
CAPTURE_SHA = "2073b7f3afa34621178a065bf6ea8a631109ddad520715f84b82e3bfa71d4824"
SELECTED = (
    ("original", "pg19-test-3608"), ("original", "pg19-test-5734"),
    ("follow-up", "pg19-test-7987"), ("follow-up", "pg19-test-8197"),
    ("original", "ruler-niah_multikey_1-seed-10"), ("original", "ruler-niah_multikey_1-seed-11"),
    ("follow-up", "ruler-niah_multikey_1-seed-18"), ("follow-up", "ruler-niah_multikey_1-seed-19"),
)
LAYERS = (0, 27)
WINDOW = 64
PRIMARY_OFFSETS = (0, 20, 40, 60)


def pinned(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"did not reproduce {path}")
    return raw


def verify_tokens(folder, manifest):
    for case in manifest["prompts"]:
        raw = np.load(folder / case["id"] / "token_ids.npy", allow_pickle=False)
        if (raw.shape != (case["rows"],) or raw.dtype != np.dtype("<u4") or
                sha256(raw.tobytes()).hexdigest() != case["token_ids_sha256_le_u32"]):
            raise ValueError(f"invalid terminal holdout tokens for {case['id']}")


def verify_capture(folder, manifest):
    verify_tokens(folder, manifest)
    for case in manifest["prompts"]:
        for archive, digest in case["layer_file_sha256"].items():
            pinned(folder / case["id"] / archive, digest)


def prepare(args):
    import prepare_expanded

    prepare_expanded.PROMPTS = SELECTED
    sys.argv[1:] = ["--sources", str(args.sources), "--checkpoint", str(args.checkpoint),
                   "--output", str(args.output)]
    prepare_expanded.main()
    token_pin = args.output / "prepared.json"
    manifest = json.loads(token_pin.read_bytes())
    manifest.update(kind="public terminal-repair holdout inputs", window=WINDOW,
                    primary_offsets=list(PRIMARY_OFFSETS))
    for case in manifest["prompts"]:
        rows = case["rows"]
        case["prefill_length"] = rows - WINDOW
        case["query_positions"] = list(range(rows-WINDOW, rows))
    token_pin.write_text(json.dumps(manifest, indent=2) + "\n")
    pinned(token_pin, TOKEN_SHA)
    verify_tokens(args.output, manifest)
    print("Verified terminal panel tokens", flush=True)


def capture(args):
    import mlx.core as mx
    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs, sha256_file

    if args.output.exists():
        raise FileExistsError(args.output)
    token_pin = pinned(args.tokens / "prepared.json", TOKEN_SHA)
    manifest = json.loads(token_pin)
    assert manifest["window"] == WINDOW and tuple(manifest["primary_offsets"]) == PRIMARY_OFFSETS
    for name in ("config.json", "model.safetensors"):
        assert sha256_file(args.checkpoint / name) == CHECKPOINT_SHA256[name]
    if not mx.is_available(mx.gpu):
        raise RuntimeError("the holdout capture requires an MLX Metal device")
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    with TemporaryDirectory(dir=args.output.parent) as temp:
        output = Path(temp) / "panel"
        output.mkdir()
        for case in manifest["prompts"]:
            leaf = args.tokens / case["id"] / "token_ids.npy"
            ids = np.load(leaf, allow_pickle=False)
            assert ids.dtype == np.dtype("<u4") and ids.shape == (case["rows"],)
            assert sha256(ids.tobytes()).hexdigest() == case["token_ids_sha256_le_u32"]
            pos = np.asarray(case["query_positions"], dtype="<i8")
            dst = output / case["id"]
            dst.mkdir()
            copyfile(leaf, dst / leaf.name)
            archives, operands = {}, {}
            for layer_id, arrays in model.layers(ids, pos):
                if layer_id not in LAYERS:
                    continue
                q, k, v = arrays
                assert q.shape == (WINDOW, 12, 128) and k.shape == v.shape == (len(ids), 2, 128)
                assert all(a.dtype == np.dtype("<u2") and not np.any((a & 0x7f80) == 0x7f80)
                           for a in arrays)
                layer = dst / f"layer_{layer_id:02}.npz"
                np.savez(layer, q=q, k=k, v=v, query_positions=pos)
                archives[layer.name] = sha256_file(layer)
                operands[str(layer_id)] = {k: sha256(a.tobytes()).hexdigest()
                                    for k, a in zip(("q", "k", "v"), arrays)}
                print(case["id"], layer_id, flush=True)
            assert len(archives) == len(LAYERS)
            case.update(layer_file_sha256=archives, operand_sha256_le_u16=operands)
        manifest.update(kind="public terminal-repair holdout BF16 captures",
                        parent_panel_sha256=sha256(token_pin).hexdigest(), layers=list(LAYERS),
                        mlx=version("mlx"), numpy=np.__version__, device=mx.device_info()["device_name"])
        expected = pinned(CAPTURE_PIN, CAPTURE_SHA)
        verify_capture(output, json.loads(expected))
        (output / "manifest.json").write_bytes(expected)
        print("Verified terminal panel BF16 captures", flush=True)
        output.rename(args.output)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=("prepare", "capture", "verify"))
    ap.add_argument("--sources", type=Path)
    ap.add_argument("--tokens", type=Path)
    ap.add_argument("--checkpoint", type=Path)
    ap.add_argument("--output", required=True, type=Path)
    args = ap.parse_args()
    pinned(TOKEN_PIN, TOKEN_SHA)
    expected = json.loads(pinned(CAPTURE_PIN, CAPTURE_SHA))
    if args.stage == "verify":
        pinned(args.output / "manifest.json", CAPTURE_SHA)
        verify_capture(args.output, expected)
        print("Verified terminal panel tokens and BF16 archives")
    elif args.stage == "prepare":
        if args.checkpoint is None or args.sources is None:
            ap.error("prepare requires --sources and --checkpoint")
        prepare(args)
    else:
        if args.checkpoint is None or args.tokens is None:
            ap.error("capture requires --tokens and --checkpoint")
        capture(args)


if __name__ == "__main__":
    main()
