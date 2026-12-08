"""Recapture frozen native growing trajectories at requested Qwen layers."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def array_hash(values):
    return hashlib.sha256(values.tobytes()).hexdigest()


def round_robin(rows):
    cells = {}
    for row in rows:
        cells.setdefault((row["nominal_context"], row["workload"]), []).append(row)
    return [rows[index] for index in range(max(map(len, cells.values())))
            for rows in cells.values() if index < len(rows)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "manifest", "anchor", "checkpoint", "output"):
        ap.add_argument(key, type=Path)
    ap.add_argument("--case", action="append")
    ap.add_argument("--layers", type=int, nargs="+", default=(6, 20, 27))
    ap.add_argument("--max-calls", type=int)
    args = ap.parse_args()
    assert args.layers and len(set(args.layers)) == len(args.layers) and all(0 <= layer < 28 for layer in args.layers)
    args.output.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(args.repo / "scripts"))
    import mlx.core as mx
    import capture_kv_fresh_continuations as fresh
    from capture_kv_decoder_traces import CHECKPOINT_SHA256, QwenAttentionInputs
    from prepare_kv_decoder_prompts import atomic_write, verify_files

    anchor_manifest = json.loads(args.manifest.read_text())
    assert anchor_manifest["checkpoint_sha256"] == CHECKPOINT_SHA256
    assert mx.is_available(mx.gpu) and mx.device_info()["device_name"] == anchor_manifest["device"]
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    fresh.CAPTURE_LAYERS = tuple(sorted(set(args.layers) | {13}))
    for spec in round_robin(anchor_manifest["prompts"]):
        if args.case and spec["id"] not in args.case:
            continue
        start = time.perf_counter()
        path = args.output / spec["id"]
        if (path / "manifest.json").is_file():
            continue
        path.mkdir(parents=True, exist_ok=True)
        tokens_path = args.anchor / spec["id"] / "token_ids.npy"
        assert file_hash(tokens_path) == spec["token_file_sha256"]
        ids = np.load(tokens_path, allow_pickle=False)
        prefill = ids[:spec["prefill_length"]]
        assert array_hash(prefill) == spec["prefill_sha256_le_u32"]
        all_positions = np.asarray(spec["query_positions"], dtype="<i8")
        limit = min(args.max_calls or len(all_positions), len(all_positions))
        assert limit > 0
        positions = all_positions[:limit]
        assert np.array_equal(positions, np.arange(len(prefill), len(prefill)+len(positions)))
        fresh.QUERY_OFFSETS = tuple(range(limit)) if limit < len(all_positions) else tuple(range(anchor_manifest["requested_generated"]))
        print("Capturing", spec["id"], flush=True)
        generated, terminal, traces = fresh.greedy(mx, model, prefill)
        assert terminal == (None if limit < len(all_positions) else spec["terminal_token_id"])
        assert list(generated) == spec["generated_ids"][:limit]
        ids = ids[:positions[-1]+1]
        assert np.array_equal(ids, np.concatenate((prefill, generated)))

        operands = {str(layer): {name: array_hash(data) for name, data in zip(("q","k","v"), arrays)}
                    for layer, arrays in traces.items()}
        anchor_digest = spec["operand_sha256_le_u16"]["13"]
        if limit < len(all_positions):
            filename = "layer_13.npz"
            anchor_npz = args.anchor / spec["id"] / filename
            assert file_hash(anchor_npz) == spec["layer_file_sha256"][filename]
            with np.load(anchor_npz, allow_pickle=False) as original:
                anchor_digest = {name: array_hash(original[name][:len(positions) if name == "q" else len(ids)]) for name in ("q","k","v")}
                assert np.array_equal(original["query_positions"][:len(positions)], positions)
        assert operands["13"] == anchor_digest, (spec["id"], operands["13"], anchor_digest)
        file_hashes = {}
        for layer in args.layers:
            q, k, v = traces[layer]
            assert q.shape == (len(positions), 12, 128)
            assert k.shape == v.shape == (len(ids), 2, 128)
            file = path / f"layer_{layer:02d}.npz"
            atomic_write(file, lambda stream: np.savez(stream, q=q, k=k, v=v, query_positions=positions))
            file_hashes[file.name] = file_hash(file)
        row = dict(spec, operand_sha256_le_u16=operands, layer_file_sha256=file_hashes,
                   anchor_manifest_sha256=file_hash(args.manifest), anchor_reproduced=True,
                   model=anchor_manifest["model"], checkpoint_sha256=CHECKPOINT_SHA256,
                   device=anchor_manifest["device"], numpy=np.__version__, query_positions=positions.tolist(),
                   generated_ids=generated, terminal_token_id=terminal, length=len(ids),
                   source_anchor_calls=len(all_positions), source_anchor_prefix_sha256=anchor_digest)
        atomic_write(path / "manifest.json", lambda stream: stream.write((json.dumps(row, sort_keys=True, indent=2) + "\n").encode()))
        del traces
        mx.clear_cache()
        print("Verified", spec["id"], len(positions), "calls", round(time.perf_counter() - start, 1), "seconds", flush=True)


if __name__ == "__main__":
    main()
