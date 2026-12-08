"""Seal exact layer-0 dictionaries for separately captured teacher-forced histories."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def words(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def run(args):
    root = args.repo.resolve()
    sys.path[:0] = [str(root / "artifacts/kv-cache-reuse/layer0"), str(root / "scripts")]
    from joint_v2 import write_store
    from physical import rotate

    args.stores.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(args.manifest.read_bytes())
    checks = {}
    for row in manifest["prompts"]:
        name = row["id"]
        source = args.captures / name
        path = source / "layer_00.npz"
        assert digest(path) == row["layer_file_sha256"]["layer_00.npz"]
        with np.load(path, allow_pickle=False) as capture:
            post_key = capture["k"]
            original_values = capture["v"]
        token_ids = np.load(source / "token_ids.npy", allow_pickle=False)
        assert words(token_ids) == row["token_ids_sha256_le_u32"]
        projected = args.projections / (name + "-pre-rope.npz")
        with np.load(projected, allow_pickle=False) as data:
            key, value = data["key"], data["value"]
        assert np.array_equal(rotate(key, np.arange(len(key))), post_key) and np.array_equal(value, original_values)
        pool = (row["query_positions"][0] + 1 - 64) // 128 * 128
        store = args.stores / name
        if not store.exists():
            write_store(store, token_ids, key, value, pool)
        checks[name] = dict(
            rows=len(token_ids), sealed_rows=pool, token_sha256=words(token_ids), pre_rope_sha256=words(key),
            post_rope_sha256=words(post_key), value_sha256=words(value), native_capture_sha256=digest(path),
            store_sha256={p.name: digest(p) for p in sorted(store.iterdir()) if p.is_file()},
        )
        print(name, flush=True)
    report = dict(manifest_sha256=digest(args.manifest), source_sha256=digest(Path(__file__)), prompts=checks)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "manifest", "captures", "projections", "stores", "output"):
        parser.add_argument(name, type=Path)
    run(parser.parse_args())
