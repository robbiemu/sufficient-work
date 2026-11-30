"""Bind the layer bytes in a pinned 16K decoder replay to its published manifest."""

from hashlib import sha256
from io import BytesIO
import json

import numpy as np


LAYER_FILES = tuple(f"layer_{layer:02d}.npz" for layer in range(28))
PROMPT_FIELDS = ("split", "workload", "length", "query_positions")


def cohort_manifest(artifacts, cohort):
    suffix = {"original": "", "follow-up": "_follow_up"}[cohort]
    path = artifacts / f"kv_decoder_trace_manifest_16k{suffix}.json"
    prompts = json.loads(path.read_text())["prompts"]
    pinned = {meta["id"]: meta for meta in prompts}
    if len(pinned) != len(prompts):
        raise ValueError(f"duplicate prompt identity in {path}")
    return pinned


def prompt_layer_hashes(folder, meta, manifest):
    prompt = meta["id"]
    pinned = manifest.get(prompt)
    if pinned is None or any(meta[field] != pinned[field] for field in PROMPT_FIELDS):
        raise ValueError(f"prompt metadata differs from the pinned manifest at {folder}")

    complete = json.loads((folder / "complete.json").read_text())
    hashes = complete["layer_file_sha256"]
    if complete["prompt_id"] != prompt or set(hashes) != set(LAYER_FILES):
        raise ValueError(f"incomplete layer hashes for pinned prompt {prompt}")
    ordered = {name: bytes.fromhex(hashes[name]) for name in LAYER_FILES}
    if (any(len(digest) != 32 for digest in ordered.values())
            or sha256(b"".join(ordered.values())).hexdigest() != pinned["layers_sha256"]):
        raise ValueError(f"layer hash list differs from the pinned manifest at {folder}")
    return {name: digest.hex() for name, digest in ordered.items()}


def verified_layer(path, hashes):
    """Load the same NPZ bytes that were checked against the pinned digest."""
    payload = path.read_bytes()
    if sha256(payload).hexdigest() != hashes[path.name]:
        raise ValueError(f"layer bytes differ from the pinned manifest at {path}")
    return np.load(BytesIO(payload), allow_pickle=False)
