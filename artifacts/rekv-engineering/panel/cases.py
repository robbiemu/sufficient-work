"""Read the pinned captures and select complete six-head attention groups."""

from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Case:
    prompt: str
    workload: str
    layer: int
    group: int
    offset: int
    position: int
    sealed: int
    source: Path
    digest: str
    q: np.ndarray
    k: np.ndarray
    v: np.ndarray

    def provenance(self):
        return {
            "prompt": self.prompt, "workload": self.workload, "layer": self.layer,
            "group": self.group, "offset": self.offset, "position": self.position,
            "capture_file_sha256": self.digest,
        }

    def operands(self):
        return self.q, self.k, self.v, self.sealed, self.digest


def cases(root, expected_sha, offsets=None):
    root = Path(root)
    manifest_bytes = (root / "manifest.json").read_bytes()
    if sha256(manifest_bytes).hexdigest() != expected_sha:
        raise ValueError("capture manifest digest differs from the pinned panel")
    manifest = json.loads(manifest_bytes)
    groups = manifest.get("kv_groups", [0, 1])
    if groups != [0, 1] or manifest.get("q_heads_per_group", 6) != 6:
        raise ValueError("expected two six-head Qwen KV groups")
    available = manifest.get("primary_offsets", list(range(len(manifest["prompts"][0]["query_positions"]))))
    if offsets is None:
        offsets = (0, 36) if 36 in available else (available[0], available[-1])
    if len(set(offsets)) != len(offsets) or not set(offsets) <= set(available):
        raise ValueError("offsets must be distinct entries from the capture schedule")
    for prompt in manifest["prompts"]:
        for layer in manifest["layers"]:
            name = f"layer_{layer:02d}.npz"
            path = root / prompt["id"] / name
            digest = sha256(path.read_bytes()).hexdigest()
            if digest != prompt["layer_file_sha256"][name]:
                raise ValueError(f"capture file digest differs for {path}")
            with np.load(path, allow_pickle=False) as data:
                q, k, v = (data[key] for key in ("q", "k", "v"))
                positions = data["query_positions"]
            if (not np.array_equal(positions, prompt["query_positions"])
                    or q.shape != (len(positions), 12, 128)
                    or k.shape != (prompt["rows"], 2, 128) or v.shape != k.shape
                    or any(x.dtype != np.dtype("<u2") for x in (q, k, v))):
                raise ValueError(f"capture shape, dtype or position differs for {path}")
            for group in groups:
                keys = np.ascontiguousarray(k[:, group])
                values = np.ascontiguousarray(v[:, group])
                for offset in offsets:
                    position = int(positions[offset])
                    query = np.ascontiguousarray(q[offset, group * 6:(group + 1) * 6])
                    yield Case(
                        prompt["id"], prompt["workload"], layer, group, offset, position,
                        prompt["prefill_length"], path, digest, query,
                        keys[:position + 1], values[:position + 1],
                    )
