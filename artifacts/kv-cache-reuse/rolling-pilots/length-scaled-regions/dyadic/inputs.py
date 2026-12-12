"""Read the authenticated layer-17, KV-group-0 frozen operands. Used outside the reader."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path.cwd()
PILOTS = ROOT / "artifacts/kv-cache-reuse/rolling-pilots"
SCALED = PILOTS / "length-scaled-regions"
CAPTURES = PILOTS.parent / "rolling-generalization"
if not (SCALED / "native-grants").is_dir():
    raise RuntimeError("run from sufficient-work repository root")
if not __debug__:
    raise RuntimeError("verification requires assertion-enabled Python")
sys.path[:0] = [str(SCALED / "native-grants"), str(ROOT / "scripts")]
import scaled_pick as prior
prior.setup(ROOT, True)
iv, gate, decode = prior.iv, prior.gate, prior.decode


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def digest(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def history(raw, case):
    path = raw / case / "layer_17.npz"
    folder = CAPTURES / "capture-manifests/raw/smollm3" / case
    spec = json.loads((folder / "manifest.json").read_bytes())
    assert checksum(path) == spec["layer_file_sha256"][path.name]
    assert checksum(path.parent / "manifest.json") == checksum(folder / "manifest.json")
    with np.load(path, allow_pickle=False) as f:
        q, k, v, pos = (f[name] for name in ("q", "k", "v", "query_positions"))
    assert pos.tolist() == spec["query_positions"]
    for name, data in zip("qkv", (q, k, v)):
        assert data.dtype == np.dtype("<u2")
        assert digest(data) == spec["operand_sha256_le_u16"]["17"][name]
        assert ((data & 0x7f80) != 0x7f80).all()
    return q[:, :4].copy(), k[:, 0].copy(), v[:, 0].copy(), pos


def inputs(raw, case, offset):
    q, k, v, pos = history(raw, case)
    assert 0 <= offset < len(pos)
    n = int(pos[offset]) + 1
    m = (n - 64) // 128 * 128
    return decode(q[offset]), k[:n], v[:n], m


def frozen(offset):
    receipt = SCALED / "review/grants/fixed64.json"
    rows = json.loads(receipt.read_bytes())["results"]
    return next(r for r in rows if r["offset"] == offset and
                r["arm"] == "sink:0:16" and r["grid"] == "mass-sparse")


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")
