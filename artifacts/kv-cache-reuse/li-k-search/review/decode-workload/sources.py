"""Pinned evidence and input validation shared by this review's replay programs."""
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
SUBJECT = SEARCH / "decode-workload"
CAP = SUBJECT / "capture"
OLD = SEARCH / "aggregate-native" / "capture"
REV = "c1899de289a04d12100db370d81485cdf75e47ca"
OLD_MANIFEST = "41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0"
REGISTERED = {
    "registration.json": "4cf837b079ca60acf9819c9d0ba4d9ced74c50c5df7ba7f074e2c6741e755535",
    "policy.sha256": "f4348bc23ddacb3a87d11cfae41159e5c15773cf0ff7cfa601509e70bec7b87f",
    "dependencies.sha256": "1040e4a0d138b0bb0aa502779629fb1baa1966ef5ac6e68a7ff5d170997c9092",
    "plan.md": "b9659ff213875f3b7789c06acda621a9f49bdef5d5269805a34b205674d525aa",
}
POSITIONS = (4096, 4097, *range(16384, 16400))
LAYERS = (0, 13, 27)
ROWS = POSITIONS[-1] + 1
KINDS = ("mass_1_over_40", "RMS_value")
ARMS = ("cap", "chord", "quadratic")
D = 128


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def checksum(name):
    for line in (SUBJECT / name).read_text().splitlines():
        digest, relative = line.split(maxsplit=1)
        assert file_hash(SUBJECT / relative) == digest, relative


def manifest(digest):
    assert __debug__ and all(file_hash(SUBJECT / k) == v for k,v in REGISTERED.items())
    checksum("policy.sha256")
    checksum("dependencies.sha256")
    assert file_hash(OLD / "manifest.json") == OLD_MANIFEST
    assert file_hash(CAP / "manifest.json") == digest
    data = read(CAP / "manifest.json")
    assert data["previous_manifest_sha256"] == OLD_MANIFEST
    assert data["capture_script_sha256"] == file_hash(SUBJECT / "capture.py")
    assert data["design_sha256"] == REGISTERED["plan.md"]
    older = read(OLD / "manifest.json")
    for field in ("model", "revision", "model_files", "text_sha256", "text_sources_sha256",
                  "layers", "kv_group", "query_heads", "native_group_size", "head_dimension",
                  "dtype", "attention_implementation", "device", "threads", "seed",
                  "training", "python", "platform", "versions", "torch_cpu_capability", "rotary_source_sha256"):
        assert data[field] == older[field], field
    assert data["model"] == "Qwen/Qwen3-0.6B" and data["revision"] == REV
    assert data["layers"] == list(LAYERS) and data["kv_group"] == 0 and data["query_heads"] == [0,1]
    assert data["head_dimension"] == D and data["native_group_size"] == 2
    return data


def arrays(data, layer, old=False):
    root = OLD if old else CAP
    name = f"layer-{layer:02}.npz"
    rec = data["captures"][name]
    assert (root / name).stat().st_size == rec["bytes"]
    assert file_hash(root / name) == rec["file_sha256"]
    positions = POSITIONS[:4] if old else POSITIONS
    n = positions[-1]+1
    dims = {"key_words": (n,D), "value_words": (n,D),
            "query_words": (len(positions),2,D), "query_positions": (len(positions),)}
    with np.load(root / name, allow_pickle=False) as z:
        assert set(z.files) == set(rec["arrays"]) == set(dims)
        loaded = {k:z[k] for k in dims}
    for key, a in loaded.items():
        attr = rec["arrays"][key]
        assert a.shape == dims[key] == tuple(attr["shape"])
        assert a.dtype.str == ("<u4" if key=="query_positions" else "<u2")
        assert a.flags.c_contiguous and str(a.dtype) == attr["dtype"] and sha(a.tobytes()) == attr["sha256"]
        if key != "query_positions":
            assert not np.any((a & 0x7f80) == 0x7f80)
    assert loaded["query_positions"].tolist() == list(positions)
    return loaded
