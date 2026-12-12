"""Frozen timeline and exact capture/registration checks."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent
TEXT = SEARCH / "aggregate-native" / "capture"
OLD = SEARCH / "decode-workload" / "capture"
OLD_MANIFEST = "8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913"
OLD_LONG = tuple(range(16384, 16400))
OLD_POINTS = (4096, 4097, *OLD_LONG)
BURSTS = (tuple(range(16439, 16455)), tuple(range(16567, 16583)))
NEW = BURSTS[0] + BURSTS[1]
POSITIONS = OLD_POINTS + NEW
TOKENS = POSITIONS[-1] + 1
LAYERS = (0, 13, 27)
KINDS = ("mass_1_over_40", "RMS_value")
CAP, QUAD, BLOCK, WHOLE, RAW = "cap8", "quadratic", "append_complete_blocks", "whole_prefix_seven", "raw_K"
METHODS = (CAP, QUAD, BLOCK, WHOLE, RAW)
ROUTE = {0: CAP, 13: BLOCK, 27: QUAD}
LINE, LEAF, ROW = 128, 128, 256


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(Path(path).read_bytes())


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def registration():
    if not __debug__:
        raise RuntimeError("Arithmetic assertions must be enabled")
    reg = load(HERE / "registration.json")
    for tag in ("policy", "dependencies"):
        listing = HERE / (tag + ".sha256")
        assert file_sha(listing) == reg[tag + "_sha256"]
        for entry in listing.read_text().splitlines():
            expected, name = entry.split("  ", 1)
            assert file_sha(HERE / name) == expected, name
    return file_sha(HERE / "registration.json")


def arrays(capture, manifest, layer):
    fmt = {"key_words": (TOKENS, 128), "value_words": (TOKENS, 128),
           "query_words": (len(POSITIONS), 2, 128), "query_positions": (len(POSITIONS),)}
    path = capture / f"layer-{layer:02}.npz"
    claim = manifest["captures"][path.name]
    assert file_sha(path) == claim["file_sha256"] and path.stat().st_size == claim["bytes"]
    with np.load(path, allow_pickle=False) as data:
        assert set(data.files) == set(fmt) == set(claim["arrays"])
        arr = {k: data[k] for k in fmt}
    for k, v in arr.items():
        item = claim["arrays"][k]
        assert v.shape == fmt[k] == tuple(item["shape"]) and str(v.dtype) == item["dtype"]
        assert v.dtype.str == ("<u4" if k == "query_positions" else "<u2")
        assert v.flags.c_contiguous and digest(v.tobytes()) == item["sha256"]
        if k != "query_positions":
            assert not np.any((v & 0x7f80) == 0x7f80)
    assert tuple(arr["query_positions"]) == POSITIONS
    return arr


def validate(capture, expected, layer):
    assert file_sha(capture / "manifest.json") == expected
    m, old = load(capture / "manifest.json"), load(OLD / "manifest.json")
    assert file_sha(OLD / "manifest.json") == OLD_MANIFEST
    assert m["previous_manifest_sha256"] == OLD_MANIFEST
    assert m["design_sha256"] == file_sha(HERE / "plan.md")
    assert m["capture_script_sha256"] == file_sha(HERE / "capture_boundary.py")
    assert m["registration_sha256"] == registration()
    for k in ("model", "revision", "model_files", "text_url", "text_sha256", "text_sources_sha256",
              "layers", "kv_group", "query_heads", "native_group_size", "head_dimension", "dtype",
              "attention_implementation", "device", "threads", "seed", "training", "python", "platform",
              "versions", "torch_cpu_capability", "rotary_source_sha256"):
        assert m[k] == old[k], k
    assert m["steps"][:len(old["steps"])] == old["steps"]
    n = 0
    for event in m["steps"]:
        stop = next((p for p in POSITIONS if p > n), TOKENS)
        step = 1 if n in POSITIONS else min(1024, stop-n)
        n += step
        assert step > 0 and event == {"step_length": step, "position_after": n}
    assert n == TOKENS
    ids = np.load(capture / "input-ids.npy", allow_pickle=False)
    assert ids.shape == (TOKENS,) and ids.dtype.str == "<u4"
    assert file_sha(capture / "input-ids.npy") == m["input_ids_sha256"]
    return arrays(capture, m, layer)


def overlap(capture, expected):
    old = load(OLD / "manifest.json")
    old_ids = np.load(OLD / "input-ids.npy", allow_pickle=False)
    assert file_sha(OLD / "input-ids.npy") == old["input_ids_sha256"] and old_ids.shape == (16400,)
    def compare(before, after):
        assert before.shape == after.shape and before.dtype == after.dtype
        mismatch = np.flatnonzero(before.ravel() != after.ravel())
        return {"words": int(before.size), "unequal": int(mismatch.size),
                "old_sha256": digest(before.tobytes()), "new_sha256": digest(after.tobytes()),
                "first_unequal_flat_index": int(mismatch[0]) if len(mismatch) else None}
    ids = compare(old_ids, np.load(capture / "input-ids.npy", allow_pickle=False)[:16400])
    layers = {}
    for layer in LAYERS:
        a = validate(capture, expected, layer)
        path = OLD / f"layer-{layer:02}.npz"
        assert file_sha(path) == old["captures"][path.name]["file_sha256"]
        with np.load(path, allow_pickle=False) as b:
            assert tuple(b["query_positions"]) == OLD_POINTS
            layers[layer] = {k: compare(b[k], a[k][:len(b[k])]) for k in b.files}
    return {"new_manifest_sha256": expected, "old_manifest_sha256": OLD_MANIFEST,
            "tokens": ids, "layers": layers, "verified_prefix_rows": 16400,
            "identical": ids["unequal"] == 0 and all(not v["unequal"] for t in layers.values() for v in t.values())}


def timeline(include_full):
    fine = {j*128+64 for j in range(1, (TOKENS-64)//128+1)}
    full = {j*128 for j in range(1, TOKENS//128+1)} if include_full else set()
    return sorted(fine | full | {p+1 for p in NEW})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capture", type=Path)
    ap.add_argument("manifest_sha256")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    result = overlap(args.capture, args.manifest_sha256)
    save(args.output, result)
    assert result["identical"], "Stored earlier words or tokens differ"
