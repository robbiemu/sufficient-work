"""Registered schedule, archive verifier and previous-capture prefix checks."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent
OLD_CAPTURE = SEARCH / "aggregate-native" / "capture"
OLD_MANIFEST = "41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0"
LAYERS = (0, 13, 27)
POSITIONS = (4096, 4097, *range(16384, 16400))
TOKENS = POSITIONS[-1] + 1
KINDS = ("mass_1_over_40", "RMS_value")
ARMS = ("cap", "chord", "quadratic")
ROW = 256
LINE = 128
LEAF = 128


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_json(path):
    return json.loads(Path(path).read_bytes())


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def validate(capture, expected, layer, positions=POSITIONS):
    if not __debug__:
        raise RuntimeError("This run requires all arithmetic assertions.")
    if len(expected) != 64 or file_sha(capture / "manifest.json") != expected:
        raise ValueError("The required capture-manifest SHA-256 does not match.")
    if tuple(sorted(set(positions))) != tuple(positions) or not positions or min(positions) < 0:
        raise ValueError("Expected distinct increasing nonnegative query positions.")
    if layer not in LAYERS:
        raise ValueError("Unregistered layer.")
    original = load_json(OLD_CAPTURE / "manifest.json")
    assert file_sha(OLD_CAPTURE / "manifest.json") == OLD_MANIFEST
    manifest = load_json(capture / "manifest.json")
    for name in ("model", "revision", "model_files", "text_sha256", "text_sources_sha256",
                 "layers", "kv_group", "query_heads", "native_group_size", "head_dimension",
                 "dtype", "attention_implementation", "device", "threads", "seed", "training",
                 "python", "versions", "torch_cpu_capability", "rotary_source_sha256"):
        assert manifest[name] == original[name], name
    assert manifest["design_sha256"] == file_sha(HERE / "plan.md")
    assert manifest["capture_script_sha256"] == file_sha(HERE / "capture.py")
    assert manifest["previous_manifest_sha256"] == OLD_MANIFEST
    assert file_sha(OLD_CAPTURE / "cpython-v3.12.0.txt") == manifest["text_sha256"]
    assert file_sha(OLD_CAPTURE / "text-sources.json") == manifest["text_sources_sha256"]
    total = positions[-1] + 1
    ids = np.load(capture / "input-ids.npy", allow_pickle=False)
    assert ids.dtype.str == "<u4" and ids.shape == (total,)
    assert file_sha(capture / "input-ids.npy") == manifest["input_ids_sha256"]
    end = 0
    for event in manifest["steps"]:
        next_stop = next((i for i in positions if i > end), total)
        length = 1 if end in positions else min(1024, next_stop - end)
        assert length > 0 and event["step_length"] == length
        end += length
        assert event["position_after"] == end
    assert end == total
    name = f"layer-{layer:02}.npz"
    claimed = manifest["captures"][name]
    assert file_sha(capture / name) == claimed["file_sha256"]
    assert (capture / name).stat().st_size == claimed["bytes"]
    shapes = {"key_words": (total, 128), "value_words": (total, 128),
              "query_words": (len(positions), 2, 128), "query_positions": (len(positions),)}
    with np.load(capture / name, allow_pickle=False) as archive:
        assert set(archive.files) == set(shapes) == set(claimed["arrays"])
        arrays = {key: archive[key] for key in shapes}
    for key, array in arrays.items():
        record = claimed["arrays"][key]
        assert array.shape == shapes[key] == tuple(record["shape"])
        assert array.dtype.str == ("<u4" if key == "query_positions" else "<u2")
        assert str(array.dtype) == record["dtype"] and array.flags.c_contiguous
        assert digest(array.tobytes()) == record["sha256"]
        if key != "query_positions":
            assert not np.any((array & 0x7f80) == 0x7f80)
    assert tuple(map(int, arrays["query_positions"])) == tuple(positions)
    return arrays, claimed["file_sha256"]


def overlap(capture, expected):
    old = load_json(OLD_CAPTURE / "manifest.json")
    previous_ids = np.load(OLD_CAPTURE / "input-ids.npy", allow_pickle=False)
    assert file_sha(OLD_CAPTURE / "input-ids.npy") == old["input_ids_sha256"]
    ids = np.load(capture / "input-ids.npy", allow_pickle=False)
    out = {"previous_manifest_sha256": OLD_MANIFEST, "new_manifest_sha256": expected,
           "overlap_token_count": len(previous_ids),
           "unequal_overlapping_token_ids": int(np.count_nonzero(ids[:len(previous_ids)] != previous_ids)),
           "prefixes": []}
    equal = out["unequal_overlapping_token_ids"] == 0
    for layer in LAYERS:
        arrays, _ = validate(capture, expected, layer)
        name = f"layer-{layer:02}.npz"
        assert file_sha(OLD_CAPTURE / name) == old["captures"][name]["file_sha256"]
        with np.load(OLD_CAPTURE / name, allow_pickle=False) as archive:
            for j, p in enumerate(archive["query_positions"]):
                p = int(p)
                i = POSITIONS.index(p)
                result = {"layer": layer, "position": p}
                for key in ("key_words", "value_words", "query_words"):
                    before = archive[key][j] if key == "query_words" else archive[key][:p+1]
                    after = arrays[key][i] if key == "query_words" else arrays[key][:p+1]
                    diff = np.flatnonzero(before.ravel() != after.ravel())
                    result[key] = {"words": before.size, "unequal_words": len(diff),
                                   "first_unequal_flat_index": int(diff[0]) if len(diff) else None,
                                   "previous_sha256": digest(before.tobytes()), "new_sha256": digest(after.tobytes())}
                    equal &= not len(diff)
                out["prefixes"].append(result)
    out["all_overlapping_words_and_token_ids_identical"] = bool(equal)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture", type=Path, required=True)
    ap.add_argument("--manifest-sha256", required=True)
    ap.add_argument("--output", type=Path, required=True)
    a = ap.parse_args()
    save(a.output, overlap(a.capture, a.manifest_sha256))
