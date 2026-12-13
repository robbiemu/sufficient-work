"""Check target manifests, native tensor storage, key-only SVDs and full reader replays."""
import argparse
import ast
from collections import Counter
from hashlib import file_digest, sha256
import json
from math import prod
from pathlib import Path
import struct

import numpy as np

from projection_check import SCREEN, physical


HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def entries(manifest):
    result = {}
    for line in manifest.read_text().splitlines():
        word, name = line.split("  ", 1)
        assert name not in result
        result[name] = word
    return result


def observer_dispatch(path):
    # Exercise only the actual conditional that decides which prior output is
    # passed to the observer. The native panel covers the both-dense case.
    tree = ast.parse(path.read_text())
    matches = [node for node in ast.walk(tree) if isinstance(node, ast.If) and
               len(node.body) == 1 and isinstance(node.body[0], ast.Assign) and
               ast.unparse(node.body[0].targets[0]) == "previous['dense_observer']"]
    assert len(matches) == 1
    code = compile(ast.Module(body=matches, type_ignores=[]), str(path), "exec")
    vectors = [np.zeros(128, dtype="<u4") for _ in range(3)]
    vectors[1][0] = 0x3f800000
    vectors[2][0] = 0x40000000
    result = {}
    for label, new, old in (("all_equal", 0, 0), ("new_dense_old_different", 0, 1),
                            ("all_distinct", 2, 1), ("only_previous_dense", 2, 0)):
        state = {"previous": {}, "sha256": sha256, "prefix": None, "q": None,
                 "dense_hash": sha256(vectors[0].tobytes()).hexdigest(),
                 "words": vectors[new], "old_words": vectors[old], "dense_words": vectors[0],
                 "audit": lambda p, q, v: sha256(v.tobytes()).hexdigest()}
        exec(code, state)
        result[label] = state["previous"].get("dense_observer")
    return result


def run(snapshot, replays):
    original = HERE / "original/SHA256SUMS"
    current = SCREEN / "SHA256SUMS"
    assert digest(original) == "33f6f16d45f13a78c77abbd140f6a3b8436867096cea15f2fb654db9c79e81bf"
    old, new = entries(original), entries(current)
    assert old.keys() == new.keys() and len(old) == 36
    for name, old_hash in old.items():
        old_path = HERE / "original" / name if name in ("README.md", "readers.py") else SCREEN / name
        assert digest(old_path) == old_hash and digest(SCREEN / name) == new[name]
    changed = sorted(k for k in old if old[k] != new[k])
    assert changed == ["README.md", "readers.py"]
    intermediate = original.read_bytes().replace(old["README.md"].encode(), new["README.md"].encode())
    intermediate_hash = sha256(intermediate).hexdigest()
    assert intermediate_hash == "fce4c9e18d5ac7fa7952a2233b1b610505d14460ac17338a9c7c0604b55fd3db"
    assert digest(current) == "5d041ae9a5afc895d60fea7b49ec97e28fb0699c264721fafb4d20cd65af77d2"
    before = observer_dispatch(HERE / "original/readers.py")
    after = observer_dispatch(SCREEN / "readers.py")
    dense_word = sha256(bytes(512)).hexdigest()
    previous_word = sha256(struct.pack("<I", 0x3f800000) + bytes(508)).hexdigest()
    assert before == {"all_equal": None, "new_dense_old_different": None,
                      "all_distinct": dense_word, "only_previous_dense": dense_word}
    assert after == {"all_equal": None, "new_dense_old_different": previous_word,
                     "all_distinct": previous_word, "only_previous_dense": None}
    dependencies = entries(SCREEN / "dependencies.sha256")
    repo = SCREEN.parents[3]
    for name, expected in dependencies.items():
        assert digest(repo / name) == expected
    extra = ("artifacts/kv-cache-reuse/li-k-search/review/robust-order/backing.py",
             "artifacts/kv-cache-reuse/li-k-search/robust-order/panel.py")
    manifest = json.loads((SCREEN / "capture/manifest.json").read_text())
    assert digest(SCREEN / "capture/manifest.json") == "a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686"
    assert digest(SCREEN / "capture.py") == manifest["capture_script_sha256"]
    assert digest(SCREEN / "design.md") == manifest["design_sha256"]
    assert digest(SCREEN / "capture/gutenberg-11.txt") == manifest["text_sha256"]
    assert digest(SCREEN / "capture/input-ids.npy") == manifest["input_ids_sha256"]
    weights = snapshot / "model.safetensors"
    assert digest(weights) == manifest["model_files"][weights.name]
    with weights.open("rb") as stream:
        header = json.loads(stream.read(struct.unpack("<Q", stream.read(8))[0]))
    header.pop("__metadata__", None)
    types = Counter(row["dtype"] for row in header.values())
    assert types == {"BF16": 311}
    elements = sum(prod(row["shape"]) for row in header.values())
    assert all(row["data_offsets"][1] - row["data_offsets"][0] == 2 * prod(row["shape"]) for row in header.values())
    replay_hashes = {}
    for name in [f"{family}-{layer:02}.json" for family in ("reader", "fixed-projection")
                 for layer in (0, 13, 27)] + ["exploratory-chi2.json"]:
        replay_hashes[name] = digest(replays / name)
        assert replay_hashes[name] == digest(SCREEN / "receipts" / name)
    bases = {}
    for lname, expected in manifest["captures"].items():
        path = SCREEN / "capture" / lname
        assert digest(path) == expected["file_sha256"]
        with np.load(path, allow_pickle=False) as z:
            assert set(z.files) == set(expected["arrays"])
            for name, desc in expected["arrays"].items():
                a = z[name]
                assert list(a.shape) == desc["shape"] and str(a.dtype) == desc["dtype"]
                assert sha256(a.tobytes()).hexdigest() == desc["sha256"]
            keys = physical(z["key_words"])
            for pos in z["query_positions"]:
                n = int(pos) + 1
                block = keys[:n]
                _, _, vt = np.linalg.svd(block - block.mean(axis=0), full_matrices=False)
                bname = f"basis-{lname[6:8]}-{n}.npy"
                stored = np.load(SCREEN / "bases" / bname, allow_pickle=False)
                assert np.array_equal(vt.T.view(np.uint64), stored.view(np.uint64))
                bases[bname] = sha256(vt.T.tobytes()).hexdigest()
    size = lambda name: (HERE / "original" / name if name in ("README.md", "readers.py") else SCREEN / name).stat().st_size
    return {"review_checkout": "b3a6ba60f6f811e4a20c93291d3d989868f46d88",
            "original_native_screen_SHA256SUMS": digest(original), "original_target_files": len(old),
            "original_target_bytes": sum(size(name) for name in old),
            "readme_only_amendment_SHA256SUMS": intermediate_hash,
            "checked_native_screen_SHA256SUMS": digest(current), "amended_files": changed,
            "original_readme_sha256": old["README.md"], "checked_readme_sha256": new["README.md"],
            "original_reader_sha256": old["readers.py"], "checked_reader_sha256": new["readers.py"],
            "observer_dispatch_control": {"dense_control_sha256": dense_word, "previous_control_sha256": previous_word,
                                          "original_attached_audit_output": before, "corrected_attached_audit_output": after},
            "design_sha256": manifest["design_sha256"],
            "capture_manifest_sha256": digest(SCREEN / "capture/manifest.json"),
            "dependencies_sha256": digest(SCREEN / "dependencies.sha256"),
            "review_reused_code": {name: digest(repo / name) for name in extra},
            "snapshot_revision": snapshot.name, "stored_weight_file_B": weights.stat().st_size,
            "stored_tensor_dtypes": types, "stored_tensor_elements": elements,
            "unmodified_replay_sha256": replay_hashes, "refit_key_only_basis_C_order_sha256": bases}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("snapshot", type=Path)
    ap.add_argument("replays", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    args.output.write_text(json.dumps(run(args.snapshot, args.replays), indent=2) + "\n")
