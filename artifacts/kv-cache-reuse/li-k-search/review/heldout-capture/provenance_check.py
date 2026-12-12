"""Check the pinned capture inputs, producer diff, archives and model header offline."""
import argparse
from difflib import SequenceMatcher
from hashlib import file_digest, sha256
import json
from math import prod
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
REPO = SEARCH.parents[2]
OLD = SEARCH / "native-screen"
NEW = SEARCH / "heldout-native"
FREEZE = SEARCH / "local-envelope" / "frozen-panel.sha256"
SNAPSHOT_REVISION = "c1899de289a04d12100db370d81485cdf75e47ca"
LAYERS = (0, 13, 27)
POSITIONS = [4096, 4097, 16384, 16385]
FIXED = {"reader_freeze": "a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5",
         "design": "14bea2e3dfee9de023c835a612deb68351a1302dac3c682139367c7f1e4eec60",
         "producer": "6ce229db466a072f3946b25bc04cc63e553ab0c119874a172915933a8e738cf7",
         "capture_manifest": "82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536",
         "old_capture_manifest": "a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686"}


def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def check_list(path):
    checked = {}
    for line in path.read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert name not in checked and file_hash(REPO / name) == digest
        checked[name] = digest
    return checked


def producer_diff():
    changes = (
        (b"Capture the preregistered, separate CPU BF16 decoder screen.",
         b"Capture the separately planned held-out-text CPU BF16 decoder screen."),
        (b"https://www.gutenberg.org/ebooks/11.txt.utf-8",
         b"https://www.gutenberg.org/ebooks/1661.txt.utf-8"),
        (b"gutenberg-11.txt", b"gutenberg-1661.txt"),
    )
    old = (OLD / "capture.py").read_bytes()
    edited = old
    for was, now in changes:
        assert edited.count(was) == 1
        edited = edited.replace(was, now)
    new = (NEW / "capture.py").read_bytes()
    assert edited == new
    lines = [i for i, (a, b) in enumerate(
        zip(old.splitlines(keepends=True), new.splitlines(keepends=True), strict=True), 1) if a != b]
    assert len(lines) == 3
    return lines


def check_archive(capture, name, descriptor):
    path = capture / name
    assert path.stat().st_size == descriptor["bytes"] and file_hash(path) == descriptor["file_sha256"]
    layout = {"key_words": ("<u2", (16386, 128)), "value_words": ("<u2", (16386, 128)),
              "query_words": ("<u2", (4, 2, 128)), "query_positions": ("<u4", (4,))}
    with np.load(path, allow_pickle=False) as data:
        assert set(data.files) == set(descriptor["arrays"]) == set(layout)
        arrays = {field: data[field] for field in layout}
    for field, a in arrays.items():
        expected = descriptor["arrays"][field]
        assert a.flags.c_contiguous and (a.dtype.str, a.shape) == layout[field]
        assert list(a.shape) == expected["shape"] and str(a.dtype) == expected["dtype"]
        assert sha256(a.tobytes()).hexdigest() == expected["sha256"]
        if field.endswith("_words"):
            assert np.all(a & 0x7f80 != 0x7f80)
    assert arrays["query_positions"].tolist() == POSITIONS
    return arrays


def check_model_header(path):
    with path.open("rb") as stream:
        length = int.from_bytes(stream.read(8), "little")
        header = json.loads(stream.read(length))
    header.pop("__metadata__", None)
    spans = []
    total_words = 0
    for tensor in header.values():
        first, last = tensor["data_offsets"]
        count = prod(tensor["shape"])
        assert tensor["dtype"] == "BF16" and last - first == 2 * count
        spans.append((first, last))
        total_words += count
    spans.sort()
    assert spans[0][0] == 0 and all(a[1] == b[0] for a, b in zip(spans, spans[1:]))
    assert 8 + length + spans[-1][1] == path.stat().st_size
    return {"bytes": path.stat().st_size, "BF16_tensors": len(spans), "stored_BF16_words": total_words}


def run(snapshot):
    input_files = check_list(HERE / "inputs.sha256")
    fixed_paths = {"reader_freeze": FREEZE, "design": NEW / "design.md",
                   "producer": NEW / "capture.py", "capture_manifest": NEW / "capture/manifest.json",
                   "old_capture_manifest": OLD / "capture/manifest.json"}
    assert {key: file_hash(path) for key, path in fixed_paths.items()} == FIXED
    freeze_entries = check_list(FREEZE)
    execution = json.loads((NEW / "execution.json").read_text())
    assert execution["frozen_panel_manifest_sha256"] == FIXED["reader_freeze"]
    assert execution["capture_manifest_sha256"] == FIXED["capture_manifest"]
    assert execution["freeze_verified_before_all_reader_invocations"] is True
    assert execution["layers"] == list(LAYERS)
    old = json.loads((OLD / "capture/manifest.json").read_text())
    new = json.loads((NEW / "capture/manifest.json").read_text())
    for key in ("model", "revision", "model_files", "layers", "kv_group", "query_heads",
                "native_group_size", "head_dimension", "dtype", "attention_implementation",
                "device", "threads", "seed", "training", "python", "platform", "versions",
                "torch_cpu_capability", "rotary_source_sha256"):
        assert old[key] == new[key]
    expected = {"model": "Qwen/Qwen3-0.6B", "revision": SNAPSHOT_REVISION, "layers": list(LAYERS),
                "kv_group": 0, "query_heads": [0, 1], "native_group_size": 2, "head_dimension": 128,
                "dtype": "bfloat16", "attention_implementation": "sdpa", "device": "cpu",
                "threads": 4, "seed": 0, "training": False}
    assert all(new[k] == v for k, v in expected.items())
    assert [(s["position_after"], s["step_length"]) for s in new["steps"]] == [
        (s["position_after"], s["step_length"]) for s in old["steps"]]
    texts = {}
    for base, book, title, manifest in (
            (OLD, 11, "Alice's Adventures in Wonderland", old),
            (NEW, 1661, "The Adventures of Sherlock Holmes", new)):
        text = base / "capture" / f"gutenberg-{book}.txt"
        raw = text.read_bytes()
        decoded = text.read_text(encoding="utf-8")
        assert raw.replace(b"\r\n", b"\n").decode("utf-8") == decoded
        assert f"Title: {title}" in decoded and f"[eBook #{book}]" in decoded
        assert manifest["text_url"] == f"https://www.gutenberg.org/ebooks/{book}.txt.utf-8"
        assert file_hash(text) == manifest["text_sha256"]
        assert file_hash(base / "capture/input-ids.npy") == manifest["input_ids_sha256"]
        assert file_hash(base / "capture.py") == manifest["capture_script_sha256"]
        assert file_hash(base / "design.md") == manifest["design_sha256"]
        texts[title] = {"raw_bytes": len(raw), "raw_sha256": manifest["text_sha256"],
                        "CRLF_pairs": raw.count(b"\r\n"),
                        "tokenizer_string_UTF8_sha256": sha256(decoded.encode("utf-8")).hexdigest()}
    assert snapshot.name == SNAPSHOT_REVISION and len(new["model_files"]) == 9
    assert {p.name: file_hash(p) for p in snapshot.iterdir() if p.is_file()} == new["model_files"]
    old_ids = np.load(OLD / "capture/input-ids.npy", allow_pickle=False).tolist()
    new_ids = np.load(NEW / "capture/input-ids.npy", allow_pickle=False).tolist()
    shared = SequenceMatcher(None, old_ids, new_ids, autojunk=False).find_longest_match()
    assert old_ids[shared.a:shared.a + shared.size] == new_ids[shared.b:shared.b + shared.size]
    words = {}
    for layer in LAYERS:
        name = f"layer-{layer:02}.npz"
        old_arrays = check_archive(OLD / "capture", name, old["captures"][name])
        new_arrays = check_archive(NEW / "capture", name, new["captures"][name])
        words[name] = {
            "same_aligned_K_rows": int(np.sum(np.all(old_arrays["key_words"] == new_arrays["key_words"], axis=-1))),
            "same_aligned_V_rows": int(np.sum(np.all(old_arrays["value_words"] == new_arrays["value_words"], axis=-1))),
            "same_aligned_full_query_vectors": int(np.sum(np.all(
                old_arrays["query_words"] == new_arrays["query_words"], axis=-1))),
            "possible_aligned_K_or_V_rows": 16386, "possible_query_vectors": 8,
            "heldout_archive_sha256": new["captures"][name]["file_sha256"],
        }
    return {"review_base_commit": "84dc3ffb9df67e4bdc0b21b729fc7ca4d601b026",
            "review_input_manifest_sha256": file_hash(HERE / "inputs.sha256"),
            "listed_review_inputs_verified": len(input_files), "assigned_digests": FIXED,
            "current_reader_freeze_entries_verified": len(freeze_entries),
            "execution_json_sha256": file_hash(NEW / "execution.json"),
            "execution_json_records_pre_reader_freeze_verification": True,
            "producer_changed_line_numbers": producer_diff(),
            "prior_independent_SDPA_checker_sha256": file_hash(SEARCH / "review/native-screen/capture_check.py"),
            "model_files_checked": len(new["model_files"]), "weight_sha256": new["model_files"]["model.safetensors"],
            "weight_payload": check_model_header(snapshot / "model.safetensors"),
            "archived_arrays_per_panel": 12, "all_stored_QKV_words_finite": True,
            "source_texts": texts, "longest_shared_contiguous_token_run": {
                "Alice_start": shared.a, "Holmes_start": shared.b, "tokens": shared.size},
            "exact_Alice_Holmes_word_comparison": words}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this audit with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.snapshot), indent=2) + "\n")
