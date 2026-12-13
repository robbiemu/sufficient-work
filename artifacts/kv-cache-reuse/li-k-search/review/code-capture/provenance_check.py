"""Verify the source, source-only producer diff and within-session hash links.

Pass --upstream SNAPSHOT RECEIPT to also verify the official CPython tag and
Qwen checkpoint file metadata. The ordinary provenance output is reproducible offline.
"""

import argparse
import base64
from datetime import datetime
from hashlib import file_digest, sha1, sha256
import json
from pathlib import Path
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
ROOT = SEARCH.parents[2]
CODE = SEARCH / "aggregate-native"
METHOD = SEARCH / "aggregate-mass"
PRIOR = SEARCH / "heldout-native"
DEVELOPMENT = SEARCH / "native-screen"
SOURCES = ("Lib/ast.py", "Lib/asyncio/base_events.py", "LICENSE")
TAG = "v3.12.0"
TAG_OBJECT = "0fb6e700c2f94ae0717ee1be7d4e50b2dd480d14"
COMMIT = "0fb18b02c8ad56299d6a2910be0bab8ad601ef24"
RAW = f"https://raw.githubusercontent.com/python/cpython/{TAG}/"
API = "https://api.github.com/repos/python/cpython"
FIXED = {
    "design.md": "412a725868f7a3613872e6aa1e74fbeb6dd61150732f2db4b058e5ad8af2e43c",
    "capture/manifest.json": "41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0",
    "INPUTS-SHA256SUMS": "140f8e5c99ee5ed74974ed29cc3a6832f4bb6239b84a4fa38d2aec54c94227f2",
}
PRIOR_REVIEW = "7c3abc502329439eb4185e925e6f398ad5c4de678d1a156fb9e006e173302159"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def manifest_entries(path, path_base):
    seen = {}
    for line in path.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert name not in seen and len(expected) == 64
        assert digest(path_base / name) == expected, name
        seen[name] = expected
    assert seen
    return seen


def read_json(path):
    return json.loads(path.read_bytes())


def file_sources():
    capture = CODE / "capture"
    manifest = read_json(capture / "manifest.json")
    record = read_json(capture / "text-sources.json")
    assert digest(capture / "text-sources.json") == manifest["text_sources_sha256"]
    assert manifest["text_url"] == f"https://github.com/python/cpython/tree/{TAG}/Lib"
    assert record["source_order"] == list(SOURCES[:2])
    assert [s["path"] for s in record["sources"]] == list(SOURCES)
    assert record["license"] == "CPython upstream LICENSE retained in sources/LICENSE"
    sources = []
    for name, entry in zip(SOURCES, record["sources"], strict=True):
        raw = (capture / "sources" / name).read_bytes()
        raw.decode("utf-8")
        physical = {"path": name, "url": RAW + name, "bytes": len(raw),
                    "sha256": sha256(raw).hexdigest()}
        assert entry == physical
        git_header = f"blob {len(raw)}\0".encode("ascii")
        sources.append(dict(physical, git_blob_sha1=sha1(git_header + raw).hexdigest()))
    combined = capture / "cpython-v3.12.0.txt"
    assert record["combined_sha256"] == manifest["text_sha256"] == digest(combined)
    assert record["combined_bytes"] == combined.stat().st_size
    return sources


def replaced(raw, changes):
    for previous, replacement in changes:
        assert raw.count(previous) == 1
        raw = raw.replace(previous, replacement)
    return raw


def producer_chain():
    first = (DEVELOPMENT / "capture.py").read_bytes()
    prior = (PRIOR / "capture.py").read_bytes()
    code = (CODE / "capture.py").read_bytes()
    assert replaced(first, (
        (b"Capture the preregistered, separate CPU BF16 decoder screen.",
         b"Capture the separately planned held-out-text CPU BF16 decoder screen."),
        (b"https://www.gutenberg.org/ebooks/11.txt.utf-8",
         b"https://www.gutenberg.org/ebooks/1661.txt.utf-8"),
        (b"gutenberg-11.txt", b"gutenberg-1661.txt"),
    )) == prior
    assert replaced(prior, (
        (b"Capture the separately planned held-out-text CPU BF16 decoder screen.",
         b"Capture the separately planned code-text CPU BF16 decoder screen."),
        (b"https://www.gutenberg.org/ebooks/1661.txt.utf-8",
         b"https://github.com/python/cpython/tree/v3.12.0/Lib"),
        (b'gutenberg-1661.txt', b'cpython-v3.12.0.txt'),
        (b"        with urllib.request.urlopen(TEXT_URL, timeout=60) as response:\n"
         b"            text_path.write_bytes(response.read())",
         b'        raise RuntimeError("Run prepare_inputs.py before this fixed code-text capture")'),
        (b'        "input_ids_sha256": sha(args.output / "input-ids.npy"),',
         b'        "text_sources_sha256": sha(args.output / "text-sources.json"),\n'
         b'        "input_ids_sha256": sha(args.output / "input-ids.npy"),'),
    )) == code
    return {p.name: digest(p / "capture.py") for p in (DEVELOPMENT, PRIOR, CODE)}


def check_protocol():
    assert {name: digest(CODE / name) for name in FIXED} == FIXED
    assert digest(HERE.parent / "heldout-capture" / "SHA256SUMS") == PRIOR_REVIEW
    review_inputs = manifest_entries(HERE / "inputs.sha256", ROOT)
    sealed = manifest_entries(CODE / "INPUTS-SHA256SUMS", ROOT)
    result_files = manifest_entries(CODE / "RESULTS-SHA256SUMS", ROOT)
    prior_review = HERE.parent / "heldout-capture"
    prior_review_files = manifest_entries(prior_review / "SHA256SUMS", prior_review)
    freeze = read_json(CODE / "capture-freeze.json")
    register = read_json(CODE / "reader-registration.json")
    start = read_json(CODE / "execution-start.json")
    complete = read_json(CODE / "execution-complete.json")
    assert freeze["files"] == {f: digest(CODE / f) for f in ("design.md", "prepare_inputs.py", "capture.py")}
    assert freeze["source_capture"] == digest(PRIOR / "capture.py")
    assert register["capture_freeze_sha256"] == digest(CODE / "capture-freeze.json")
    assert register["plan_sha256"] == freeze["files"]["design.md"]
    assert register["producer_sha256"] == freeze["files"]["capture.py"]
    assert register["secondary_plan_sha256"] == digest(CODE / "secondary-plan.md")
    assert register["text_source_manifest_sha256"] == digest(CODE / "capture/text-sources.json")
    assert register["new_panel_outcomes_inspected"] is False
    method_manifests = {}
    for policy in ("primary", "sensitivity"):
        filename = f"{policy}-policy.sha256"
        entry = f"{policy}_policy_sha256"
        assert register[entry] == start[entry] == digest(METHOD / filename)
    for filename in ("primary-policy.sha256", "sensitivity-policy.sha256", "inputs.sha256",
                     "registration.sha256", "sensitivity-registration.sha256",
                     "primary-evidence.sha256", "sensitivity-evidence.sha256"):
        method_manifests[filename] = len(manifest_entries(METHOD / filename, METHOD))
    freeze_panel = SEARCH / "local-envelope" / "frozen-panel.sha256"
    method_manifests["../local-envelope/frozen-panel.sha256"] = len(manifest_entries(freeze_panel, ROOT))
    assert start["registration_sha256"] == digest(CODE / "reader-registration.json")
    assert start["capture_manifest_sha256"] == complete["capture_manifest_sha256"] == FIXED["capture/manifest.json"]
    assert start["all_policy_and_dependency_hashes_verified_before_reader_execution"] is True
    assert start["capture_metadata_matches_prior_checkpoint_runtime"] is True
    assert start["layers"] == complete["layers"] == [0, 13, 27] and start["suite"] == "both"
    assert complete["results_manifest_sha256"] == digest(CODE / "RESULTS-SHA256SUMS")
    assert complete["inputs_manifest_sha256"] == digest(CODE / "INPUTS-SHA256SUMS")
    assert complete["payloads"] == len(result_files) == 15
    assert complete["primary_and_sensitivity_return_codes"] == [0, 0, 0]
    assert complete["all_calls_reported"] is True and complete["source_changes_during_new_text_evaluation"] is False
    times = {label: obj[key] for label, obj, key in (
        ("capture_freeze", freeze, "registered_at_utc"),
        ("primary_and_secondary_reader_registration", register, "registered_at_utc"),
        ("reader_execution_start", start, "started_at_utc"),
        ("reader_execution_complete", complete, "completed_at_utc"))}
    stamps = [datetime.fromisoformat(t) for t in times.values()]
    assert all(s.utcoffset().total_seconds() == 0 for s in stamps)
    assert all(a < b for a, b in zip(stamps, stamps[1:]))
    return {
        "protocol_seals": FIXED, "prior_independent_review_manifest_sha256": PRIOR_REVIEW,
        "review_inputs_sha256": digest(HERE / "inputs.sha256"), "review_input_paths_verified": len(review_inputs),
        "prior_independent_review_files_verified": len(prior_review_files),
        "postrun_inputs_manifest_paths_verified": len(sealed), "result_payload_hashes_verified": len(result_files),
        "method_manifest_entry_counts_verified": method_manifests,
        "primary_policy_sha256": register["primary_policy_sha256"],
        "sensitivity_policy_sha256": register["sensitivity_policy_sha256"],
        "protocol_file_sha256": {f: digest(CODE / f) for f in (
            "capture-freeze.json", "reader-registration.json", "execution-start.json", "execution-complete.json")},
        "recorded_session_times_utc": times,
    }


def prior_model_and_schedule():
    keys = ("model", "revision", "model_files", "layers", "kv_group", "query_heads",
            "native_group_size", "head_dimension", "dtype", "attention_implementation", "device",
            "threads", "seed", "training", "python", "platform", "versions", "torch_cpu_capability",
            "rotary_source_sha256", "key_and_value_cache_word_equality")
    current = read_json(CODE / "capture/manifest.json")
    for base in (DEVELOPMENT, PRIOR, CODE):
        other = read_json(base / "capture/manifest.json")
        assert all(current[k] == other[k] for k in keys)
        assert [(s["position_after"], s["step_length"]) for s in current["steps"]] == [
            (s["position_after"], s["step_length"]) for s in other["steps"]]
        assert other["capture_script_sha256"] == digest(base / "capture.py")
        assert other["design_sha256"] == digest(base / "design.md")
        assert other["input_ids_sha256"] == digest(base / "capture/input-ids.npy")
    assert (current["layers"], current["kv_group"], current["query_heads"], current["native_group_size"],
            current["head_dimension"]) == ([0, 13, 27], 0, [0, 1], 2, 128)
    return {"metadata_fields_compared_on_all_three_panels": list(keys),
            "batch_ends_and_sizes_match_all_three_panels": True}


def fetch(url):
    request = Request(url, headers={"User-Agent": "sufficient-work-capture-provenance"})
    with urlopen(request, timeout=40) as response:
        return response.read()


def checkpoint_upstream(snapshot):
    manifest = read_json(CODE / "capture/manifest.json")
    revision = manifest["revision"]
    model = manifest["model"]
    assert snapshot.name == revision
    url = f"https://huggingface.co/api/models/{model}/revision/{revision}?blobs=true"
    public = json.loads(fetch(url))
    assert public["id"] == model and public["sha"] == revision
    entries = {item["rfilename"]: item for item in public["siblings"]}
    checked = {}
    for name, expected in manifest["model_files"].items():
        path = snapshot / name
        item = entries[name]
        size = path.stat().st_size
        assert size == item["size"] and digest(path) == expected
        info = {"bytes": size, "local_sha256": expected}
        if item.get("lfs"):
            assert item["lfs"]["size"] == size and item["lfs"]["sha256"] == expected
            info["official_lfs_sha256"] = expected
        else:
            git_id = sha1(f"blob {size}\0".encode("ascii") + path.read_bytes()).hexdigest()
            assert item["blobId"] == git_id
            info["official_git_blob_sha1"] = git_id
        checked[name] = info
    assert len(checked) == 9
    return {"official_revision_url": url, "model": model, "commit": revision, "snapshot_files": checked}


def upstream(sources, snapshot):
    ref = json.loads(fetch(f"{API}/git/ref/tags/{TAG}"))
    assert ref["ref"] == f"refs/tags/{TAG}"
    assert ref["object"]["type"] == "tag" and ref["object"]["sha"] == TAG_OBJECT
    tag = json.loads(fetch(f"{API}/git/tags/{TAG_OBJECT}"))
    assert tag["sha"] == TAG_OBJECT and tag["tag"] == TAG
    assert tag["object"]["type"] == "commit" and tag["object"]["sha"] == COMMIT
    commit = json.loads(fetch(f"{API}/git/commits/{COMMIT}"))
    assert commit["sha"] == COMMIT
    matches = []
    for entry in sources:
        name = entry["path"]
        local = (CODE / "capture/sources" / name).read_bytes()
        contents_url = f"{API}/contents/{name}?ref={COMMIT}"
        contents = json.loads(fetch(contents_url))
        assert contents["type"] == "file" and contents["path"] == name
        assert contents["sha"] == entry["git_blob_sha1"] and contents["encoding"] == "base64"
        assert base64.b64decode(contents["content"]) == local
        assert fetch(entry["url"]) == local
        matches.append(dict(entry, official_commit_contents_url=contents_url,
                            tag_bytes_and_commit_blob_match_archive=True))
    return {"CPython": {"official_tag_ref_url": f"{API}/git/ref/tags/{TAG}", "tag": TAG,
                        "annotated_tag_object_sha1": TAG_OBJECT, "peeled_commit_sha1": COMMIT,
                        "commit_root_tree_sha1": commit["tree"]["sha"], "sources": matches},
            "Qwen": checkpoint_upstream(snapshot)}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this audit with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--upstream", nargs=2, type=Path, metavar=("SNAPSHOT", "RECEIPT"))
    args = parser.parse_args()
    sources = file_sources()
    report = dict(check_protocol(), source_files=sources, source_only_producer_chain=producer_chain(),
                  prior_capture_comparison=prior_model_and_schedule())
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    if args.upstream:
        snapshot, output = args.upstream
        output.write_text(json.dumps(upstream(sources, snapshot), indent=2) + "\n")
