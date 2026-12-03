#!/usr/bin/env python3
"""Reserve the two published cohorts and derive a disjoint public evaluation cohort."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys
from time import perf_counter

import numpy as np


HERE = Path(__file__).resolve().parent
SCRIPTS = next(path / "scripts" for path in HERE.parents if (path / "scripts" / "capture_hadamard_corpus.py").is_file())
SOURCE_HASHES = {
    "capture_hadamard_corpus.py": "81dd5c29d8d3f53644c466d9419f049d05d74a5648a35c519bebbd7d451e6133",
    "capture_hadamard_fresh_test.py": "3d38a6136bc708ca9281623fcf84d36139012174bd15707cc16f760ad1ebe354",
}


def digest(path):
    result = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            result.update(block)
    return result.hexdigest()


def cohort_digest(ids, domains, windows):
    content = [ids.tolist(), domains.tolist(), windows.tolist()]
    return sha256(json.dumps(content, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def verify_previous(policy, original_path, fresh_path):
    hashes = {"original": digest(original_path), "fresh": digest(fresh_path)}
    if hashes not in policy["prior_cohort_archive_sha256"]:
        raise ValueError(f"Unexpected previous cohort archive pair: {hashes}")
    fields = "window_doc_ids", "token_windows"
    with np.load(original_path, allow_pickle=False) as original, np.load(fresh_path, allow_pickle=False) as fresh:
        originals = tuple(original[key] for key in fields)
        fresh_rows = tuple(fresh[key] for key in fields)
        original_splits = original["window_splits"]
        for fixture in (original, fresh):
            if tuple(fixture["projection_names"]) != tuple(policy["quantized_sites"]):
                raise ValueError("Unexpected projection list in prior cohort")
    return originals, fresh_rows, original_splits


def prepare(args):
    for source, checksum in SOURCE_HASHES.items():
        if digest(SCRIPTS / source) != checksum:
            raise ValueError(f"Unexpected public sampler source {source}")
    sys.path.insert(0, str(SCRIPTS))
    from capture_hadamard_corpus import (
        CHECKPOINT_SHA256, CPYTHON_SHA256, WIKITEXT_SHA256, code_pool, prose_pool, split_documents, verify_file,
    )
    from capture_hadamard_fresh_test import select_fresh
    from transformers import AutoTokenizer

    start = perf_counter()
    policy_path = HERE / "policy.json"
    policy = json.loads(policy_path.read_text())
    previous, fresh, original_splits = verify_previous(policy, args.original, args.prior_fresh)
    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    for name in ("config.json", "merges.txt", "tokenizer.json", "tokenizer_config.json", "vocab.json"):
        verify_file(args.checkpoint / name, CHECKPOINT_SHA256[name])
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True)
    pools = {"prose": prose_pool(args.wikitext, tokenizer), "code": code_pool(args.cpython, tokenizer)}
    published = split_documents(pools)
    np.testing.assert_array_equal(original_splits, [split for _, split, _ in published])
    np.testing.assert_array_equal(previous[0], [doc.id for _, _, doc in published])
    np.testing.assert_array_equal(previous[1], [doc.tokens for _, _, doc in published])
    ids, windows = set(previous[0]), set(map(tuple, previous[1]))
    published_fresh = select_fresh(pools, ids, windows, 96)
    np.testing.assert_array_equal(fresh[0], [doc.id for _, doc in published_fresh])
    np.testing.assert_array_equal(fresh[1], [doc.tokens for _, doc in published_fresh])
    ids.update(fresh[0])
    windows.update(map(tuple, fresh[1]))
    selected = select_fresh(pools, ids, windows, 96)
    domains = np.asarray([domain for domain, _ in selected])
    doc_ids = np.asarray([doc.id for _, doc in selected])
    token_windows = np.asarray([doc.tokens for _, doc in selected], dtype=np.int64)
    if ids.intersection(doc_ids) or windows.intersection(map(tuple, token_windows)):
        raise ValueError("The new evaluation cohort reuses a reserved parent or window")
    content_checksum = cohort_digest(doc_ids, domains, token_windows)
    metadata = {
        "kind": "additional_disjoint_public_cohort", "revision": policy["revision"],
        "policy_sha256": digest(policy_path), "content_sha256": content_checksum,
        "verified_previous_cohorts": {"original_parents": len(previous[0]), "first_fresh_parents": len(fresh[0])},
        "reserved_distinct_parents": len(ids), "reserved_distinct_windows": len(windows),
        "eligible_parents": {name: len(pool) for name, pool in pools.items()},
        "corpus_sha256": {"prose": WIKITEXT_SHA256, "code": CPYTHON_SHA256},
        "sampler_sha256": SOURCE_HASHES,
        "documents": [{"id": doc.id, "domain": domain, "parent": doc.parent, "source_row": doc.source_row,
                       "source_token_start": doc.source_token_start} for domain, doc in selected],
    }
    with args.output.open("xb") as stream:
        np.savez_compressed(stream, metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)),
                            token_windows=token_windows, window_doc_ids=doc_ids, window_domains=domains)
    print(json.dumps({"cohort_sha256": digest(args.output), "content_sha256": content_checksum,
                      "policy_sha256": metadata["policy_sha256"], "reserved_parents": len(ids),
                      "reserved_windows": len(windows), "documents_per_domain": 96,
                      "elapsed_seconds": perf_counter() - start}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("original", "prior-fresh", "checkpoint", "wikitext", "cpython", "output"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    prepare(parser.parse_args())
