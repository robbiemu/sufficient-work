#!/usr/bin/env python3
"""Rebuild the frozen H2 schedule from staged public parents and three prior cohorts."""

import argparse
import json
from pathlib import Path
import random
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
HYBRID = HERE.parent / "hybrid"
PROTOCOL = json.loads((HERE / "protocol.json").read_text())
sys.path.insert(0, str(HYBRID))

from prepare_cohort import SCRIPTS, SOURCE_HASHES, cohort_digest, digest, verify_previous


def verify_hybrid_sources():
    for name, checksum in PROTOCOL["hybrid_file_sha256"].items():
        if digest(HYBRID / name) != checksum:
            raise ValueError(f"Unexpected frozen hybrid file {name}")


def read_cohort(path):
    with np.load(path, allow_pickle=False) as archive:
        data = tuple(archive[name] for name in ("window_doc_ids", "window_domains", "token_windows"))
        metadata = json.loads(str(archive["metadata_json"]))
    return data, metadata


def previous_cohorts(args):
    verify_hybrid_sources()
    policy = json.loads((HYBRID / "policy.json").read_text())
    original, fresh, splits = verify_previous(policy, args.original, args.prior_fresh)
    additional, metadata = read_cohort(args.prior_additional)
    content = cohort_digest(*additional)
    if (content != PROTOCOL["prior_additional_content_sha256"]
            or metadata["content_sha256"] != content
            or metadata["policy_sha256"] != PROTOCOL["hybrid_file_sha256"]["policy.json"]):
        raise ValueError("Unexpected prior additional cohort")
    return (original, fresh, (additional[0], additional[2])), splits


def reserved(cohorts):
    ids, windows = set(), set()
    for parent_ids, token_windows in cohorts:
        ids.update(parent_ids)
        windows.update(map(tuple, token_windows))
    if (len(ids), len(windows)) != (PROTOCOL["reserved_parent_ids"], PROTOCOL["reserved_distinct_windows"]):
        raise ValueError("Unexpected previous parent/window counts")
    return ids, windows


def validate_schedule(data, used_ids, used_windows):
    ids, domains, windows = data
    counts = PROTOCOL["documents_per_domain"]
    total = sum(counts.values())
    domain_order = [domain for domain in ("prose", "code") for _ in range(counts[domain])]
    if (ids.shape != (total,) or domains.tolist() != domain_order
            or windows.shape != (total, 61) or windows.dtype != np.int64
            or len(set(ids)) != total or len(set(map(tuple, windows))) != total
            or used_ids.intersection(ids) or used_windows.intersection(map(tuple, windows))):
        raise ValueError("Expanded holdout contains malformed, repeated or previously used windows")
    checksum = cohort_digest(*data)
    if checksum != PROTOCOL["content_sha256"]:
        raise ValueError(f"Unexpected expanded holdout schedule {checksum}")
    return checksum


def prepare(args):
    cohorts, splits = previous_cohorts(args)
    for name, checksum in SOURCE_HASHES.items():
        if digest(SCRIPTS / name) != checksum:
            raise ValueError(f"Unexpected public sampler {name}")
    sys.path.insert(0, str(SCRIPTS))
    from capture_hadamard_corpus import (
        CHECKPOINT_SHA256, CPYTHON_SHA256, SPLIT_SEEDS, WIKITEXT_SHA256, code_pool, prose_pool, split_documents, verify_file,
    )
    from capture_hadamard_fresh_test import select_fresh
    from transformers import AutoTokenizer

    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    for name in ("config.json", "merges.txt", "tokenizer.json", "tokenizer_config.json", "vocab.json"):
        verify_file(args.checkpoint / name, CHECKPOINT_SHA256[name])
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True)
    pools = {"prose": prose_pool(args.wikitext, tokenizer), "code": code_pool(args.cpython, tokenizer)}
    eligible = {name: len(pool) for name, pool in pools.items()}
    if eligible != PROTOCOL["eligible_parents"]:
        raise ValueError(f"Unexpected public parent pool sizes: {eligible}")

    baseline = split_documents(pools)
    np.testing.assert_array_equal(splits, [split for _, split, _ in baseline])
    original_ids, original_windows = cohorts[0]
    np.testing.assert_array_equal(original_ids, [doc.id for _, _, doc in baseline])
    np.testing.assert_array_equal(original_windows, [doc.tokens for _, _, doc in baseline])
    used_ids, used_windows = set(original_ids), set(map(tuple, original_windows))
    for expected_ids, expected_windows in cohorts[1:]:
        old = select_fresh(pools, used_ids, used_windows, 96)
        np.testing.assert_array_equal(expected_ids, [doc.id for _, doc in old])
        np.testing.assert_array_equal(expected_windows, [doc.tokens for _, doc in old])
        used_ids.update(expected_ids)
        used_windows.update(map(tuple, expected_windows))
    reserved_ids, reserved_windows = reserved(cohorts)

    schedule = []
    for domain, pool in pools.items():
        ordered = sorted(pool, key=lambda doc: doc.id)
        random.Random(SPLIT_SEEDS[domain]).shuffle(ordered)
        for doc in ordered:
            tokens = tuple(doc.tokens)
            if doc.id in used_ids or tokens in used_windows:
                continue
            schedule.append((domain, doc))
            used_ids.add(doc.id)
            used_windows.add(tokens)

    ids = np.asarray([doc.id for _, doc in schedule])
    domains = np.asarray([domain for domain, _ in schedule])
    windows = np.asarray([doc.tokens for _, doc in schedule], dtype=np.int64)
    checksum = validate_schedule((ids, domains, windows), reserved_ids, reserved_windows)
    metadata = {
        "kind": "remaining_disjoint_public_parents", "content_sha256": checksum,
        "protocol_sha256": digest(HERE / "protocol.json"), "corpus_sha256": {"prose": WIKITEXT_SHA256, "code": CPYTHON_SHA256},
        "prior_cohort_sha256": {key: digest(path) for key, path in
                                (("original", args.original), ("first_fresh", args.prior_fresh), ("additional", args.prior_additional))},
        "documents": [{"id": doc.id, "domain": domain, "parent": doc.parent, "source_row": doc.source_row,
                       "source_token_start": doc.source_token_start} for domain, doc in schedule],
    }
    with args.output.open("xb") as stream:
        np.savez_compressed(stream, window_doc_ids=ids, window_domains=domains, token_windows=windows,
                            metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)))
    print(json.dumps({"content_sha256": checksum, "archive_sha256": digest(args.output),
                      "protocol_sha256": metadata["protocol_sha256"],
                      "documents_per_domain": PROTOCOL["documents_per_domain"],
                      "reserved_parent_ids": len(reserved_ids), "reserved_distinct_windows": len(reserved_windows)},
                     sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("original", "prior-fresh", "prior-additional", "checkpoint", "wikitext", "cpython", "output"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    prepare(parser.parse_args())
