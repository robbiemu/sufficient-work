#!/usr/bin/env python3
"""Freeze a separate file-deduplicated CPython Lib/test source-shift stratum."""

import argparse
from collections import Counter
from hashlib import sha256
import io
import json
from pathlib import Path, PurePosixPath
import sys
import tarfile
import tokenize

import numpy as np


HERE = Path(__file__).resolve().parent
PROTOCOL_PATH = HERE / "protocol.json"
PROTOCOL = json.loads(PROTOCOL_PATH.read_text())
STRATUM = PROTOCOL["stratum"]
LIB_TEST_PREFIX = "cpython-3.12.10/Lib/test/"
EXPANDED = HERE.parent / "expanded-holdout"
EXCLUSIONS = ("prior_parent_id", "exact_library_source_bytes", "repeated_test_source_bytes",
              "undecodable_source", "repeated_test_decoded_source", "too_short_for_61_tokens",
              "repeated_full_window", "repeated_model_input")

for relative, checksum in PROTOCOL["upstream_files"].items():
    if sha256((HERE.parent / relative).read_bytes()).hexdigest() != checksum:
        raise ValueError(f"Unexpected archived preparation source {relative}")
sys.path.insert(0, str(EXPANDED))

from prepare import (
    HERE as EXPANDED_HERE, SCRIPTS, SOURCE_HASHES, cohort_digest, digest, previous_cohorts,
    read_cohort, reserved, validate_schedule as validate_expanded,
)


def manifest_digest(rows):
    encoded = json.dumps(rows, separators=(",", ":"), sort_keys=True, ensure_ascii=True).encode()
    return sha256(encoded).hexdigest()


def prior_reservations(args):
    cohorts, _ = previous_cohorts(args)
    old_ids, old_windows = reserved(cohorts)
    expanded, metadata = read_cohort(args.prior_expanded)
    checksum = validate_expanded(expanded, old_ids, old_windows)
    if (metadata["kind"] != "remaining_disjoint_public_parents" or metadata["content_sha256"] != checksum
            or metadata["protocol_sha256"] != digest(EXPANDED_HERE / "protocol.json")):
        raise ValueError("Unexpected expanded holdout provenance")
    old_ids.update(expanded[0])
    old_windows.update(map(tuple, expanded[2]))
    old_inputs = {window[:-1] for window in old_windows}
    counts = {"parents": len(old_ids), "windows": len(old_windows), "model_inputs": len(old_inputs)}
    if counts != PROTOCOL["prior_counts"]:
        raise ValueError(f"Unexpected prior reservations {counts}")
    return old_ids, old_windows, old_inputs


def read_python_sources(path, excluded_library_dirs):
    library_hashes, test_sources = set(), {}
    with tarfile.open(path, "r|xz") as archive:
        for member in archive:
            parts = PurePosixPath(member.name).parts
            if (len(parts) < 3 or not member.isfile() or parts[:2] != ("Python-3.12.10", "Lib")
                    or not parts[-1].endswith(".py")):
                continue
            name = "/".join(parts[1:])
            if len(parts) >= 4 and parts[2] == "test":
                if name in test_sources:
                    raise ValueError(f"Repeated tar member {name}")
                test_sources[name] = archive.extractfile(member).read()
            elif excluded_library_dirs.isdisjoint(parts[2:-1]):
                library_hashes.add(sha256(archive.extractfile(member).read()).hexdigest())
    return library_hashes, test_sources


def path_family(parent):
    # Nested test packages share one family. Top-level test files each form a family.
    return PurePosixPath(parent).parts[2]


def select_sources(test_sources, library_hashes, reservations, tokenizer, token_window):
    old_ids, old_windows, old_inputs = reservations
    counts = Counter(dict.fromkeys(EXCLUSIONS, 0))
    counts.update(tar_test_members=len(test_sources), prior_library_byte_hashes=len(library_hashes))
    seen_bytes, seen_text, selected = set(), set(), []
    new_windows, new_inputs = set(), set()
    for parent, data in sorted(test_sources.items()):
        identity = f"cpython-3.12.10/{parent}"
        byte_hash = sha256(data).hexdigest()
        if identity in old_ids:
            counts["prior_parent_id"] += 1
            continue
        if byte_hash in library_hashes:
            counts["exact_library_source_bytes"] += 1
            continue
        if byte_hash in seen_bytes:
            counts["repeated_test_source_bytes"] += 1
            continue
        seen_bytes.add(byte_hash)
        try:
            encoding, _ = tokenize.detect_encoding(io.BytesIO(data).readline)
            text = data.decode(encoding)
        except (SyntaxError, UnicodeError, LookupError):
            counts["undecodable_source"] += 1
            continue
        text_hash = sha256(text.encode()).hexdigest()
        if text_hash in seen_text:
            counts["repeated_test_decoded_source"] += 1
            continue
        seen_text.add(text_hash)
        doc = token_window(identity, parent, [(None, text)], tokenizer)
        if doc is None:
            counts["too_short_for_61_tokens"] += 1
            continue
        window = tuple(doc.tokens)
        if window in old_windows or window in new_windows:
            counts["repeated_full_window"] += 1
            continue
        if window[:-1] in old_inputs or window[:-1] in new_inputs:
            counts["repeated_model_input"] += 1
            continue
        new_windows.add(window)
        new_inputs.add(window[:-1])
        selected.append((doc, byte_hash))
    counts["eligible"] = len(selected)
    if len(selected) < PROTOCOL["sample_size"]:
        raise ValueError(f"Only {len(selected)} eligible test parents")
    salt = PROTOCOL["sample_salt"]
    selected.sort(key=lambda row: (sha256((salt + row[0].id).encode()).digest(), row[0].id))
    selected = selected[:PROTOCOL["sample_size"]]
    rows = [{"id": doc.id, "parent": doc.parent, "path_family": path_family(doc.parent),
             "source_sha256": byte_hash, "source_token_start": doc.source_token_start} for doc, byte_hash in selected]
    counts["selected"] = len(rows)
    counts["selected_path_families"] = len({row["path_family"] for row in rows})
    ids = np.asarray([row["id"] for row in rows])
    domains = np.asarray([STRATUM] * len(rows))
    windows = np.asarray([doc.tokens for doc, _ in selected], dtype=np.int64)
    return (ids, domains, windows), rows, dict(counts)


def validate_selection(data, rows, counts, reservations):
    ids, domains, windows = data
    old_ids, old_windows, old_inputs = reservations
    n = PROTOCOL["sample_size"]
    width = PROTOCOL["prefix_tokens"] + PROTOCOL["scored_tokens_per_parent"] + 1
    as_tuples = set(map(tuple, windows))
    model_inputs = {window[:-1] for window in as_tuples}
    if (ids.shape != (n,) or domains.tolist() != [STRATUM] * n or windows.shape != (n, width)
            or windows.dtype != np.int64 or len(set(ids)) != n or len(as_tuples) != n
            or len(model_inputs) != n or old_ids.intersection(ids) or old_windows.intersection(as_tuples)
            or old_inputs.intersection(model_inputs)):
        raise ValueError("Malformed or overlapping source-shift schedule")
    if ([row["id"] for row in rows] != ids.tolist()
            or any(row["id"] != f'cpython-3.12.10/{row["parent"]}'
                   or row["path_family"] != path_family(row["parent"])
                   or not row["id"].startswith(LIB_TEST_PREFIX) for row in rows)
            or len({row["source_sha256"] for row in rows}) != n):
        raise ValueError("Malformed source-shift parent manifest")
    content = cohort_digest(ids, domains, windows)
    manifest = manifest_digest(rows)
    if (counts, content, manifest) != (
            PROTOCOL["selection_counts"], PROTOCOL["content_sha256"], PROTOCOL["source_manifest_sha256"]):
        raise ValueError(f"Unexpected source-shift input pins: {counts}, {content}, {manifest}")
    return content, manifest


def load_selection(args):
    data, metadata = read_cohort(args.cohort)
    rows, counts = metadata["parents"], metadata["selection_counts"]
    content, manifest = validate_selection(data, rows, counts, prior_reservations(args))
    protocol = digest(PROTOCOL_PATH)
    if (metadata["kind"] != STRATUM or metadata["content_sha256"] != content
            or metadata["source_manifest_sha256"] != manifest or metadata["protocol_sha256"] != protocol
            or metadata["corpus_sha256"] != PROTOCOL["cpython_sha256"]):
        raise ValueError("Unexpected source-shift metadata")
    ids, domains, windows = data
    schedule = windows, ids, domains, {
        "content_sha256": content, "source_manifest_sha256": manifest, "protocol_sha256": protocol,
        "archive_sha256": digest(args.cohort), "stratum": STRATUM, "selected_parents": len(ids),
        "prior_counts": PROTOCOL["prior_counts"], "selection_counts": counts,
    }
    return schedule, [row["path_family"] for row in rows]


def add_prior_arguments(parser):
    for field in ("original", "prior-fresh", "prior-additional", "prior-expanded", "checkpoint"):
        parser.add_argument(f"--{field}", type=Path, required=True)


def prepare(args):
    for source, checksum in SOURCE_HASHES.items():
        if digest(SCRIPTS / source) != checksum:
            raise ValueError(f"Unexpected pinned sampler {source}")
    sys.path.insert(0, str(SCRIPTS))
    from capture_hadamard_corpus import (
        CHECKPOINT_SHA256, CPYTHON_SHA256, EXCLUDED_CODE_DIRS, token_window, verify_file,
    )
    from transformers import AutoTokenizer

    reservations = prior_reservations(args)
    if CPYTHON_SHA256 != PROTOCOL["cpython_sha256"]:
        raise ValueError("Unexpected CPython archive pin in sampler")
    verify_file(args.cpython, CPYTHON_SHA256)
    for name in ("config.json", "merges.txt", "tokenizer.json", "tokenizer_config.json", "vocab.json"):
        verify_file(args.checkpoint / name, CHECKPOINT_SHA256[name])
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True)
    library_hashes, test_sources = read_python_sources(args.cpython, EXCLUDED_CODE_DIRS)
    data, rows, counts = select_sources(test_sources, library_hashes, reservations, tokenizer, token_window)
    content, manifest = validate_selection(data, rows, counts, reservations)
    metadata = {"kind": STRATUM, "content_sha256": content, "source_manifest_sha256": manifest,
                "protocol_sha256": digest(PROTOCOL_PATH), "corpus_sha256": CPYTHON_SHA256,
                "selection_counts": counts, "parents": rows}
    with args.output.open("xb") as stream:
        np.savez_compressed(stream, window_doc_ids=data[0], window_domains=data[1], token_windows=data[2],
                            metadata_json=np.asarray(json.dumps(metadata, sort_keys=True)))
    print(json.dumps({"content_sha256": content, "source_manifest_sha256": manifest,
                      "selection_counts": counts, "archive_sha256": digest(args.output)}, sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_prior_arguments(parser)
    parser.add_argument("--cpython", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    prepare(parser.parse_args())
