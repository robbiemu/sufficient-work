#!/usr/bin/env python3
"""Capture fresh Qwen test windows from the unused parents of a pinned corpus."""

import argparse
import json
from pathlib import Path
import random

import numpy as np
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_corpus import (
    CAPTURE_TOKENS, CHECKPOINT_SHA256, CPYTHON_SHA256, PREFIX_TOKENS,
    PROJECTIONS, REVISION, ROWS_PER_DOCUMENT, SPLIT_SEEDS, THREADS,
    WIKITEXT_SHA256, capture_projections, code_pool, prose_pool, save_fixture,
    sha256_file, verify_file,
)


def select_fresh(pools, reserved_ids, reserved_windows, count):
    selected = []
    used_windows = set(reserved_windows)
    for domain, pool in pools.items():
        pool = sorted(pool, key=lambda document: document.id)
        random.Random(SPLIT_SEEDS[domain]).shuffle(pool)
        available = 0
        for document in pool:
            tokens = tuple(document.tokens)
            if document.id in reserved_ids or tokens in used_windows:
                continue
            selected.append((domain, document))
            used_windows.add(tokens)
            available += 1
            if available == count:
                break
        if available != count:
            raise ValueError(f"need {count} unseen {domain} parents with distinct windows")
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("checkpoint", "wikitext", "cpython", "original", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--documents-per-domain", type=int, default=96)
    args = parser.parse_args()
    if args.documents_per_domain <= 0:
        parser.error("document count must be positive")

    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    for name, digest in CHECKPOINT_SHA256.items():
        verify_file(args.checkpoint / name, digest)
    with np.load(args.original, allow_pickle=False) as original:
        old_metadata = json.loads(str(original["metadata_json"]))
        if old_metadata["revision"] != REVISION or tuple(original["projection_names"]) != PROJECTIONS:
            raise ValueError("original capture differs from the pinned model or projection list")
        reserved_ids = set(original["window_doc_ids"])
        reserved_windows = set(map(tuple, original["token_windows"]))

    torch.set_num_threads(THREADS)
    torch.set_float32_matmul_precision("highest")
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True)
    pools = {"prose": prose_pool(args.wikitext, tokenizer), "code": code_pool(args.cpython, tokenizer)}
    selected = select_fresh(pools, reserved_ids, reserved_windows, args.documents_per_domain)
    model = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, dtype=torch.float32, local_files_only=True,
        use_safetensors=True, attn_implementation="eager",
    ).eval()
    projections = [model.get_submodule(name) for name in PROJECTIONS]
    domains, documents = zip(*selected)
    windows = np.asarray([document.tokens for document in documents], dtype=np.int64)
    ids = np.asarray([document.id for document in documents])
    activations = capture_projections(model, projections, windows)
    with np.load(args.original, allow_pickle=False) as original:
        for i, module in enumerate(projections):
            np.testing.assert_array_equal(module.weight.detach().numpy(), original[f"p{i}_w"])
            if module.bias is not None:
                np.testing.assert_array_equal(module.bias.detach().numpy(), original[f"p{i}_b"])
    for values in activations:
        if not np.all(np.isfinite(values)):
            raise ArithmeticError("nonfinite activation in the new capture")
    metadata = {
        "revision": REVISION, "original_sha256": sha256_file(args.original),
        "documents_per_domain": args.documents_per_domain, "corpora": old_metadata["corpora"],
        "sampling": old_metadata["sampling"], "torch_version": torch.__version__,
        "selector": "Keep the first unused parents in each original seeded permutation, skipping identical windows.",
        "documents": [{"id": doc.id, "parent": doc.parent, "domain": domain,
                       "source_row": doc.source_row, "source_token_start": doc.source_token_start}
                      for domain, doc in selected],
    }
    arrays = {
        "projection_names": np.asarray(PROJECTIONS), "window_doc_ids": ids, "token_windows": windows,
        "doc_ids": np.repeat(ids, ROWS_PER_DOCUMENT), "domains": np.repeat(domains, ROWS_PER_DOCUMENT),
        "token_ids": windows[:, PREFIX_TOKENS:CAPTURE_TOKENS].reshape(-1),
        "metadata_json": np.asarray(json.dumps(metadata, sort_keys=True)),
        **{f"p{i}_x": values for i, values in enumerate(activations)},
    }
    save_fixture(args.output, arrays)
    print(f"Captured {len(selected)} fresh documents. SHA-256 {sha256_file(args.output)}")


if __name__ == "__main__":
    main()
