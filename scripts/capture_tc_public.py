#!/usr/bin/env python3
"""Capture T/C fixtures on the project's pinned WikiText and CPython inputs."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_corpus import (
    BATCH_DOCUMENTS, CAPTURE_TOKENS, CPYTHON_SHA256, CPYTHON_URL, PREFIX_TOKENS,
    ROWS_PER_DOCUMENT, SPLIT_SEEDS, WIKITEXT_SHA256, WIKITEXT_URL, WINDOW_SEED,
    code_pool, prose_pool, split_documents, verify_file,
)
from capture_hadamard_layers import (
    CHECKPOINT_SHA256, MODEL_ID, PROJECTION_NAMES, REVISION, THREADS, save_fixture, sha256_file,
)
from capture_tc_traces import capture


def collect(model, documents, device):
    windows = np.array([document.tokens for document in documents], dtype=np.int64)
    hidden_batches = []
    projection_batches = {name: [] for name in PROJECTION_NAMES}
    for start in range(0, len(windows), BATCH_DOCUMENTS):
        block = windows[start:start + BATCH_DOCUMENTS]
        inputs = torch.as_tensor(block[:, :CAPTURE_TOKENS], device=device)
        hidden, projections = capture(model, inputs)
        hidden_batches.append(hidden[:, PREFIX_TOKENS:].cpu().numpy())
        for name, tensor in projections.items():
            projection_batches[name].append(tensor[:, PREFIX_TOKENS:].cpu().numpy())
    n = len(windows) * ROWS_PER_DOCUMENT
    hidden_rows = np.concatenate(hidden_batches).reshape(n, -1)
    projection_rows = {
        name: np.concatenate(batches).reshape(n, -1)
        for name, batches in projection_batches.items()
    }
    return hidden_rows, windows[:, PREFIX_TOKENS + 1:].reshape(n), projection_rows


def identities(documents):
    return [[doc.id, doc.source_row, doc.source_token_start] for doc in documents]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--wikitext", type=Path, required=True)
    parser.add_argument("--cpython", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--test-documents", type=int, default=96)
    args = parser.parse_args()
    if not 1 <= args.test_documents <= 96:
        parser.error("--test-documents must be in [1, 96]")

    for name, expected in CHECKPOINT_SHA256.items():
        verify_file(args.checkpoint / name, expected)
    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    torch.set_num_threads(THREADS)
    torch.backends.cuda.matmul.allow_tf32 = False
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    splits = split_documents({"prose": prose_pool(args.wikitext, tokenizer),
                              "code": code_pool(args.cpython, tokenizer)})
    cal = [doc for domain, split, doc in splits if domain == "prose" and split == "cal"]
    validation, tune = cal[:12], cal[12:]
    model, loading = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, attn_implementation="eager", dtype=torch.float32,
        local_files_only=True, output_loading_info=True, use_safetensors=True,
    )
    if any(loading.values()):
        raise ValueError(f"Checkpoint did not load cleanly: {loading}")
    model = model.eval().to(args.device)
    head = model.get_output_embeddings()
    weights = {"W": head.weight.detach().cpu().numpy()}
    if head.bias is not None:
        weights["b"] = head.bias.detach().cpu().numpy()

    vh, vl, _ = collect(model, validation, args.device)
    th, tl, _ = collect(model, tune, args.device)
    common = {
        "model": MODEL_ID, "revision": REVISION, "checkpoint_sha256": CHECKPOINT_SHA256,
        "sources": {
            "prose": {"url": WIKITEXT_URL, "sha256": WIKITEXT_SHA256},
            "code": {"url": CPYTHON_URL, "sha256": CPYTHON_SHA256},
        },
        "split_seeds": SPLIT_SEEDS, "window_seed": WINDOW_SEED,
        "positions": [PREFIX_TOKENS, CAPTURE_TOKENS - 1],
        "capture_device": args.device, "capture_dtype": "float32", "tf32": False,
        "torch": torch.__version__,
    }
    files = {}

    def write(filename, arrays, metadata):
        path = args.output_dir / filename
        save_fixture(path, {**arrays, "manifest": np.array(json.dumps(metadata, sort_keys=True))})
        files[filename] = {
            "sha256": sha256_file(path), "shapes": {key: list(value.shape) for key, value in arrays.items()},
            "metadata": metadata,
        }

    for domain in ("prose", "code"):
        docs = [doc for mode, split, doc in splits if mode == domain and split == "test"][:args.test_documents]
        hidden, labels, projections = collect(model, docs, args.device)
        info = {**common, "domain": domain, "candidate_documents": identities(docs)}
        write(f"head_public_{domain}.npz", {
            **weights, "candidate_h": hidden, "candidate_labels": labels,
            "validation_h": vh, "validation_labels": vl, "tune_h": th, "tune_labels": tl,
        }, {**info, "validation_documents": identities(validation), "tune_documents": identities(tune)})
        for index, name in enumerate(PROJECTION_NAMES):
            write(f"calibration_public_{domain}_p{index}.npz", {
                "activations": projections[name], "weight": model.get_submodule(name).weight.detach().cpu().numpy(),
            }, {**info, "projection": name})
    print(json.dumps({"files": files}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
