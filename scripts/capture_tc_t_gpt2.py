#!/usr/bin/env python3
"""Capture independent frozen GPT-2 head inputs on the pinned public corpora."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_corpus import (
    BATCH_DOCUMENTS,
    CAPTURE_TOKENS,
    CPYTHON_SHA256,
    CPYTHON_URL,
    PREFIX_TOKENS,
    ROWS_PER_DOCUMENT,
    SPLIT_SEEDS,
    WIKITEXT_SHA256,
    WIKITEXT_URL,
    WINDOW_SEED,
    code_pool,
    prose_pool,
    split_documents,
    verify_file,
)
from capture_hadamard_layers import save_fixture, sha256_file


MODEL = "openai-community/gpt2"
REVISION = "607a30d783dfa663caf39e06633721c8d4cfcd7e"
CHECKPOINT = {
    "config.json": "0daed7749b4f02b8f76240d5444551d7b08712dab4d0adb8239c56ba823bb7b4",
    "generation_config.json": "ed0b32ac72c0f5f44a719abb2d7786ea5146c871f83717b7f2018065954de02b",
    "merges.txt": "1ce1664773c50f3e0cc8842619a93edc4624525b728b188a9e0be33b7726adc5",
    "model.safetensors": "248dfc3911869ec493c76e65bf2fcf7f615828b0254c12b473182f0f81d3a707",
    "tokenizer.json": "8414cab924d8b9b33013f0d221c5862f365ee9be39c5c2bfae8a5a9e970478a6",
    "tokenizer_config.json": "5e04eb606e3a1583530a42e36c2a6b6615c86f34fe77e44d9ddeb43ff940931f",
    "vocab.json": "196139668be63f3b5d6574427317ae82f612a97c5d1cdaf36ed2256dbf636783",
}


@torch.inference_mode()
def collect(model, documents, device):
    windows = np.array([doc.tokens for doc in documents], dtype=np.int64)
    batches = []
    for start in range(0, len(windows), BATCH_DOCUMENTS):
        inputs = torch.as_tensor(windows[start:start + BATCH_DOCUMENTS, :CAPTURE_TOKENS], device=device)
        hidden = model.base_model(input_ids=inputs, use_cache=False).last_hidden_state
        batches.append(hidden[:, PREFIX_TOKENS:].cpu().numpy())
    n = len(windows) * ROWS_PER_DOCUMENT
    return np.concatenate(batches).reshape(n, -1), windows[:, PREFIX_TOKENS + 1:].reshape(n)


def identities(documents):
    return [[doc.id, doc.source_row, doc.source_token_start] for doc in documents]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--checkpoint", type=Path, required=True)
    ap.add_argument("--wikitext", type=Path, required=True)
    ap.add_argument("--cpython", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    args = ap.parse_args()

    for name, digest in CHECKPOINT.items():
        verify_file(args.checkpoint / name, digest)
    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    torch.set_num_threads(4)
    torch.set_float32_matmul_precision("highest")
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    splits = split_documents({
        "prose": prose_pool(args.wikitext, tokenizer),
        "code": code_pool(args.cpython, tokenizer),
    })
    calibration = [doc for domain, split, doc in splits if domain == "prose" and split == "cal"]
    validation, tuning = calibration[:12], calibration[12:]
    model, loading = AutoModelForCausalLM.from_pretrained(
        args.checkpoint,
        attn_implementation="eager",
        dtype=torch.float32,
        local_files_only=True,
        output_loading_info=True,
        use_safetensors=True,
    )
    if any(loading.values()):
        raise RuntimeError(f"Unexpected checkpoint keys: {loading}")
    model = model.eval().to(args.device)
    head = model.get_output_embeddings()
    arrays = {"W": head.weight.detach().cpu().numpy()}
    if head.bias is not None:
        arrays["b"] = head.bias.detach().cpu().numpy()
    arrays["validation_h"], arrays["validation_labels"] = collect(model, validation, args.device)
    arrays["tune_h"], arrays["tune_labels"] = collect(model, tuning, args.device)
    metadata = {
        "model": MODEL,
        "revision": REVISION,
        "checkpoint_sha256": CHECKPOINT,
        "dtype": "float32",
        "device": args.device,
        "tf32": False,
        "torch": torch.__version__,
        "sources": {
            "prose": {"url": WIKITEXT_URL, "sha256": WIKITEXT_SHA256},
            "code": {"url": CPYTHON_URL, "sha256": CPYTHON_SHA256},
        },
        "split_seeds": SPLIT_SEEDS,
        "window_seed": WINDOW_SEED,
        "positions": [PREFIX_TOKENS, CAPTURE_TOKENS - 1],
        "validation_documents": identities(validation),
        "tuning_documents": identities(tuning),
    }

    manifest = {}
    for domain in ("prose", "code"):
        documents = [doc for mode, split, doc in splits if mode == domain and split == "test"]
        features, labels = collect(model, documents, args.device)
        path = args.output_dir / f"head_gpt2_{domain}.npz"
        info = {**metadata, "domain": domain, "candidate_documents": identities(documents)}
        data = {**arrays, "candidate_h": features, "candidate_labels": labels}
        save_fixture(path, {**data, "manifest": np.array(json.dumps(info, sort_keys=True))})
        manifest[path.name] = {
            "sha256": sha256_file(path),
            "shapes": {key: list(value.shape) for key, value in data.items()},
            "metadata": info,
        }
    print(json.dumps({"files": manifest}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
