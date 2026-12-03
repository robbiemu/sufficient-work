#!/usr/bin/env python3
"""Reconstruct one C3a activation array on CPU from the public T2d inputs."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import time

os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["HF_HUB_DISABLE_TELEMETRY"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"

import numpy as np
import pyarrow
import safetensors
import tokenizers
import torch
import transformers
from transformers import AutoModelForCausalLM, AutoTokenizer

import capture_hadamard_corpus as corpus
import capture_hadamard_layers as checkpoint
import capture_tc_public as recipe
import capture_tc_traces as hooks


ARCHIVED_BF16 = "ed817262ab85c5d70b931b007a8941f773a119c991a7a953f9aa48f86002d3be"
SHAPE = (1152, 4864)
SOURCE_HASHES = {
    checkpoint: "e739aa16379965f46e3e893864b6a56c273ef421dd81bb5c415089c248a7aaf0",
    corpus: "81dd5c29d8d3f53644c466d9419f049d05d74a5648a35c519bebbd7d451e6133",
    recipe: "7793579317587b57b764f9652da287f6a1066fd20d8ab0da2b341234b142b7fe",
    hooks: "cfeffbcca12a5eb4359bbe6d66f7bfc6b1ebc8a97bf793559bd23212f4203dc7",
}


def bf16_words(values):
    """Independent little-endian BF16 words, rounded from FP32 to nearest even."""
    words = np.asarray(values, dtype="<f4", order="C").view("<u4")
    return ((words + 0x7FFF + ((words >> 16) & 1)) >> 16).astype("<u2")


def json_sha256(value):
    return sha256(json.dumps(value, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def reconstruct(args):
    start = time.monotonic()
    for module, expected in SOURCE_HASHES.items():
        corpus.verify_file(Path(module.__file__), expected)
    for name, expected in checkpoint.CHECKPOINT_SHA256.items():
        corpus.verify_file(args.checkpoint / name, expected)
    corpus.verify_file(args.wikitext, corpus.WIKITEXT_SHA256)

    torch.set_num_threads(checkpoint.THREADS)
    torch.set_float32_matmul_precision("highest")
    torch.backends.cuda.matmul.allow_tf32 = False
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    splits = corpus.split_documents({"prose": corpus.prose_pool(args.wikitext, tokenizer)})
    documents = [doc for domain, split, doc in splits if domain == "prose" and split == "test"]
    windows = np.asarray([doc.tokens for doc in documents], dtype="<i8")
    if windows.shape != (96, 61):
        raise ValueError(f"unexpected token windows shape {windows.shape}")
    participants = json_sha256(recipe.identities(documents))
    token_digest = sha256(windows.tobytes()).hexdigest()

    model, loading = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, attn_implementation="eager", dtype=torch.float32,
        local_files_only=True, output_loading_info=True, use_safetensors=True,
    )
    if any(loading.values()):
        raise ValueError(f"checkpoint did not load cleanly: {loading}")
    _, _, projections = recipe.collect(model.eval(), documents, "cpu")
    projection = checkpoint.PROJECTION_NAMES[1]
    values = projections[projection]
    if values.dtype != np.float32 or values.shape != SHAPE or not np.isfinite(values).all():
        raise ValueError("expected finite float32 layer-12 activation rows")
    digest = sha256(bf16_words(values).tobytes()).hexdigest()
    if args.output is not None:
        with args.output.open("xb") as output:
            np.savez(output, activations=values)
    return {
        "capture": "archived-realization" if digest == ARCHIVED_BF16 else "distinct-realization",
        "model": checkpoint.MODEL_ID,
        "model_revision": checkpoint.REVISION,
        "checkpoint_sha256": checkpoint.CHECKPOINT_SHA256,
        "wikitext_url": corpus.WIKITEXT_URL,
        "wikitext_sha256": corpus.WIKITEXT_SHA256,
        "recipe_sha256": {module.__name__: expected for module, expected in SOURCE_HASHES.items()},
        "projection": projection,
        "document_count": len(documents),
        "positions": [corpus.PREFIX_TOKENS, corpus.CAPTURE_TOKENS - 1],
        "batch_documents": corpus.BATCH_DOCUMENTS,
        "document_identities_sha256": participants,
        "token_windows_i64le_sha256": token_digest,
        "activation_shape": list(values.shape),
        "activation_f32le_sha256": sha256(values.astype("<f4", copy=False).tobytes()).hexdigest(),
        "input_bf16_sha256": digest,
        "expected_archived_bf16_sha256": ARCHIVED_BF16,
        "platform": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pyarrow": pyarrow.__version__,
        "torch": torch.__version__,
        "transformers": transformers.__version__,
        "tokenizers": tokenizers.__version__,
        "safetensors": safetensors.__version__,
        "capture_device": "cpu",
        "threads": torch.get_num_threads(),
        "fp32_matmul_precision": torch.get_float32_matmul_precision(),
        "mkl_available": torch.backends.mkl.is_available(),
        "elapsed_seconds": time.monotonic() - start,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--wikitext", type=Path, required=True)
    parser.add_argument("--output", type=Path, help="new, private activation NPZ for the stock replay")
    args = parser.parse_args()
    print(json.dumps(reconstruct(args), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
