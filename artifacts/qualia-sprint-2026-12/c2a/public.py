#!/usr/bin/env python3
"""Reconstruct two C2a Qwen/WikiText panels from the existing public assets."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform

os.environ.update(HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", HF_HUB_DISABLE_TELEMETRY="1")

import numpy as np
import pyarrow
import torch
import transformers

import capture_hadamard_corpus as corpus
import capture_hadamard_layers as checkpoint
import capture_tc_public as recipe
import capture_tc_traces as hooks


SOURCE_HASHES = {
    checkpoint: "e739aa16379965f46e3e893864b6a56c273ef421dd81bb5c415089c248a7aaf0",
    corpus: "81dd5c29d8d3f53644c466d9419f049d05d74a5648a35c519bebbd7d451e6133",
    recipe: "7793579317587b57b764f9652da287f6a1066fd20d8ab0da2b341234b142b7fe",
    hooks: "cfeffbcca12a5eb4359bbe6d66f7bfc6b1ebc8a97bf793559bd23212f4203dc7",
}
DOCUMENT_HASH = "1aa585b5859261c3e778dcab0ef47e77f749de19fef22bc629f0819b714631cc"
TOKEN_HASH = "0dae20d2a9e41be23325e2fa17d58205a9e39e37493a8b7be26a400f7c067432"
PANELS = {"p0": (1152, 896), "p1": (248, 4864)}


def reconstruct(args):
    for module, expected in SOURCE_HASHES.items():
        corpus.verify_file(Path(module.__file__), expected)
    for name, digest in checkpoint.CHECKPOINT_SHA256.items():
        corpus.verify_file(args.checkpoint / name, digest)
    corpus.verify_file(args.wikitext, corpus.WIKITEXT_SHA256)

    torch.set_num_threads(checkpoint.THREADS)
    torch.set_float32_matmul_precision("highest")
    tokenizer = transformers.AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    splits = corpus.split_documents({"prose": corpus.prose_pool(args.wikitext, tokenizer)})
    documents = [doc for domain, split, doc in splits if domain == "prose" and split == "test"]
    identities = json.dumps(recipe.identities(documents), separators=(",", ":")).encode()
    windows = np.asarray([doc.tokens for doc in documents], dtype="<i8")
    if (windows.shape != (96, 61) or sha256(identities).hexdigest() != DOCUMENT_HASH
            or sha256(windows.tobytes()).hexdigest() != TOKEN_HASH):
        raise ValueError("public document windows did not match the published selection")
    model, loading = transformers.AutoModelForCausalLM.from_pretrained(
        args.checkpoint, attn_implementation="eager", dtype=torch.float32,
        local_files_only=True, output_loading_info=True, use_safetensors=True,
    )
    if any(loading.values()):
        raise ValueError(f"checkpoint did not load cleanly: {loading}")
    _, _, projections = recipe.collect(model.eval(), documents, "cpu")

    arrays, panels = {}, {}
    for (panel, (rows, width)), name in zip(PANELS.items(), checkpoint.PROJECTION_NAMES, strict=True):
        full = np.asarray(projections[name], dtype="<f4", order="C")
        weights = model.get_submodule(name).weight[:32].detach().cpu().numpy()
        if full.shape != (1152, width) or weights.shape != (32, width):
            raise ValueError(f"unexpected public projection shape for {name}")
        operands = {f"{panel}_x": full[:rows], f"{panel}_w": np.asarray(weights, dtype="<f4", order="C")}
        if any(not np.isfinite(array).all() for array in operands.values()):
            raise ValueError(f"nonfinite public operand for {name}")
        arrays.update(operands)
        panels[panel] = {
            "projection": name,
            "full_activation_f32le_sha256": sha256(full.tobytes()).hexdigest(),
            "operands": {key: {"shape": list(array.shape), "f32le_sha256": sha256(array.tobytes()).hexdigest()}
                         for key, array in operands.items()},
        }
    if args.output is not None:
        with args.output.open("xb") as output:
            np.savez(output, **arrays)
    return {
        "model": checkpoint.MODEL_ID, "model_revision": checkpoint.REVISION,
        "checkpoint_sha256": checkpoint.CHECKPOINT_SHA256,
        "wikitext_url": corpus.WIKITEXT_URL, "wikitext_sha256": corpus.WIKITEXT_SHA256,
        "recipe_sha256": {module.__name__: expected for module, expected in SOURCE_HASHES.items()},
        "document_identities_sha256": DOCUMENT_HASH, "token_windows_i64le_sha256": TOKEN_HASH,
        "capture_positions": [corpus.PREFIX_TOKENS, corpus.CAPTURE_TOKENS - 1],
        "capture_threads": torch.get_num_threads(),
        "runtime": {"platform": platform.platform(), "python": platform.python_version(),
                    "torch": torch.__version__, "transformers": transformers.__version__,
                    "numpy": np.__version__, "pyarrow": pyarrow.__version__},
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--wikitext", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    print(json.dumps(reconstruct(parser.parse_args()), indent=2, sort_keys=True))
