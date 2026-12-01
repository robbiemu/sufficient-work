#!/usr/bin/env python3
"""Export the frozen Qwen head and two calibration projections for the T/C replays."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_layers import (
    CHECKPOINT_SHA256,
    DOCUMENTS,
    MODEL_ID,
    PREFIX_TOKENS,
    PROJECTION_NAMES,
    REVISION,
    THREADS,
    model_inputs,
    save_fixture,
    sha256_file,
)


def capture(model, input_ids):
    captured = {}

    def record_input(name):
        def hook(_module, inputs):
            captured[name] = inputs[0].detach()
        return hook

    hooks = [
        model.get_submodule(name).register_forward_pre_hook(record_input(name))
        for name in PROJECTION_NAMES
    ]
    try:
        with torch.inference_mode():
            return model.base_model(input_ids=input_ids, use_cache=False).last_hidden_state, captured
    finally:
        for hook in hooks:
            hook.remove()


def rows(tensor, indices):
    # The final feature lacks a next-token label in this fixed-length fixture.
    return tensor[indices, PREFIX_TOKENS:-1].reshape(-1, tensor.shape[-1]).contiguous().numpy()


def labels(input_ids, indices):
    return input_ids[indices, PREFIX_TOKENS + 1:].reshape(-1).numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    for name, expected in CHECKPOINT_SHA256.items():
        if sha256_file(args.checkpoint / name) != expected:
            raise ValueError(f"Checkpoint hash mismatch for {name}")
    torch.set_num_threads(THREADS)
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True)
    model, loading = AutoModelForCausalLM.from_pretrained(
        args.checkpoint,
        attn_implementation="eager",
        dtype=torch.float32,
        local_files_only=True,
        output_loading_info=True,
        use_safetensors=True,
    )
    if any(loading.values()):
        raise ValueError(f"Checkpoint did not load cleanly: {loading}")
    model.eval()

    input_ids = model_inputs(tokenizer)
    hidden, projections = capture(model, input_ids)
    head = model.get_output_embeddings()
    head_weights = {"W": head.weight.detach().numpy()}
    if head.bias is not None:
        head_weights["b"] = head.bias.detach().numpy()
    calibration = [index for index, entry in enumerate(DOCUMENTS) if entry[0] == "cal"]
    validation, tune = calibration[: len(calibration) // 2], calibration[len(calibration) // 2 :]
    manifest = {
        "model": MODEL_ID,
        "revision": REVISION,
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "capture_dtype": str(hidden.dtype),
        "capture_device": hidden.device.type,
        "context_tokens": input_ids.shape[1],
        "positions": [PREFIX_TOKENS, input_ids.shape[1] - 2],
        "documents": {
            "validation": [DOCUMENTS[index][1] for index in validation],
            "tune": [DOCUMENTS[index][1] for index in tune],
        },
        "torch": torch.__version__,
    }
    files = {}

    def write(name, arrays, candidate_indices, **details):
        path = args.output_dir / name
        metadata = {
            **manifest,
            "candidate_documents": [DOCUMENTS[index][1] for index in candidate_indices],
            **details,
        }
        save_fixture(path, {**arrays, "manifest": np.array(json.dumps(metadata, sort_keys=True))})
        files[name] = {
            "sha256": sha256_file(path),
            "shapes": {key: list(value.shape) for key, value in arrays.items()},
            "metadata": metadata,
        }

    for split in ("in", "shift"):
        candidate = [index for index, entry in enumerate(DOCUMENTS) if entry[0] == split]
        write(
            f"head_{split}.npz",
            {
                **head_weights,
                "candidate_h": rows(hidden, candidate),
                "candidate_labels": labels(input_ids, candidate),
                "validation_h": rows(hidden, validation),
                "validation_labels": labels(input_ids, validation),
                "tune_h": rows(hidden, tune),
                "tune_labels": labels(input_ids, tune),
            },
            candidate,
            split=split,
            gradient_scope="unembedding weight at one labelled next-token position",
        )
        for index, name in enumerate(PROJECTION_NAMES):
            write(
                f"calibration_{split}_p{index}.npz",
                {
                    "activations": rows(projections[name], candidate),
                    "weight": model.get_submodule(name).weight.detach().numpy(),
                },
                candidate,
                split=split,
                projection=name,
            )
    print(json.dumps({"files": files}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
