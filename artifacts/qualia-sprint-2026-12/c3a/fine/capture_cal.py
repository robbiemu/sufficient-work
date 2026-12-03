#!/usr/bin/env python3
"""Fit a binary32 scale bank using only the pinned public calibration split."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import reconstruct as source
from gate import FINITE_CODES, LEVELS, require, units
import numpy as np
import torch


PROTOCOL = Path(__file__).with_name("protocol.json")


def exact_gains(counts, scales):
    """Integer nearest-grid evaluation, independent of the runner's hinge sum."""
    terms = [(units(int(code)), int(counts[code])) for code in np.flatnonzero(counts)]
    gains = []
    for scale in scales:
        numerator, denominator = float(scale).as_integer_ratio()
        step = (numerator << 149) // denominator
        gain = 0
        for value, count in terms:
            nearest = min(LEVELS, (2 * value + step) // (2 * step)) * step
            gain += count * nearest * (2 * value - nearest)
        gains.append(gain)
    return gains


def freeze(checkpoint_dir, wikitext):
    corpus, checkpoint, recipe = source.corpus, source.checkpoint, source.recipe
    for module, expected in source.SOURCE_HASHES.items():
        corpus.verify_file(Path(module.__file__), expected)
    for name, expected in checkpoint.CHECKPOINT_SHA256.items():
        corpus.verify_file(checkpoint_dir / name, expected)
    corpus.verify_file(wikitext, corpus.WIKITEXT_SHA256)

    torch.set_num_threads(checkpoint.THREADS)
    torch.set_float32_matmul_precision("highest")
    tokenizer = source.AutoTokenizer.from_pretrained(checkpoint_dir, local_files_only=True)
    splits = corpus.split_documents({"prose": corpus.prose_pool(wikitext, tokenizer)})
    documents = [doc for _, split, doc in splits if split == "cal"]
    parents = {doc.parent for doc in documents}
    require(len(parents) == 24 and parents.isdisjoint(doc.parent for _, split, doc in splits if split != "cal"),
            "expected 24 disjoint calibration parents")
    windows = np.asarray([doc.tokens for doc in documents], dtype="<i8")
    require(windows.shape == (24, 61), "calibration windows changed shape")

    model, loading = source.AutoModelForCausalLM.from_pretrained(
        checkpoint_dir, attn_implementation="eager", dtype=torch.float32,
        local_files_only=True, output_loading_info=True, use_safetensors=True,
    )
    require(not any(loading.values()), "checkpoint did not load cleanly")
    projection = checkpoint.PROJECTION_NAMES[1]
    _, _, projections = recipe.collect(model.eval(), documents, "cpu")
    values = projections[projection]
    require(values.dtype == np.float32 and values.shape == (288, 4864) and np.isfinite(values).all(),
            "unexpected calibration activation array")
    words = source.bf16_words(values).ravel()
    counts = np.bincount(words & 0x7FFF, minlength=FINITE_CODES)
    require(len(counts) == FINITE_CODES, "nonfinite BF16 calibration word")

    fit = np.asarray([np.ldexp(1.0 + k / 128, octave)
                      for octave in range(-5, 5) for k in range(128)] + [32.0], dtype="<f4")
    gains = exact_gains(counts, fit)
    index = max(range(len(fit)), key=gains.__getitem__)
    require(0 < index < len(fit) - 1, "calibration winner is on the fit boundary")
    center = float(fit[index])
    bank = np.asarray([center * (k / 512) for k in range(448, 577)], dtype="<f4")
    return {
        "protocol_sha256": sha256(PROTOCOL.read_bytes()).hexdigest(),
        "fit_source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "model_revision": checkpoint.REVISION,
        "wikitext_sha256": corpus.WIKITEXT_SHA256,
        "projection": projection,
        "split_seed": corpus.SPLIT_SEEDS["prose"],
        "window_seed": corpus.WINDOW_SEED,
        "calibration_parents": len(parents),
        "calibration_documents_sha256": source.json_sha256(recipe.identities(documents)),
        "calibration_windows_sha256": sha256(windows.tobytes()).hexdigest(),
        "calibration_bf16_sha256": sha256(words.tobytes()).hexdigest(),
        "calibration_samples": len(words),
        "calibration_fit_gain_sha256": source.json_sha256(gains),
        "calibration_fit_banks": len(fit),
        "calibration_fit_winner": index,
        "center": center,
        "bank_f32le_hex": bank.tobytes().hex(),
        "bank_sha256": sha256(bank.tobytes()).hexdigest(),
        "torch": str(torch.__version__),
        "transformers": source.transformers.__version__,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--wikitext", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(freeze(args.checkpoint, args.wikitext), indent=2, sort_keys=True))
