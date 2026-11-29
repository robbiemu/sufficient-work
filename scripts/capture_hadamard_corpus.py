#!/usr/bin/env python3
r"""Capture CPU float32 Qwen projection inputs from pinned public corpora.

Use the checkpoint pinned by capture_hadamard_layers.py. Fetch the two corpus
files from their published sources:

    curl -fL -o wikitext-train.parquet \
        'https://huggingface.co/datasets/Salesforce/wikitext/resolve/b08601e04326c79dfdd32d625aee71d232d685c3/wikitext-2-raw-v1/train-00000-of-00001.parquet?download=true'
    curl -fL -O https://www.python.org/ftp/python/3.12.10/Python-3.12.10.tar.xz
    python scripts/capture_hadamard_corpus.py --checkpoint CHECKPOINT \
        --wikitext wikitext-train.parquet --cpython Python-3.12.10.tar.xz --output fixture.npz

The script uses the dependencies of capture_hadamard_layers.py and PyArrow.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
from dataclasses import dataclass
import hashlib
import io
from itertools import accumulate
import json
from pathlib import Path, PurePosixPath
import platform
import random
import re
import tarfile
import tokenize
import unicodedata

import numpy as np
import pyarrow
import pyarrow.parquet as pq
import safetensors
import tokenizers
import torch
import transformers
from safetensors import safe_open
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_layers import (
    CHECKPOINT_SHA256,
    MODEL_ID,
    PROJECTION_NAMES,
    REVISION,
    save_fixture,
    sha256_file,
)


WIKITEXT_URL = (
    "https://huggingface.co/datasets/Salesforce/wikitext/resolve/"
    "b08601e04326c79dfdd32d625aee71d232d685c3/wikitext-2-raw-v1/train-00000-of-00001.parquet"
)
WIKITEXT_SHA256 = "e83889baabc497075506f91975be5fac0d45c5290b6b20582c8cd1e853d0c9f7"
CPYTHON_URL = "https://www.python.org/ftp/python/3.12.10/Python-3.12.10.tar.xz"
CPYTHON_SHA256 = "07ab697474595e06f06647417d3c7fa97ded07afc1a7e4454c5639919b46eaea"
TITLE_ROW = re.compile(r" = ([^=\n]+) = \n")
EXCLUDED_CODE_DIRS = {"test", "tests", "idle_test", "site-packages", "__pycache__"}
PROJECTIONS = (*PROJECTION_NAMES, "model.layers.4.self_attn.o_proj", "model.layers.4.mlp.down_proj")
SPLIT_SIZES = {"cal": 24, "val": 96, "test": 96}
SPLIT_SEEDS = {"prose": 20261129, "code": 20261130}
WINDOW_SEED = 20261128
PREFIX_TOKENS = 48
ROWS_PER_DOCUMENT = 12
CAPTURE_TOKENS = PREFIX_TOKENS + ROWS_PER_DOCUMENT
WINDOW_TOKENS = CAPTURE_TOKENS + 1
BATCH_DOCUMENTS = 12
THREADS = 4


@dataclass(frozen=True)
class Document:
    id: str
    parent: str
    source_row: int | None
    source_token_start: int
    tokens: list[int]


def token_window(document_id, parent, passages, tokenizer):
    """Choose a fixed window across the legal starts of a parent's passages."""
    passages = list(passages)
    if not passages:
        return None
    encodings = tokenizer([text for _, text in passages], add_special_tokens=False)["input_ids"]
    eligible = [(row, tokens) for (row, _), tokens in zip(passages, encodings) if len(tokens) >= WINDOW_TOKENS]
    stops = list(accumulate(len(tokens) - WINDOW_TOKENS + 1 for _, tokens in eligible))
    if not stops:
        return None
    offset = random.Random(f"{WINDOW_SEED}:{document_id}").randrange(stops[-1])
    passage = bisect_right(stops, offset)
    start = offset - (stops[passage - 1] if passage else 0)
    row, tokens = eligible[passage]
    window = tokens[start:start + WINDOW_TOKENS]
    return Document(document_id, parent, row, start, window)


def prose_pool(path, tokenizer):
    rows = pq.read_table(path, columns=["text"])["text"].to_pylist()
    headings = []
    for row in range(1, len(rows) - 1):
        title = TITLE_ROW.fullmatch(rows[row])
        if title and not rows[row - 1].strip() and not rows[row + 1].strip():
            headings.append((row, title[1]))
    if len(headings) != 600:
        raise ValueError(f"Expected 600 WikiText-2 training articles, found {len(headings)}")
    parent_keys = [unicodedata.normalize("NFKC", title).strip().casefold() for _, title in headings]
    if len(set(parent_keys)) != len(headings):
        raise ValueError("WikiText parent article titles must be distinct")

    eligible = []
    end_rows = [row for row, _ in headings[1:]] + [len(rows)]
    for index, ((heading, title), end) in enumerate(zip(headings, end_rows)):
        passages = (
            (row, rows[row]) for row in range(heading + 1, end)
            if rows[row].strip() and not rows[row].lstrip().startswith("=")
        )
        document = token_window(f"wikitext2/train/article-{index:03d}", title, passages, tokenizer)
        if document is not None:
            eligible.append(document)
    return eligible


def code_pool(path, tokenizer):
    sources = []
    with tarfile.open(path, "r|xz") as archive:
        for member in archive:
            parts = PurePosixPath(member.name).parts
            if not (
                member.isfile()
                and parts[:2] == ("Python-3.12.10", "Lib")
                and parts[-1].endswith(".py")
                and EXCLUDED_CODE_DIRS.isdisjoint(parts[2:-1])
            ):
                continue
            data = archive.extractfile(member).read()
            sources.append(("/".join(parts[1:]), data))

    eligible = []
    file_digests = set()
    for name, data in sorted(sources):
        digest = hashlib.sha256(data).digest()
        if digest in file_digests:
            continue
        file_digests.add(digest)
        encoding, _ = tokenize.detect_encoding(io.BytesIO(data).readline)
        document = token_window(f"cpython-3.12.10/{name}", name, [(None, data.decode(encoding))], tokenizer)
        if document is not None:
            eligible.append(document)
    return eligible


def split_documents(pools):
    rows = []
    for domain, pool in pools.items():
        shuffled = sorted(pool, key=lambda document: document.id)
        if len({document.id for document in shuffled}) != len(shuffled) or len(shuffled) < sum(SPLIT_SIZES.values()):
            raise ValueError(f"Insufficient distinct eligible {domain} parent documents")
        random.Random(SPLIT_SEEDS[domain]).shuffle(shuffled)
        start = 0
        for split, count in SPLIT_SIZES.items():
            rows.extend((domain, split, document) for document in shuffled[start:start + count])
            start += count
    return rows


class FinishedCapture(Exception):
    """Raised after the last required projection's pre-hook records its input."""


def capture_projections(model, projections, token_windows):
    count = len(token_windows) * ROWS_PER_DOCUMENT
    captures = [np.empty((count, module.in_features), dtype=np.float32) for module in projections]
    active_batch = [0, 0]
    called = set()

    def record_input(index):
        def hook(module, input_tuple):
            start, stop = active_batch
            inputs, = input_tuple
            expected = (stop - start, CAPTURE_TOKENS, module.in_features)
            if index in called or tuple(inputs.shape) != expected or inputs.dtype != torch.float32:
                raise RuntimeError(f"Expected one float32 activation of shape {expected} for {PROJECTIONS[index]}")
            capture = inputs[:, PREFIX_TOKENS:, :].reshape(-1, module.in_features).numpy()
            captures[index][start * ROWS_PER_DOCUMENT:stop * ROWS_PER_DOCUMENT] = capture
            called.add(index)
            if len(called) == len(projections):
                raise FinishedCapture

        return hook

    hooks = [module.register_forward_pre_hook(record_input(index)) for index, module in enumerate(projections)]
    try:
        with torch.inference_mode():
            for start in range(0, len(token_windows), BATCH_DOCUMENTS):
                stop = min(start + BATCH_DOCUMENTS, len(token_windows))
                active_batch[:] = start, stop
                called.clear()
                input_ids = torch.from_numpy(np.ascontiguousarray(token_windows[start:stop, :CAPTURE_TOKENS]))
                try:
                    model.base_model(input_ids=input_ids, use_cache=False)
                except FinishedCapture:
                    continue
                raise RuntimeError(f"Only captured {len(called)} of {len(projections)} projections")
    finally:
        for hook in hooks:
            hook.remove()
    return captures


def verify_file(path, expected_digest):
    digest = sha256_file(path)
    if digest != expected_digest:
        raise ValueError(f"SHA-256 for {path} was {digest}, expected {expected_digest}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("checkpoint", "wikitext", "cpython", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()

    verify_file(args.wikitext, WIKITEXT_SHA256)
    verify_file(args.cpython, CPYTHON_SHA256)
    for name, expected_digest in CHECKPOINT_SHA256.items():
        verify_file(args.checkpoint / name, expected_digest)

    torch.set_num_threads(THREADS)
    torch.set_float32_matmul_precision("highest")
    tokenizer = AutoTokenizer.from_pretrained(args.checkpoint, local_files_only=True, use_fast=True, verbose=False)
    pools = {"prose": prose_pool(args.wikitext, tokenizer), "code": code_pool(args.cpython, tokenizer)}
    populations = {domain: len(pool) for domain, pool in pools.items()}
    selected = split_documents(pools)
    print(f"Eligible parents {populations}. Capturing {SPLIT_SIZES} for each domain.", flush=True)

    model, loading_info = AutoModelForCausalLM.from_pretrained(
        args.checkpoint,
        attn_implementation="eager",
        dtype=torch.float32,
        local_files_only=True,
        output_loading_info=True,
        use_safetensors=True,
    )
    if any(loading_info.values()):
        raise RuntimeError(f"Checkpoint did not load cleanly: {loading_info}")
    model.eval()
    projections = [model.get_submodule(name) for name in PROJECTIONS]
    if any(not isinstance(module, torch.nn.Linear) for module in projections):
        raise TypeError("Each capture target must be a torch.nn.Linear module")

    domains, splits, documents = zip(*selected)
    windows = np.array([document.tokens for document in documents], dtype=np.int64)
    window_doc_ids = np.array([document.id for document in documents])
    arrays = {
        "doc_ids": np.repeat(window_doc_ids, ROWS_PER_DOCUMENT),
        "splits": np.repeat(splits, ROWS_PER_DOCUMENT),
        "domains": np.repeat(domains, ROWS_PER_DOCUMENT),
        "projection_names": np.array(PROJECTIONS),
        "token_ids": windows[:, PREFIX_TOKENS:CAPTURE_TOKENS].reshape(-1),
        "token_positions": np.tile(np.arange(PREFIX_TOKENS, CAPTURE_TOKENS), len(documents)),
        "token_windows": windows,
        "window_doc_ids": window_doc_ids,
        "window_splits": np.array(splits),
        "window_domains": np.array(domains),
    }
    captures = capture_projections(model, projections, windows)
    projection_metadata = []
    with safe_open(args.checkpoint / "model.safetensors", framework="pt", device="cpu") as checkpoint:
        for index, (name, module, inputs) in enumerate(zip(PROJECTIONS, projections, captures)):
            weight = module.weight.detach()
            original = checkpoint.get_tensor(f"{name}.weight")
            if original.dtype != torch.bfloat16 or not torch.equal(weight, original.float()):
                raise RuntimeError(f"Loaded float32 weight for {name} differs from the checkpoint bfloat16 values")
            tensors = {"x": inputs, "w": weight.numpy()}
            if module.bias is not None:
                bias = module.bias.detach()
                original_bias = checkpoint.get_tensor(f"{name}.bias")
                if original_bias.dtype != torch.bfloat16 or not torch.equal(bias, original_bias.float()):
                    raise RuntimeError(f"Loaded float32 bias for {name} differs from the checkpoint bfloat16 values")
                tensors["b"] = bias.numpy()
            if not all(np.isfinite(array).all() for array in tensors.values()):
                raise RuntimeError(f"Captured projection arrays must be finite for {name}")
            arrays.update({f"p{index}_{key}": array for key, array in tensors.items()})
            projection_metadata.append({"name": name, "weight_shape": list(weight.shape), "bias": "b" in tensors})

    metadata = {
        "model_id": MODEL_ID,
        "revision": REVISION,
        "source": f"https://huggingface.co/{MODEL_ID}/tree/{REVISION}",
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "checkpoint_weight_dtype": "bfloat16",
        "capture_dtype": "float32",
        "device": "cpu",
        "attention_implementation": "eager",
        "projections": projection_metadata,
        "prefix_tokens": PREFIX_TOKENS,
        "rows_per_document": ROWS_PER_DOCUMENT,
        "tokens_per_window": WINDOW_TOKENS,
        "batch_documents": BATCH_DOCUMENTS,
        "documents_per_split_per_domain": SPLIT_SIZES,
        "eligible_parent_pools": populations,
        "sampling": {
            "split_seeds": SPLIT_SEEDS,
            "window_seed": WINDOW_SEED,
            "window_rule": "Independently fix one pseudorandom 61-token window per parent, choosing an offset from the union of legal starts in its eligible passages before the split permutation.",
            "split_rule": "Sort eligible parent IDs, shuffle each domain once with Python Random.shuffle using its split seed, then take consecutive disjoint calibration, validation, and test segments in that order.",
        },
        "corpora": {
            "prose": {
                "url": WIKITEXT_URL, "sha256": WIKITEXT_SHA256, "license": "CC BY-SA 3.0 / GFDL",
                "parent": "WikiText-2 raw train article separated by a level-one heading with empty adjacent rows",
                "eligible_passage": "One unmodified nonempty body line that does not start with an equals sign after left trimming and has at least 61 tokens",
            },
            "code": {
                "url": CPYTHON_URL, "sha256": CPYTHON_SHA256, "license": "Python Software Foundation License Version 2",
                "parent": "Distinct-by-content Lib .py source files, keeping the first sorted path for identical bytes",
                "eligible_passage": "Full source file with at least 61 tokens decoded with its declared Python source encoding",
                "excluded_directory_components": sorted(EXCLUDED_CODE_DIRS),
            },
        },
        "versions": {
            "platform": platform.platform(), "python": platform.python_version(), "numpy": np.__version__,
            "pyarrow": pyarrow.__version__, "safetensors": safetensors.__version__, "tokenizers": tokenizers.__version__,
            "torch": torch.__version__, "torch_threads": torch.get_num_threads(), "transformers": transformers.__version__,
        },
    }
    metadata["documents"] = [
        {"id": document.id, "parent": document.parent, "source_row": document.source_row,
         "source_token_start": document.source_token_start, "domain": domain, "split": split}
        for domain, split, document in selected
    ]
    arrays["metadata_json"] = np.array(json.dumps(metadata, sort_keys=True))
    save_fixture(args.output, arrays)
    del metadata["documents"]
    print(json.dumps({**metadata, "fixture_sha256": sha256_file(args.output)}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
