"""Capture fixed Qwen2.5 projection inputs on CPU. Keep all arrays in scratch."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import random
import sys
from time import perf_counter

import numpy as np
import pyarrow
from safetensors import safe_open
import tokenizers
import torch
from transformers import AutoConfig, AutoModelForCausalLM
import transformers

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from capture_hadamard_corpus import (BATCH_DOCUMENTS, CAPTURE_TOKENS, CPYTHON_SHA256,
                                     PROJECTIONS, ROWS_PER_DOCUMENT, SPLIT_SEEDS,
                                     WIKITEXT_SHA256, capture_projections, code_pool,
                                     prose_pool, sha256_file, verify_file)

MODEL = "Qwen/Qwen2.5-1.5B-Instruct"
REVISION = "989aa7980e4cf806f80c7fef2b1adb7bc71aa306"
MODEL_FILES = {
    "config.json": "98d2ff8cc47488d08a2b0b3acf4eb99ef210779b42bd48605f6b8e36acdbf670",
    "model.safetensors": "dd924a11b4c220f385b51ffa522daea7c9f3d850e31b162bb5661df483c6d3ee",
}
DATA_FILES = {
    "tokenizer.json": "c0382117ea329cdf097041132f6d735924b697924d6f6fc3945713e96ce87539",
    "wikitext-train.parquet": WIKITEXT_SHA256,
    "Python-3.12.10.tar.xz": CPYTHON_SHA256,
}
CAL = 24


def schedule(data):
    tokenizer = tokenizers.Tokenizer.from_file(str(data / "tokenizer.json"))

    def encode(lines, add_special_tokens):
        encoded = tokenizer.encode_batch(lines, add_special_tokens=add_special_tokens)
        return {"input_ids": [x.ids for x in encoded]}

    pools = {"prose": prose_pool(data / "wikitext-train.parquet", encode),
             "code": code_pool(data / "Python-3.12.10.tar.xz", encode)}
    for domain, pool in pools.items():
        pool.sort(key=lambda p: p.id)
        random.Random(SPLIT_SEEDS[domain]).shuffle(pool)
    seen, ids, rows = set(), set(), []
    for split in ("cal", "test"):
        for domain, pool in pools.items():
            for doc in pool[:CAL] if split == "cal" else pool[CAL:]:
                model_input = tuple(doc.tokens[:CAPTURE_TOKENS])
                if doc.id in ids or model_input in seen:
                    if split == "cal":
                        raise ValueError("repeated calibration document or input")
                    continue
                seen.add(model_input)
                ids.add(doc.id)
                rows.append((split, domain, doc))
    return rows, {d: len(pool) for d, pool in pools.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--smoke", action="store_true", help="capture two parents per cell")
    args = parser.parse_args()
    start = perf_counter()
    args.out.mkdir()
    for parent, files in [(args.checkpoint, MODEL_FILES), (args.data, DATA_FILES)]:
        for name, digest in files.items():
            verify_file(parent / name, digest)
    rows, pools = schedule(args.data)
    if args.smoke:
        rows = [row for split in ("cal", "test") for domain in pools
                for row in [r for r in rows if r[:2] == (split, domain)][:2]]
    print(f"Pool {pools}, selected {len(rows)} parents", flush=True)
    windows = np.asarray([doc.tokens for _, _, doc in rows], dtype="<i8")
    meta = {
        "model": MODEL, "revision": REVISION, "model_files": MODEL_FILES, "data": DATA_FILES,
        "python": platform.python_version(), "torch": torch.__version__, "transformers": transformers.__version__,
        "numpy": np.__version__, "pyarrow": pyarrow.__version__, "tokenizers": tokenizers.__version__,
        "threads": 2, "smoke": args.smoke, "pools": pools, "batch_parents": BATCH_DOCUMENTS,
        "projections": PROJECTIONS, "rows_per_parent": ROWS_PER_DOCUMENT,
        "windows_sha256": sha256(windows.tobytes()).hexdigest(),
        "parents": [[s, d, doc.id, sha256(x[:CAPTURE_TOKENS].tobytes()).hexdigest()]
                    for (s, d, doc), x in zip(rows, windows)],
        "sources": {path.name: sha256_file(path) for path in
                    (HERE / "capture.py", HERE / "plan.md", SCRIPTS / "capture_hadamard_corpus.py",
                     SCRIPTS / "capture_hadamard_layers.py")},
        "arrays": {},
    }
    prepared = perf_counter()
    torch.set_num_threads(meta["threads"])
    torch.set_float32_matmul_precision("highest")
    # No later layer can affect a hook on the first thirteen decoder blocks.
    config = AutoConfig.from_pretrained(args.checkpoint, local_files_only=True)
    config.num_hidden_layers = 13
    model, info = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, config=config, dtype=torch.float32, output_loading_info=True,
        local_files_only=True, attn_implementation="eager", use_safetensors=True)
    unexpected = set(info.pop("unexpected_keys"))
    if (any(info.values()) or any(not k.startswith("model.layers.")
                                  or int(k.split(".")[2]) < 13 for k in unexpected)):
        raise RuntimeError("missing, mismatched or unexpected checkpoint tensors")
    model.eval()
    targets = [model.get_submodule(name) for name in PROJECTIONS]
    loaded = perf_counter()
    with safe_open(args.checkpoint / "model.safetensors", framework="pt", device="cpu") as source:
        for name, module in zip(PROJECTIONS, targets):
            weight = source.get_tensor(name + ".weight")
            if (weight.dtype != torch.bfloat16 or not torch.equal(module.weight, weight.float())
                    or module.bias is not None or module.in_features % 128):
                raise ValueError("expected a matching bias-free weight with complete groups")
    ncal = sum(split == "cal" for split, _, _ in rows) * ROWS_PER_DOCUMENT

    def save(name, array):
        if array.dtype != np.float32 or not np.isfinite(array).all():
            raise ValueError("nonfinite or non-FP32 array")
        path = args.out / (name + ".npy")
        np.save(path, array, allow_pickle=False)
        meta["arrays"][name] = {"shape": array.shape, "sha256": sha256_file(path)}

    activations = capture_projections(model, targets, windows)
    captured = perf_counter()
    for i, (module, x) in enumerate(zip(targets, activations)):
        save(f"w{i}", module.weight.detach().numpy())
        save(f"cal{i}", x[:ncal])
        save(f"test{i}", x[ncal:])
    meta["seconds"] = {"prepare": prepared - start, "load": loaded - prepared,
                       "verify_capture": captured - loaded, "save": perf_counter() - captured}
    (args.out / "capture.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")
    print("Capture complete", meta["seconds"], flush=True)


if __name__ == "__main__":
    main()
