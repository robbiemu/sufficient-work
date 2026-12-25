#!/usr/bin/env python3
"""Offline C2a attention-output panels. Compare layer 12 to the original capture."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch
import transformers
from transformers import AutoModelForCausalLM, AutoTokenizer

from capture_hadamard_layers import (CHECKPOINT_SHA256, DOCUMENTS, MODEL_ID, PREFIX_TOKENS,
                                     REVISION, model_inputs, projection_inputs, save_fixture, sha256_file)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="original traces and checkpoint/ directory")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    checkpoint = args.input / "checkpoint"
    for name, expected in CHECKPOINT_SHA256.items():
        if sha256_file(checkpoint / name) != expected:
            raise ValueError(f"checkpoint hash mismatch for {name}")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    tokenizer = AutoTokenizer.from_pretrained(checkpoint, local_files_only=True)
    model, loading = AutoModelForCausalLM.from_pretrained(
        checkpoint, attn_implementation="eager", dtype=torch.float32, local_files_only=True,
        output_loading_info=True, use_safetensors=True)
    if any(loading.values()):
        raise RuntimeError(f"incomplete checkpoint load: {loading}")
    model.eval()
    ids = model_inputs(tokenizer)
    layers = [12, 4, 20]
    names = [f"model.layers.{layer}.self_attn.o_proj" for layer in layers]
    modules = [model.get_submodule(name) for name in names]
    captured = projection_inputs(model, modules, ids)
    pins = json.loads((Path(__file__).resolve().parents[1] / "artifacts/tc_spark_trace_manifest.json").read_text())
    result = dict(files={}, comparison={}, checkpoint=CHECKPOINT_SHA256, torch=torch.__version__,
                  transformers=transformers.__version__, numpy=np.__version__, threads=torch.get_num_threads(),
                  script_sha256=sha256_file(Path(__file__)), helper_sha256=sha256_file(
                      Path(__file__).with_name("capture_hadamard_layers.py")))
    for layer, name, module, inputs in zip(layers, names, modules, captured, strict=True):
        weight = module.weight.detach().numpy()
        # projection_inputs has already removed the prefix. Remove the last
        # token of each document as in capture_tc_traces.rows.
        by_doc = inputs.reshape(len(ids), ids.shape[1] - PREFIX_TOKENS, -1)[:, :-1]
        for split in ("in", "shift"):
            which = [i for i, (s, _, _) in enumerate(DOCUMENTS) if s == split]
            x = by_doc[which].reshape(-1, weight.shape[1])
            if x.shape != (248, 896) or not np.isfinite(x).all():
                raise ValueError("unexpected capture")
            meta = dict(model=MODEL_ID, revision=REVISION, projection=name, split=split,
                        positions=[PREFIX_TOKENS, ids.shape[1]-2],
                        candidate_documents=[DOCUMENTS[i][1] for i in which])
            if layer == 12:
                prior = args.input / f"calibration_{split}_p0.npz"
                pin = pins["files"][prior.name]
                if sha256_file(prior) != pin["sha256"] or any(pin["metadata"][k] != v for k, v in meta.items()):
                    raise ValueError("development capture changed")
                with np.load(prior, allow_pickle=False) as ref:
                    if not np.array_equal(weight, ref["weight"]):
                        raise ValueError("different weights")
                    delta = x.astype(np.float64) - ref["activations"]
                    result["comparison"][split] = dict(original_sha256=pin["sha256"], weight_match=True,
                                                        changed=int(np.count_nonzero(delta)),
                                                        max_abs=float(np.abs(delta).max()))
            path = args.output / f"calibration_{split}_layer{layer}.npz"
            if path.exists():
                raise FileExistsError(path)
            save_fixture(path, dict(activations=x, weight=weight, manifest=np.array(json.dumps(meta, sort_keys=True))))
            result["files"][path.name] = dict(sha256=sha256_file(path), metadata=meta,
                                              shapes=dict(activations=list(x.shape), weight=list(weight.shape)))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
