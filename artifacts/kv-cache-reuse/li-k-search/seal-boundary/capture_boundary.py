"""Capture registered before/after-seal calls with the original Qwen3 hook and prefill.

The model cache is external to the repository. No model code is downloaded for
execution. The hook records the tensors returned by the installed Qwen3 rotary
function and the V projection, rather than recomputing either quantity.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import time
from schedule import OLD as OLD_CAPTURE, OLD_MANIFEST, POSITIONS, TEXT, TOKENS, registration


MODEL = "Qwen/Qwen3-0.6B"
REVISION = "c1899de289a04d12100db370d81485cdf75e47ca"
TEXT_URL = "https://github.com/python/cpython/tree/v3.12.0/Lib"
LAYERS = (0, 13, 27)
QUERY_POSITIONS = POSITIONS


def sha(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--snapshot", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    assert args.threads == 4
    registered = registration()

    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    import numpy as np
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer
    from transformers.models.qwen3 import modeling_qwen3 as qwen3

    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    model_path = args.snapshot.resolve()
    assert model_path.name == REVISION
    assert sha(OLD_CAPTURE / "manifest.json") == OLD_MANIFEST
    old_manifest = json.loads((OLD_CAPTURE / "manifest.json").read_text())
    model_files = {p.name: sha(p) for p in sorted(model_path.iterdir()) if p.is_file()}
    assert model_files == old_manifest["model_files"]
    assert platform.python_version() == old_manifest["python"]
    assert {name: importlib.metadata.version(name) for name in old_manifest["versions"]} == old_manifest["versions"]
    assert sha(Path(qwen3.__file__)) == old_manifest["rotary_source_sha256"]
    assert torch.backends.cpu.get_cpu_capability() == old_manifest["torch_cpu_capability"]
    text_path = TEXT / "cpython-v3.12.0.txt"
    assert sha(text_path) == old_manifest["text_sha256"] and text_path.stat().st_size == 140294
    tokenizer = AutoTokenizer.from_pretrained(model_path, local_files_only=True,
                                             trust_remote_code=False)
    token_ids = tokenizer(text_path.read_text(encoding="utf-8"),
                          add_special_tokens=False)["input_ids"]
    if len(token_ids) < TOKENS:
        raise RuntimeError(f"Frozen text has only {len(token_ids)} tokens")
    token_ids = token_ids[:TOKENS]
    np.save(args.output / "input-ids.npy", np.asarray(token_ids, dtype="<u4"),
            allow_pickle=False)
    print(json.dumps({"phase": "inputs", "tokens": len(token_ids),
                      "text_sha256": sha(text_path), "revision": REVISION}),
          flush=True)

    model = AutoModelForCausalLM.from_pretrained(
        model_path, local_files_only=True, trust_remote_code=False,
        torch_dtype=torch.bfloat16, attn_implementation="sdpa",
    ).eval()
    assert model.config.head_dim == 128
    assert model.config.num_attention_heads == 16
    assert model.config.num_key_value_heads == 8
    assert all(p.device.type == "cpu" for p in model.parameters())
    assert all(p.dtype == torch.bfloat16 for p in model.parameters())

    current = {"layer": None, "position": 0, "length": 0}
    captures = {i: {"k": [], "v": [], "q": []} for i in LAYERS}
    original_rotary = qwen3.apply_rotary_pos_emb

    def words(tensor):
        assert tensor.dtype == torch.bfloat16
        return tensor.detach().contiguous().view(torch.uint16).cpu().numpy().copy()

    def rotary(*a, **kw):
        q, k = original_rotary(*a, **kw)
        layer = current["layer"]
        if layer in captures:
            assert q.shape[:2] == (1, 16) and k.shape[:2] == (1, 8)
            captures[layer]["k"].append(words(k[0, 0]))
            if current["length"] == 1 and current["position"] in QUERY_POSITIONS:
                captures[layer]["q"].append(words(q[0, :2, 0]))
        return q, k

    qwen3.apply_rotary_pos_emb = rotary
    hooks = []
    for layer_no, layer in enumerate(model.model.layers):
        def prehook(_module, _a, _kw, number=layer_no):
            current["layer"] = number
        hooks.append(layer.self_attn.register_forward_pre_hook(prehook, with_kwargs=True))
        if layer_no in captures:
            def vhook(_module, _a, out, number=layer_no):
                v = out.view(1, -1, 8, 128)
                captures[number]["v"].append(words(v[0, :, 0]))
            hooks.append(layer.self_attn.v_proj.register_forward_hook(vhook))

    start = time.monotonic()
    position = 0
    past = None
    steps = []
    try:
        with torch.inference_mode():
            while position < len(token_ids):
                if position in QUERY_POSITIONS:
                    length = 1
                else:
                    future = [p for p in QUERY_POSITIONS if p > position]
                    next_stop = min(future, default=len(token_ids))
                    length = min(1024, next_stop - position)
                assert length > 0
                current.update(position=position, length=length)
                ids = torch.tensor([token_ids[position:position + length]], dtype=torch.long)
                out = model.model(input_ids=ids, past_key_values=past,
                                  use_cache=True, return_dict=True)
                past = out.past_key_values
                position += length
                if length == 1:
                    for layer_no in LAYERS:
                        kcache, vcache = past[layer_no]
                        seen_k = np.concatenate(captures[layer_no]["k"], axis=0)
                        seen_v = np.concatenate(captures[layer_no]["v"], axis=0)
                        assert np.array_equal(words(kcache[0, 0]), seen_k)
                        assert np.array_equal(words(vcache[0, 0]), seen_v)
                event = {"position_after": position, "step_length": length,
                         "elapsed_seconds": round(time.monotonic() - start, 3)}
                steps.append({"position_after": position, "step_length": length})
                print(json.dumps(event), flush=True)
                del out
    finally:
        qwen3.apply_rotary_pos_emb = original_rotary
        for hook in hooks:
            hook.remove()

    arrays = {}
    for layer_no in LAYERS:
        layer_arrays = {
            "key_words": np.concatenate(captures[layer_no]["k"], axis=0).astype("<u2"),
            "value_words": np.concatenate(captures[layer_no]["v"], axis=0).astype("<u2"),
            "query_words": np.stack(captures[layer_no]["q"]).astype("<u2"),
            "query_positions": np.asarray(QUERY_POSITIONS, dtype="<u4"),
        }
        assert layer_arrays["key_words"].shape == (TOKENS, 128)
        assert layer_arrays["value_words"].shape == (TOKENS, 128)
        assert layer_arrays["query_words"].shape == (len(POSITIONS), 2, 128)
        path = args.output / f"layer-{layer_no:02}.npz"
        np.savez_compressed(path, **layer_arrays)
        arrays[path.name] = {
            "file_sha256": sha(path), "bytes": path.stat().st_size,
            "arrays": {name: {"shape": list(value.shape), "dtype": str(value.dtype),
                "sha256": hashlib.sha256(value.tobytes(order="C")).hexdigest()}
                for name, value in layer_arrays.items()},
        }
    manifest = {
        "model": MODEL, "revision": REVISION, "registration_sha256": registered,
        "model_files": model_files, "previous_manifest_sha256": OLD_MANIFEST,
        "text_url": TEXT_URL, "text_sha256": sha(text_path),
        "text_sources_sha256": sha(TEXT / "text-sources.json"),
        "input_ids_sha256": sha(args.output / "input-ids.npy"),
        "capture_script_sha256": sha(Path(__file__)),
        "design_sha256": sha(Path(__file__).with_name("plan.md")),
        "layers": list(LAYERS), "kv_group": 0, "query_heads": [0, 1],
        "native_group_size": 2, "head_dimension": 128,
        "dtype": "bfloat16", "attention_implementation": "sdpa", "device": "cpu",
        "threads": args.threads, "seed": 0, "training": False,
        "python": platform.python_version(), "platform": platform.platform(),
        "versions": {name: importlib.metadata.version(name) for name in
                     ("torch", "numpy", "transformers", "huggingface-hub", "safetensors")},
        "torch_cpu_capability": torch.backends.cpu.get_cpu_capability(),
        "rotary_source_sha256": sha(Path(qwen3.__file__)),
        "key_and_value_cache_word_equality": "checked at every registered singleton decoder step",
        "steps": steps, "captures": arrays,
    }
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"phase": "complete", "manifest_sha256": sha(args.output / "manifest.json")}),
          flush=True)


if __name__ == "__main__":
    main()
