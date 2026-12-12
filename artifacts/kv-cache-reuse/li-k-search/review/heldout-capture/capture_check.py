"""Replay the frozen Holmes tokens and read native Q/K/V at the PyTorch SDPA call.

Adapted from ../native-screen/capture_check.py. The producer is never imported.
"""
import argparse
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform

import numpy as np
import torch
import torch.nn.functional as functional
from transformers import AutoModelForCausalLM, AutoTokenizer
from transformers.integrations import sdpa_attention
from transformers.models.qwen3 import modeling_qwen3


SEARCH = Path(__file__).resolve().parents[2]
HELDOUT = SEARCH / "heldout-native" / "capture"
DEVELOPMENT = SEARCH / "native-screen" / "capture"
MANIFEST_HASH = "82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536"
REVISION = "c1899de289a04d12100db370d81485cdf75e47ca"
LAYERS = (0, 13, 27)
POSITIONS = (4096, 4097, 16384, 16385)
ENDS = (1024, 2048, 3072, 4096, 4097, 4098, *range(5122, 15363, 1024),
        16384, 16385, 16386)


def file_hash(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def checked_words(tensor, expected):
    assert tensor.device.type == "cpu" and tensor.dtype == torch.bfloat16
    words = tensor.contiguous().view(torch.uint16).numpy()
    assert expected.dtype == np.dtype("<u2") and np.array_equal(words, expected)
    return sha256(words.tobytes()).hexdigest()


def same_bf16_words(left, right):
    assert left.dtype == right.dtype == torch.bfloat16
    return torch.equal(left.contiguous().view(torch.uint16), right.contiguous().view(torch.uint16))


def tokenize(tokenizer, capture, filename):
    book = (capture / filename).read_text(encoding="utf-8")
    tokens = tokenizer.encode(book, add_special_tokens=False, verbose=False)
    ids = np.load(capture / "input-ids.npy", allow_pickle=False)
    assert ids.shape == (ENDS[-1],) and ids.dtype == np.dtype("<u4")
    assert np.array_equal(tokens[:ENDS[-1]], ids)
    return ids, {"text_sha256": file_hash(capture / filename),
                 "input_ids_npy_sha256": file_hash(capture / "input-ids.npy"),
                 "all_text_token_count": len(tokens), "used_tokens": len(ids)}


def check_mask(mask, is_causal, start, end, explicit_bias):
    if start == 0:
        assert mask is None and is_causal
        return "causal flag on square attention"
    if end - start == 1:
        assert mask is None and not is_causal
        return "all available keys belong to the single query's prefix"
    assert not is_causal and mask.dtype == torch.bfloat16
    assert mask.shape == (1, 1, end - start, end)
    assert torch.equal(mask[0, 0], explicit_bias)
    return "full additive causal mask"


def replay(model, ids, archives):
    native = functional.scaled_dot_product_attention
    observations = []
    steps = []
    active = None
    past = None
    start = 0

    def enter_layer(module, _inputs):
        nonlocal active
        assert active is None and module.layer_idx == len(calls)
        active = module.layer_idx

    def sdpa(query, key, value, **kwargs):
        nonlocal active
        assert active is not None
        assert query.shape == (1, 16, end - start, 128)
        assert key.shape == value.shape == (1, 16, end, 128)
        assert all(t.dtype == torch.bfloat16 and t.device.type == "cpu"
                   for t in (query, key, value))
        assert kwargs["scale"] == 128 ** -0.5 and kwargs["dropout_p"] == 0
        kind = check_mask(kwargs["attn_mask"], kwargs["is_causal"], start, end, explicit_bias)
        calls.append((active, kind))
        if start in POSITIONS and active in LAYERS:
            expected = archives[active]
            assert end == start + 1
            assert same_bf16_words(key[0, 0], key[0, 1]) and same_bf16_words(value[0, 0], value[0, 1])
            query_hashes = [checked_words(query[0, head, 0],
                                          expected["query_words"][POSITIONS.index(start), head])
                            for head in (0, 1)]
            selected[active] = {
                "layer": active, "query_position": start, "cache_rows": end,
                "SDPA_query_sha256_heads_0_1": query_hashes,
                "SDPA_and_native_cache_K_prefix_sha256": checked_words(
                    key[0, 0], expected["key_words"][:end]),
                "SDPA_and_native_cache_V_prefix_sha256": checked_words(
                    value[0, 0], expected["value_words"][:end]),
            }
        active = None
        return native(query, key, value, **kwargs)

    hooks = [block.self_attn.register_forward_pre_hook(enter_layer) for block in model.model.layers]
    functional.scaled_dot_product_attention = sdpa
    try:
        with torch.inference_mode():
            for end in ENDS:
                calls = []
                selected = {}
                explicit_bias = None
                if start > 0 and end - start > 1:
                    # Row i represents absolute position start+i. Only columns
                    # greater than that index receive the native BF16 mask value.
                    minimum = torch.finfo(torch.bfloat16).min
                    explicit_bias = torch.triu(torch.full((end - start, end), minimum,
                                                          dtype=torch.bfloat16), diagonal=start + 1)
                token_batch = torch.tensor(ids[start:end], dtype=torch.long)[None, :]
                result = model.model(input_ids=token_batch, past_key_values=past,
                                     use_cache=True, return_dict=True)
                past = result.past_key_values
                assert active is None and past.get_seq_length() == end
                assert [number for number, _ in calls] == list(range(28))
                assert len({kind for _, kind in calls}) == 1
                steps.append({"start": start, "end_exclusive": end, "rows": end - start,
                              "SDPA_calls_checked": len(calls), "mask": calls[0][1]})
                if start in POSITIONS:
                    assert set(selected) == set(LAYERS)
                    for number in LAYERS:
                        k, v = past[number]
                        assert k.shape == v.shape == (1, 8, end, 128)
                        rec = selected[number]
                        assert checked_words(k[0, 0], archives[number]["key_words"][:end]) == rec[
                            "SDPA_and_native_cache_K_prefix_sha256"]
                        assert checked_words(v[0, 0], archives[number]["value_words"][:end]) == rec[
                            "SDPA_and_native_cache_V_prefix_sha256"]
                        observations.append(rec)
                start = end
                del result
    finally:
        functional.scaled_dot_product_attention = native
        for hook in hooks:
            hook.remove()
    assert len(steps) == 20 and len(observations) == 12
    return steps, observations


def run(snapshot):
    assert file_hash(HELDOUT / "manifest.json") == MANIFEST_HASH
    manifest = json.loads((HELDOUT / "manifest.json").read_text())
    assert snapshot.name == manifest["revision"] == REVISION
    files = {p.name: file_hash(p) for p in sorted(snapshot.iterdir()) if p.is_file()}
    assert files == manifest["model_files"]
    assert file_hash(modeling_qwen3.__file__) == manifest["rotary_source_sha256"]
    versions = {name: version(name) for name in manifest["versions"]}
    assert versions == manifest["versions"] and platform.python_version() == manifest["python"]
    assert torch.backends.cpu.get_cpu_capability() == manifest["torch_cpu_capability"]
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    assert torch.get_num_threads() == 4 and torch.get_num_interop_threads() == 1
    zero = torch.tensor([0x0000, 0x8000], dtype=torch.uint16).view(torch.bfloat16)
    zero_control = {"BF16_numeric_equality": torch.equal(zero[:1], zero[1:]),
                    "uint16_word_equality": same_bf16_words(zero[:1], zero[1:])}
    assert zero_control == {"BF16_numeric_equality": True, "uint16_word_equality": False}
    tokenizer = AutoTokenizer.from_pretrained(snapshot, local_files_only=True, trust_remote_code=False)
    ids, holmes = tokenize(tokenizer, HELDOUT, "gutenberg-1661.txt")
    old_ids, alice = tokenize(tokenizer, DEVELOPMENT, "gutenberg-11.txt")
    assert holmes["text_sha256"] == manifest["text_sha256"]
    assert holmes["input_ids_npy_sha256"] == manifest["input_ids_sha256"]
    different_ids = np.flatnonzero(ids != old_ids)
    assert len(different_ids)
    model = AutoModelForCausalLM.from_pretrained(
        snapshot, torch_dtype=torch.bfloat16, attn_implementation="sdpa",
        local_files_only=True, trust_remote_code=False).eval()
    assert all(p.device.type == "cpu" and p.dtype == torch.bfloat16 for p in model.parameters())
    assert all(not module.training for module in model.modules())
    assert model.config._attn_implementation == "sdpa"
    assert len(model.model.layers) == 28 and model.config.num_key_value_heads == 8
    assert model.config.num_attention_heads == 16 and model.config.head_dim == 128
    archives = {}
    for layer in LAYERS:
        with np.load(HELDOUT / f"layer-{layer:02}.npz", allow_pickle=False) as data:
            archives[layer] = {name: data[name] for name in data.files}
        assert archives[layer]["query_positions"].tolist() == list(POSITIONS)
    steps, observations = replay(model, ids, archives)
    assert [(step["end_exclusive"], step["rows"]) for step in steps] == [
        (step["position_after"], step["step_length"]) for step in manifest["steps"]]
    return {"capture_manifest_sha256": MANIFEST_HASH, "model": manifest["model"],
            "revision": REVISION, "snapshot_files_SHA256": files,
            "python": platform.python_version(), "platform": platform.platform(), "versions": versions,
            "tokenizers_version": version("tokenizers"), "CPU_capability": manifest["torch_cpu_capability"],
            "threads": 4, "interop_threads": 1, "seed": 0, "signed_zero_control": zero_control,
            "qwen3_source_sha256": file_hash(modeling_qwen3.__file__),
            "sdpa_adapter_source_sha256": file_hash(sdpa_attention.__file__),
            "holmes": holmes, "alice": alice, "aligned_different_token_ids": int(len(different_ids)),
            "first_different_token_position": int(different_ids[0]), "steps": steps,
            "SDPA_calls_checked": sum(step["SDPA_calls_checked"] for step in steps),
            "observations": observations}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.snapshot), indent=2) + "\n")
