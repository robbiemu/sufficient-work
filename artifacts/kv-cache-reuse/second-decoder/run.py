"""Capture native SmolLM2 BF16 operands and replay exact layer-zero storage."""

import argparse
from copy import copy
import hashlib
import json
from pathlib import Path
import platform
import sys
import zlib

import numpy as np
import safetensors
import tokenizers
import torch
import transformers
from transformers import AutoModelForCausalLM

sys.dont_write_bytecode = True
REUSE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REUSE / "generalization"), str(REUSE / "layer0")]
from exact_formats import as_rows, distinct_rows, page_models
from store import CACHE_ENTRIES, TILE, as_bf16, factors, read_store, rotate, words, write_store


MODEL = "HuggingFaceTB/SmolLM2-135M-Instruct"
REVISION = "ee72e5415c002e8fc0566a191a07c0b2b708875a"
CHECKPOINT = {
    "config.json": "8eb740e8bbe4cff95ea7b4588d17a2432deb16e8075bc5828ff7ba9be94d982a",
    "model.safetensors": "5af571cbf074e6d21a03528d2330792e532ca608f24ac70a143f6b369968ab8c",
    "tokenizer.json": "9ca9acddb6525a194ec8ac7a87f24fbba7232a9a15ffa1af0c1224fcd888e47c",
}
BOOKS = {
    26239: {
        "url": "https://storage.googleapis.com/deepmind-gutenberg/test/26239.txt?generation=1568646214804082",
        "sha256": "550798583dc17a1b7f7300591a6531d1f0a3440b6d530c331186814225a36344",
    },
    28988: {
        "url": "https://storage.googleapis.com/deepmind-gutenberg/test/28988.txt?generation=1568646214411391",
        "sha256": "5ba1eb22b96320155afd942871f76b1f040d4918d9871a1d4b854176c7015567",
    },
}
JOBS = (
    ("pg19-26239-whole", 26239, (4096,)),
    ("pg19-26239-chunked", 26239, (1024, 1, 1023, 1024, 1024)),
    ("pg19-28988-chunked", 28988, (1024, 1024, 1024, 1024)),
    ("cycle-257", None, (256, 1, 767, 1024, 1024, 1024)),
)
LAYERS = (0, 1, 2, 4)
PREFILL = 4096
GENERATED = 16
MIN_TAIL = 64


def file_sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def digest(array):
    return hashlib.sha256(array.tobytes()).hexdigest()


def require_sha(path, expected):
    if file_sha(path) != expected:
        raise ValueError(f"sha256 mismatch for {path}")


def prompt_tokens(tokenizer, books, book_id):
    if book_id is None:
        return (3000 + np.arange(PREFILL) % 257).astype("<u4")
    path = books / f"{book_id}.txt"
    require_sha(path, BOOKS[book_id]["sha256"])
    text = path.read_bytes().decode("utf-8")
    ids = tokenizer.encode(text, add_special_tokens=False).ids
    assert len(ids) >= PREFILL
    return np.asarray(ids[:PREFILL], dtype="<u4")


def projection_hook(output, groups, width):
    def capture(_module, _inputs, result):
        output.append(words(result[0].reshape(-1, groups, width)))
    return capture


def native_capture(model, prefill, chunks):
    """Observe stock projections, position factors, and the actual DynamicCache."""
    groups, width = model.config.num_key_value_heads, model.config.head_dim
    observed = {layer: {"key_pre": [], "value_pre": []} for layer in LAYERS}
    rotary = {"position": [], "cos": [], "sin": []}

    def capture_rotary(_module, _inputs, kwargs, result):
        rotary["position"].append(kwargs["position_ids"][0].numpy().astype("<u4"))
        rotary["cos"].append(words(result[0][0]))
        rotary["sin"].append(words(result[1][0]))

    hooks = [model.model.rotary_emb.register_forward_hook(capture_rotary, with_kwargs=True)]
    for layer, out in observed.items():
        attention = model.model.layers[layer].self_attn
        hooks.append(attention.k_proj.register_forward_hook(projection_hook(out["key_pre"], groups, width)))
        hooks.append(attention.v_proj.register_forward_hook(projection_hook(out["value_pre"], groups, width)))

    tokens, schedule, logits = list(map(int, prefill)), [], []
    start, cache = 0, None
    try:
        for size in chunks:
            stop = start + size
            result = model(input_ids=torch.tensor([tokens[start:stop]]), cache=cache,
                           use_cache=True, logits_to_keep=1)
            cache = result.cache
            assert cache.get_seq_length() == stop
            schedule.append((start, stop, "prefill"))
            start = stop
        assert start == len(prefill)
        for position in range(start, start+GENERATED):
            next_id = int(result.logits[0, -1].argmax())
            tokens.append(next_id)
            result = model(input_ids=torch.tensor([[next_id]]), cache=cache, use_cache=True, logits_to_keep=1)
            cache = result.cache
            assert cache.get_seq_length() == position+1
            schedule.append((position, position+1, "greedy"))
            logits.append(words(result.logits[0, -1]))
    finally:
        for hook in hooks:
            hook.remove()

    records = {}
    for layer, out in observed.items():
        records[layer] = {name: np.concatenate(parts) for name, parts in out.items()}
        records[layer]["key"] = words(cache.layers[layer].keys[0].transpose(0, 1))
        records[layer]["value"] = words(cache.layers[layer].values[0].transpose(0, 1))
    return (np.asarray(tokens, dtype="<u4"), schedule, np.stack(logits), cache, records,
            {name: np.concatenate(parts) for name, parts in rotary.items()})


def differences(estimate, actual, tokens):
    assert estimate.shape == actual.shape and len(estimate) == len(tokens)
    different = estimate != actual
    changed_rows = np.flatnonzero(different.reshape(len(tokens), -1).any(axis=1))
    out = dict(words=int(different.sum()), rows=len(changed_rows))
    if len(changed_rows):
        p = int(changed_rows[0])
        coord = tuple(map(int, np.argwhere(different[p])[0]))
        out["first"] = dict(position=p, token_id=int(tokens[p]), coordinate=coord,
                            obtained=f"0x{estimate[(p, *coord)]:04x}", expected=f"0x{actual[(p, *coord)]:04x}")
    return out


def token_control(tokens, projected):
    first = {}
    ids = [first.setdefault(token, p) for p, token in enumerate(map(int, tokens))]
    return projected[ids]


def repetition_example(tokens, projected, actual, sealed):
    first = {}
    for p, token in enumerate(map(int, tokens[:sealed])):
        prev = first.setdefault((token, projected[p].tobytes()), p)
        difference = np.argwhere(actual[prev, 0] != actual[p, 0])
        if len(difference):
            head, lane = map(int, difference[0])
            return dict(token_id=token, positions=(prev, p), kv_head=head, coordinate=lane,
                        projected_key_word=f"0x{projected[p, 0, head, lane]:04x}",
                        value_word=f"0x{projected[p, 1, head, lane]:04x}",
                        rotated_key_words=[f"0x{actual[i, 0, head, lane]:04x}" for i in (prev, p)])
    raise AssertionError("expected a recurring class with position-dependent keys")


def summarize_layer(rec, sealed):
    operands = {name: as_rows(rec[name]) for name in ("key_pre", "key", "value")}
    operands["pre_rope_joint"] = np.concatenate((operands["key_pre"], operands["value"]), axis=1)
    operands["cached_joint"] = np.concatenate((operands["key"], operands["value"]), axis=1)
    spans = {"all": slice(None), "sealed": slice(sealed), "greedy": slice(PREFILL, None)}
    return {name: {label: len(rows[span])-distinct_rows(rows[span]) for label, span in spans.items()}
            for name, rows in operands.items()}


def replay_logits(model, dense, tokens, position, layer_zero, expected):
    """Feed one exact reconstructed prefix to the native model at a recorded query."""
    branch = copy(dense)
    branch.layers = [copy(layer) for layer in dense.layers]
    # DynamicLayer grows by concatenation. Slices of the final cache are its exact history here.
    for layer in branch.layers:
        layer.keys = layer.keys[:, :, :position].contiguous()
        layer.values = layer.values[:, :, :position].contiguous()
    branch.layers[0].keys = as_bf16(layer_zero[:position, 0]).transpose(0, 1)[None].contiguous()
    branch.layers[0].values = as_bf16(layer_zero[:position, 1]).transpose(0, 1)[None].contiguous()
    relaunch = model(input_ids=torch.tensor([[int(tokens[position])]]), cache=branch,
                     use_cache=True, logits_to_keep=1)
    actual = words(relaunch.logits[0, -1])
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(words(relaunch.cache.layers[0].keys[0].transpose(0, 1)), layer_zero[:, 0])
    np.testing.assert_array_equal(words(relaunch.cache.layers[0].values[0].transpose(0, 1)), layer_zero[:, 1])
    assert dense.get_seq_length() == len(tokens)
    return dict(logit_words=len(actual), logit_sha256_le_u16=digest(actual),
                logits_bitwise_equal=True, next_token_id=int(relaunch.logits[0, -1].argmax()))


def replay_seal(work, model, tokens, cache, records, logits, inv_freq, sealed):
    rec = records[0]
    projected = np.stack((rec["key_pre"], rec["value_pre"]), axis=1)
    actual = np.stack((rec["key"], rec["value"]), axis=1)
    positions = np.arange(len(tokens))
    first = token_control(tokens, projected)
    control_key = rotate(first[:, 0], inv_freq, positions)
    fused_model = rotate(projected[:, 0], inv_freq, positions, round_products=False)
    controls = dict(first_seen_token_key=differences(control_key, actual[:, 0], tokens),
                    first_seen_token_value=differences(first[:, 1], actual[:, 1], tokens),
                    one_final_rounding_key=differences(fused_model, actual[:, 0], tokens))

    store = work / "seal"
    first_query = PREFILL
    writer = write_store(store, tokens[:sealed], projected[:sealed], actual[sealed:first_query+1], inv_freq)
    packed = page_models(as_rows(actual[:sealed]), tokens[:sealed], len(tokens))
    packed = {name: packed[name] for name in ("literal", "previous", "token", "mixed")}
    assert packed["mixed"]["read_bytes"] <= packed["literal"]["read_bytes"]
    assert packed["mixed"]["external_predictor_bytes"] == 0
    calls = []
    for position in (first_query, len(tokens)-1):
        visible = position + 1
        if position > first_query:
            with (store / "tail").open("ab") as tail:
                tail.write(actual[first_query+1:visible].tobytes())
        assert (store / "tail").stat().st_size == actual[sealed:visible].nbytes
        cold, cold_bill = read_store(store, visible)
        bounded, bounded_bill = read_store(store, visible, CACHE_ENTRIES)
        np.testing.assert_array_equal(cold, actual[:visible])
        np.testing.assert_array_equal(bounded, actual[:visible])
        continuation = replay_logits(model, cache, tokens, position, bounded, logits[position-PREFILL])
        raw = actual[:visible].nbytes
        exact_packed = packed["mixed"]["read_bytes"] - actual[visible:].nbytes
        calls.append(dict(position=position, visible=visible, dense_bytes=raw,
                          cold=cold_bill, bounded=bounded_bill, packed_bytes=exact_packed,
                          cold_over_dense=cold_bill["read_bytes"]/raw, bounded_over_dense=bounded_bill["read_bytes"]/raw,
                          cold_over_packed=cold_bill["read_bytes"]/exact_packed,
                          bounded_over_packed=bounded_bill["read_bytes"]/exact_packed,
                          key_sha256_le_u16=digest(bounded[:, 0]), value_sha256_le_u16=digest(bounded[:, 1]),
                          native_continuation=continuation))
    writer["file_bytes"] = {path.name: path.stat().st_size for path in sorted(store.iterdir())}
    writer["total_file_writes"] = sum(writer["file_bytes"].values())
    assert writer["total_file_writes"] == calls[-1]["cold"]["read_bytes"] + writer["file_bytes"]["writer_tokens"]
    _, _, groups, width = projected.shape
    rotation = {"per_position": dict(fp32_phase_multiply=width//2, fp32_sines=width//2, fp32_cosines=width//2,
                                    bf16_factor_rounds=width, bf16_products=2*groups*width, bf16_adds=groups*width),
                "positions_per_query": sealed}
    return dict(sealed=sealed, fixed_minimum_raw_tail=MIN_TAIL, writer=writer, calls=calls, controls=controls,
                exact_packed_last_call=packed, recompute_rope=rotation,
                repeat_example=repetition_example(tokens, projected, actual, sealed))


@torch.inference_mode()
def run_job(model, prefill, chunks, work):
    work.mkdir()
    tokens, schedule, logits, cache, records, captured = native_capture(model, prefill, chunks)
    positions = captured["position"]
    np.testing.assert_array_equal(positions, np.arange(len(tokens)))
    inv_freq = model.model.rotary_emb.inv_freq.numpy().astype("<f4", copy=True)
    assert model.model.rotary_emb.attention_scaling == 1.0
    for name, regenerated in zip(("cos", "sin"), factors(inv_freq, positions), strict=True):
        np.testing.assert_array_equal(words(regenerated.repeat(1, 2)), captured[name])
    sealed = (len(prefill) + 1 - MIN_TAIL) // TILE * TILE
    for rec in records.values():
        np.testing.assert_array_equal(rec["value_pre"], rec["value"])
        np.testing.assert_array_equal(rotate(rec["key_pre"], inv_freq, positions), rec["key"])
    result = replay_seal(work, model, tokens, cache, records, logits, inv_freq, sealed)
    result.update(rows=len(tokens), prefill=len(prefill), schedule=schedule,
                  token_ids_sha256_le_u32=digest(tokens), prefill_sha256_le_u32=digest(prefill),
                  generated_token_ids=tokens[len(prefill):].tolist(),
                  inv_freq_sha256_le_f32=digest(inv_freq), regenerated_factors_bitwise_equal=True,
                  factor_sha256_le_u16={name: digest(captured[name]) for name in ("cos", "sin")},
                  layers={str(layer): dict(repeated_rows=summarize_layer(rec, sealed),
                                          sha256_le_u16={name: digest(words) for name, words in rec.items()})
                          for layer, rec in records.items()})
    np.savez(work / "native.npz", tokens=tokens, inv_freq=inv_freq, logits=logits, **captured,
             **{f"layer_{layer}_{name}": array for layer, rec in records.items() for name, array in rec.items()})
    return result


def compare_prefill_shape(work):
    with (np.load(work / "pg19-26239-whole" / "native.npz", allow_pickle=False) as whole,
          np.load(work / "pg19-26239-chunked" / "native.npz", allow_pickle=False) as chunked):
        tokens = whole["tokens"][:PREFILL]
        np.testing.assert_array_equal(tokens, chunked["tokens"][:PREFILL])
        names = [f"layer_{layer}_{operand}" for layer in LAYERS for operand in ("key_pre", "value_pre", "key", "value")]
        prefill = {name: differences(chunked[name][:PREFILL], whole[name][:PREFILL], tokens)
                   for name in (*names, "cos", "sin")}
        greedy = np.flatnonzero(chunked["tokens"][PREFILL:] != whole["tokens"][PREFILL:])
        return dict(prefill=prefill, greedy_token_id_mismatches=len(greedy),
                    first_different_generated_offset=int(greedy[0]) if len(greedy) else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("pg19", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--expect", type=Path)
    args = parser.parse_args()
    for name, expected in CHECKPOINT.items():
        require_sha(args.checkpoint / name, expected)
    args.work.mkdir(parents=True)
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    tokenizer = tokenizers.Tokenizer.from_file(str(args.checkpoint / "tokenizer.json"))
    model, loading = AutoModelForCausalLM.from_pretrained(
        args.checkpoint, local_files_only=True, trust_remote_code=False, use_safetensors=True,
        dtype=torch.bfloat16, attn_implementation="sdpa", output_loading_info=True)
    assert not any(loading.values()), loading
    model.eval()
    assert model.config.model_type == "llama" and model.config.rope_parameters["rope_type"] == "default"
    assert model.config._attn_implementation == "sdpa" and next(model.parameters()).device.type == "cpu"
    assert (model.config.num_hidden_layers, model.config.num_attention_heads,
            model.config.num_key_value_heads, model.config.head_dim) == (30, 9, 3, 64)
    assert PREFILL + GENERATED <= model.config.max_position_embeddings
    jobs = {}
    for name, book, chunks in JOBS:
        print(f"{name}: capturing and checking native BF16 operands", flush=True)
        prefill = prompt_tokens(tokenizer, args.pg19, book)
        jobs[name] = run_job(model, prefill, chunks, args.work / name)
        jobs[name]["book_id"] = book
        calls = jobs[name]["calls"]
        print(f"{name}: bounded reads {100*calls[0]['bounded_over_dense']:.2f}% of dense, "
              f"{100*calls[0]['bounded_over_packed']:.2f}% of exact packed", flush=True)
    stress = jobs["cycle-257"]
    assert stress["writer"]["distinct_tokens"] == 257
    assert all(call["bounded"]["prototype_reads"] == stress["sealed"] for call in stress["calls"])
    evidence = dict(checkpoint=dict(model=MODEL, revision=REVISION, file_sha256=CHECKPOINT), books=BOOKS,
                    runtime=dict(python=platform.python_version(), torch=torch.__version__,
                                 transformers=transformers.__version__, tokenizers=tokenizers.__version__,
                                 safetensors=safetensors.__version__, numpy=np.__version__,
                                 zlib=zlib.ZLIB_RUNTIME_VERSION, os=platform.system(), os_release=platform.mac_ver()[0],
                                 machine=platform.machine(), dtype="bfloat16", attention="sdpa",
                                 intraop_threads=torch.get_num_threads(), interop_threads=torch.get_num_interop_threads()),
                    source_sha256={str(path.relative_to(REUSE)): file_sha(path) for path in (
                        Path(__file__).resolve(), Path(__file__).with_name("store.py").resolve(),
                        REUSE / "generalization" / "exact_formats.py", REUSE / "layer0" / "physical.py")},
                    pg19_26239_chunked_vs_whole=compare_prefill_shape(args.work), histories=jobs)
    receipt = json.dumps(evidence, indent=2, sort_keys=True) + "\n"
    (args.work / "receipt.json").write_text(receipt)
    if args.expect:
        assert json.loads(receipt) == json.loads(args.expect.read_bytes()), "native receipt differs"
        print("Native operands, logits and byte ledgers match the published receipt.")


if __name__ == "__main__":
    main()
