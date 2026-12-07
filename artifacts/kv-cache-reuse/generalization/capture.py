"""Capture native prerotation K, cache K and V on a growing Qwen decoder."""

import argparse
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import mlx.core as mx
import numpy as np

from capture_kv_decoder_traces import CHECKPOINT_SHA256, KV_HEADS, LAYERS, Q_HEADS, SCALE, QwenAttentionInputs
from prepare_kv_decoder_prompts import MODEL_ID, MODEL_REVISION, sha256_file, verify_files


TAPPED_LAYERS = (0, 1, 2, 4, 8, 13, 27)
OPERANDS = ("key_pre", "key", "value")
PROMPTS = ("pg19-test-26239-16384", "ruler-niah_multikey_1-seed-40-16384")


def digest(array):
    return sha256(array.tobytes()).hexdigest()


def native_inputs(model, hidden, prefix, cos, sin):
    def rotate(projection):
        left, right = mx.split(projection, 2, axis=-1)
        return projection * cos + mx.concatenate((-right, left), axis=-1) * sin

    normalized = model.rms_norm(hidden, prefix + "input_layernorm")
    query = rotate(model.projected_heads(normalized, prefix + "self_attn.q_proj", Q_HEADS))
    key_pre = model.projected_heads(normalized, prefix + "self_attn.k_proj", KV_HEADS)
    key = rotate(key_pre)
    value = model.projected_heads(normalized, prefix + "self_attn.v_proj", KV_HEADS)
    return query, key_pre, key, value


def native_words(*tensors):
    if any(tensor.dtype != mx.bfloat16 for tensor in tensors):
        raise TypeError("Expected native BF16 operands")
    words = [mx.contiguous(tensor[0].transpose(1, 0, 2).view(mx.uint16)) for tensor in tensors]
    mx.eval(*words)
    return [np.asarray(tensor, dtype="<u2").copy() for tensor in words]


def check_mask():
    """A two-query suffix must attend through absolute positions 7 and 8."""
    q = mx.zeros((1, Q_HEADS, 2, 128), dtype=mx.bfloat16)
    k = mx.zeros((1, KV_HEADS, 9, 128), dtype=mx.bfloat16)
    v = mx.broadcast_to(mx.arange(9)[None, None, :, None], k.shape).astype(mx.bfloat16)
    result = mx.fast.scaled_dot_product_attention(q, k, v, scale=SCALE, mask="causal")
    np.testing.assert_array_equal(np.asarray(result.astype(mx.float32))[0, 0, :, 0], [3.5, 4.0])


def capture(model, source, args, name):
    prefix_tokens = source[:args.prefill]
    if len(prefix_tokens) != args.prefill or np.any(prefix_tokens >= model.config["vocab_size"]):
        raise ValueError("invalid prefill tokens")
    cos, sin = model.rotary_factors(len(prefix_tokens) + args.generated)
    cache = [None] * LAYERS
    batches = {}
    timing_begin = time.perf_counter()
    schedule = []
    visible = 0

    def forward(batch, phase):
        nonlocal visible
        start = visible
        visible += len(batch)
        rotary = slice(start, visible)
        hidden = model.weights["model.embed_tokens.weight"][mx.array(batch, dtype=mx.int32)]
        for layer in range(LAYERS):
            prefix = f"model.layers.{layer}."
            query, key_pre, key, value = native_inputs(model, hidden, prefix, cos[rotary], sin[rotary])
            if start:
                old_key, old_value = cache[layer]
                key = mx.concatenate((old_key, key), axis=2)
                value = mx.concatenate((old_value, value), axis=2)
            hidden = model.next_hidden(hidden, prefix, query, key, value)
            mx.eval(hidden, key, value)
            cache[layer] = key, value
            if layer in TAPPED_LAYERS:
                tapped = native_words(key_pre, key[:, :, start:visible], value[:, :, start:visible])
                batches.setdefault(layer, []).append(tapped)
        schedule.append([start, visible, phase])
        return hidden

    def argmax(hidden):
        logits = model.rms_norm(hidden[-1:], "model.norm") @ model.weights["model.embed_tokens.weight"].T
        return int(mx.argmax(logits, axis=-1).item())

    for at in range(0, len(prefix_tokens), args.chunk):
        hidden = forward(prefix_tokens[at:at + args.chunk], "prefill")
    sampled = argmax(hidden)
    generated = []
    eos = model.config["eos_token_id"]
    stop_ids = set(eos if isinstance(eos, list) else [eos])
    for count in range(args.generated):
        if sampled in stop_ids:
            break
        generated.append(sampled)
        hidden = forward([sampled], "decode")
        sampled = argmax(hidden)
        if (count + 1) % 128 == 0:
            print(name, count + 1, "single-token forwards", flush=True)
    tokens = np.concatenate((prefix_tokens, np.array(generated, dtype="<u4")))
    folder = args.output / name
    folder.mkdir(exist_ok=True)
    np.save(folder / "token_ids.npy", tokens, allow_pickle=False)
    layer_hashes = {}
    for layer, parts in batches.items():
        operands = {field: np.concatenate(arrays) for field, arrays in zip(OPERANDS, zip(*parts))}
        native_cache = native_words(*cache[layer])
        np.testing.assert_array_equal(operands["key"], native_cache[0])
        np.testing.assert_array_equal(operands["value"], native_cache[1])
        for value in operands.values():
            assert value.shape == (len(tokens), KV_HEADS, 128)
            assert not np.any((value & 0x7F80) == 0x7F80)
        np.savez(folder / f"layer_{layer:02d}.npz", **operands)
        layer_hashes[str(layer)] = {field: digest(words) for field, words in operands.items()}
    print(name, len(tokens), "observed rows in", round(time.perf_counter() - timing_begin, 2), "s", flush=True)
    return dict(id=name, source_rows=len(source), source_sha256_le_u32=digest(source),
                prefill_rows=len(prefix_tokens), prefill_sha256_le_u32=digest(prefix_tokens),
                rows=len(tokens), tokens_sha256_le_u32=digest(tokens), schedule=schedule,
                next_unconsumed_argmax=sampled, eos_before_requested=sampled in stop_ids and len(generated) < args.generated,
                generated=generated, operand_sha256_le_u16=layer_hashes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("checkpoint", "tokens", "pin", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--prefill", type=int, default=960)
    parser.add_argument("--chunk", type=int, default=384)
    parser.add_argument("--generated", type=int, default=385)
    args = parser.parse_args()
    if min(args.prefill, args.chunk, args.generated) < 1:
        parser.error("prefill, chunk and generated lengths must be positive")
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    mx.set_default_device(mx.gpu)
    check_mask()
    pinned = json.loads(args.pin.read_bytes())
    assert (pinned["model"], pinned["revision"]) == (MODEL_ID, MODEL_REVISION)
    model = QwenAttentionInputs(args.checkpoint)
    assert model.config["tie_word_embeddings"]
    if args.prefill + args.generated > model.config["max_position_embeddings"]:
        parser.error("requested extent exceeds checkpoint context")
    jobs = {row["id"]: row for row in pinned["prompts"]}
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = dict(model=MODEL_ID, revision=MODEL_REVISION, checkpoint_sha256=CHECKPOINT_SHA256,
                    decoder_sha256=sha256_file(Path(__import__("capture_kv_decoder_traces").__file__)),
                    capture_sha256=sha256_file(Path(__file__)), source_pin_sha256=sha256_file(args.pin),
                    device=mx.device_info()["device_name"], python=platform.python_version(),
                    macos=platform.mac_ver()[0], mlx=importlib.metadata.version("mlx"), numpy=np.__version__,
                    prefill_chunk_rows=args.chunk, generated_rows_requested=args.generated, prompts=[])
    for name in args.prompt or PROMPTS:
        source = np.load(args.tokens / name / "token_ids.npy", allow_pickle=False)
        job = jobs[name]
        assert source.dtype == np.dtype("<u4") and source.shape == (job.get("length", job.get("rows")),)
        assert digest(source) == job["token_ids_sha256_le_u32"]
        manifest["prompts"].append(capture(model, source, args, name))
        (args.output / "native.json").write_text(json.dumps(manifest, sort_keys=True, separators=(",", ":")) + "\n")
        mx.clear_cache()


if __name__ == "__main__":
    main()
