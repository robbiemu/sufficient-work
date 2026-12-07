"""Regenerate layer-zero pre-RoPE operands from pinned weights and captured token IDs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import mlx.core as mx
import numpy as np

from capture_kv_decoder_traces import CHECKPOINT_SHA256, KV_HEADS, QwenAttentionInputs
from prepare_kv_decoder_prompts import sha256_file, verify_files

PREFIX = "model.layers.0."
LAYER_FILE = "layer_00.npz"


def digest(array):
    return sha256(array.tobytes()).hexdigest()


def bits(mx_array):
    view = mx.contiguous(mx_array[0].transpose(1, 0, 2).view(mx.uint16))
    return np.asarray(view, dtype="<u2").copy()


def unrotated(model, tokens, include_value=True):
    embedding = model.weights["model.embed_tokens.weight"][mx.array(tokens, dtype=mx.int32)]
    norm = model.rms_norm(embedding, PREFIX + "input_layernorm")
    key = model.projected_heads(norm, PREFIX + "self_attn.k_proj", KV_HEADS)
    value = model.projected_heads(norm, PREFIX + "self_attn.v_proj", KV_HEADS) if include_value else None
    return key, value


def rotated(model, key_words, start=0):
    key = mx.array(key_words).view(mx.bfloat16).transpose(1, 0, 2)[None]
    cos, sin = model.rotary_factors(start + len(key_words))
    left, right = mx.split(key, 2, axis=-1)
    return bits(key * cos[start:] + mx.concatenate((-right, left), axis=-1) * sin[start:])


def errors(result, truth, prefill):
    mismatches = result != truth
    row_errors = mismatches.any(axis=(1, 2))
    first = np.argwhere(mismatches)
    out = dict(words=int(mismatches.sum()), rows=int(row_errors.sum()),
               prefill_rows=int(row_errors[:prefill].sum()), generated_rows=int(row_errors[prefill:].sum()))
    if len(first):
        x, g, j = map(int, first[0])
        out["first"] = dict(position=x, head=g, coordinate=j, replay_word=int(result[x, g, j]), oracle_word=int(truth[x, g, j]))
    return out


def run(args):
    pin = json.loads(args.manifest.read_bytes())
    decoder_digest = pin["reference_script_sha256"]["capture_kv_decoder_traces.py"] if args.teacher_forced else pin["decoder_sha256"]
    assert decoder_digest == sha256_file(Path(__import__("capture_kv_decoder_traces").__file__))
    assert all(CHECKPOINT_SHA256[name] == value for name, value in pin["checkpoint_sha256"].items())
    verify_files(args.checkpoint, CHECKPOINT_SHA256)
    assert mx.is_available(mx.gpu)
    assert mx.device_info()["device_name"] == pin["device"]
    mx.set_default_device(mx.gpu)
    model = QwenAttentionInputs(args.checkpoint)
    replay = {}
    for row in pin["prompts"]:
        prompt = row["id"]
        directory = args.capture / prompt
        tokens_path = directory / "token_ids.npy"
        if "token_file_sha256" in row:
            verify_files(directory, {tokens_path.name: row["token_file_sha256"]})
        tokens = np.load(tokens_path, allow_pickle=False)
        prefill = row["prefill_length"]
        assert tokens.dtype == np.dtype("<u4") and tokens.shape == (row.get("length", row.get("rows")),)
        assert digest(tokens) == row["token_ids_sha256_le_u32"]
        if args.teacher_forced:
            arr = [unrotated(model, tokens)]
        else:
            assert digest(tokens[:prefill]) == row["prefill_sha256_le_u32"]
            assert tokens[prefill:].tolist() == row["generated_ids"]
            assert all(tokens[position] == query["token_id"] for position, query in zip(row["query_positions"], row["queries"]))
            arr = [unrotated(model, tokens[:prefill])]
            arr.extend(unrotated(model, tokens[i:i+1]) for i in range(prefill, len(tokens)))
        key = np.concatenate([bits(k) for k, _ in arr])
        value = np.concatenate([bits(v) for _, v in arr])
        ids, first, inverse = np.unique(tokens, return_index=True, return_inverse=True)
        class_key, class_value = map(bits, unrotated(model, ids))
        first_key_by_row, first_value_by_row = key[first][inverse], value[first][inverse]
        native_key = rotated(model, key)
        native_first_key = rotated(model, first_key_by_row)
        native_unique_key = rotated(model, class_key[inverse])
        partitioned_key = native_key.copy()
        if not args.teacher_forced:
            for i in range(prefill, len(tokens)):
                partitioned_key[i:i+1] = rotated(model, key[i:i+1], i)
        np.savez(args.output / f"{prompt}-pre-rope.npz", key=key, value=value, class_ids=ids,
                 class_key=class_key, class_value=class_value)
        # Read test keys only after every predictor and provenance artifact is frozen.
        verify_files(directory, {LAYER_FILE: row["layer_file_sha256"][LAYER_FILE]})
        with np.load(directory / LAYER_FILE, allow_pickle=False) as original:
            oracle_key, oracle_value = original["k"], original["v"]
            assert digest(oracle_key) == row["operand_sha256_le_u16"]["0"]["k"]
            assert digest(oracle_value) == row["operand_sha256_le_u16"]["0"]["v"]
        record = dict(rows=len(tokens), prefill=prefill, token_classes=len(ids),
                      key_archive_replay=errors(native_key, oracle_key, prefill),
                      key_rerotate_partitioned=errors(partitioned_key, oracle_key, prefill),
                      value_archive_replay=errors(value, oracle_value, prefill),
                      key_first_class_pre_rope=errors(first_key_by_row, key, prefill),
                      key_first_class_post_rope=errors(native_first_key, oracle_key, prefill),
                      key_unique_projection_pre_rope=errors(class_key[inverse], key, prefill),
                      key_unique_projection_post_rope=errors(native_unique_key, oracle_key, prefill),
                      value_first_class=errors(first_value_by_row, oracle_value, prefill),
                      value_unique_projection=errors(class_value[inverse], oracle_value, prefill),
                      key_archive_sha256=digest(native_key), value_archive_sha256=digest(value))
        replay[prompt] = record
        print(prompt, json.dumps(record, separators=(",", ":")), flush=True)
        (args.output / "projection-results.json").write_text(json.dumps(replay, indent=2) + "\n")
        mx.clear_cache()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "capture", "checkpoint", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--teacher-forced", action="store_true")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
