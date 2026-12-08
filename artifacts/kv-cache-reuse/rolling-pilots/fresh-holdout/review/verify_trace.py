#!/usr/bin/env python3
"""Check the pinned book, model files, frozen inputs, token geometry, and every capture layer."""
import base64
import hashlib
import json
from pathlib import Path
import os
import sys

import numpy as np
from tokenizers import Tokenizer

replay_top, original, repo = map(Path,sys.argv[1:4])
native = Path(os.environ["K_FRESH_CAPTURE"])
key = "smollm3/pg19-65536-later"
inp, raw = native / "inputs" / key, native / "raw" / key
model = native / "models/smollm3"
historical = repo / "artifacts/kv-cache-reuse/rolling-generalization"


def read(path):
    return json.loads(path.read_bytes())


def hash_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def data_sha(a):
    assert a.flags.c_contiguous
    return hashlib.sha256(memoryview(a).cast("B")).hexdigest()


m = read(raw / "manifest.json")
spec = read(inp / "input.json")
frozen = native / "inputs/manifest.json"
pins = read(historical / "models/smollm3.json")
old = read(original / "inputs/smollm3/pg19-65536/input.json")
assert (m["id"],m["model"],m["revision"],m["book_id"]) == ("smollm3-pg19-65536-later", "HuggingFaceTB/SmolLM3-3B", "a07cc9a04f16550a088caea529712d1d335b0ac1",37702)
assert read(frozen)["cases"] == [spec] and all(m[k]==v for k,v in spec.items())
assert all(m[k]==v for k,v in pins.items())
assert hash_file(frozen)==m["frozen_inputs_sha256"]
assert hash_file(replay_top/"fresh_holdout.md")==m["freeze_sha256"]
assert hash_file(historical/"capture/capture_native.py")==m["capture_script_sha256"]
file_hashes = {name: hash_file(model/name) for name in pins["checkpoint_sha256"]}
assert file_hashes == pins["checkpoint_sha256"]
book = original / "inputs/37702.txt"
source = book.read_bytes()
assert hash_file(book) == m["source_utf8_sha256"] == old["source_utf8_sha256"]
assert base64.b64encode(hashlib.md5(source).digest()).decode() == m["source_md5_base64"]
assert hash_file(model/"tokenizer.json") == m["tokenizer_json_sha256"] == old["tokenizer_json_sha256"]
ids = np.asarray(Tokenizer.from_file(str(model/"tokenizer.json"))
                 .encode(source.decode("utf-8"), add_special_tokens=False).ids, dtype="<u4")
assert len(ids) == m["source_length"] == old["source_length"]
assert data_sha(ids) == m["source_ids_sha256_le_u32"] == old["source_ids_sha256_le_u32"]
size, first, stop, n = (m[k] for k in ("prefill_length", "source_token_start", "source_token_stop", "length"))
assert (size, first, stop, n, m["requested_generated"]) == (65088,100000,165088,65472,384)
assert data_sha(ids[:size]) == old["prefill_sha256_le_u32"]
assert old["prefill_sha256_le_u32"] != m["prefill_sha256_le_u32"] and first >= size
prefill = np.load(inp/"prefill.npy",allow_pickle=False)
assert hash_file(inp/"prefill.npy") == m["prefill_npy_sha256"]
assert prefill.dtype == "<u4" and np.array_equal(prefill,ids[first:stop])
assert data_sha(prefill) == m["prefill_sha256_le_u32"]
continuation = np.asarray(m["generated_ids"],dtype="<u4")
assert len(continuation)==384 and not np.array_equal(continuation,read(historical/"capture-manifests/raw/smollm3/pg19-65536/manifest.json")["generated_ids"])
tokens = np.load(raw/"token_ids.npy",allow_pickle=False)
assert tokens.dtype == "<u4" and np.array_equal(tokens,np.r_[prefill,continuation])
assert hash_file(raw/"token_ids.npy") == m["token_file_sha256"]
assert data_sha(tokens) == m["token_ids_sha256_le_u32"]
assert (m["nominal_context"],m["config_max_position_embeddings"],m["final_visible"])==(65536,65536,n)
assert 65088 + 384 == n < m["config_max_position_embeddings"]
assert m["extrapolates_configured_max"] is False
assert m["generation_stop_token_ids"] == read(model/"generation_config.json")["eos_token_id"] == 128012
assert np.flatnonzero(continuation==128012).tolist() == m["stop_token_offsets"] == []
assert m["first_eos_offset"] is m["terminal_token_id"] is None and m["pre_eos_call_count"] == 384
positions = np.arange(size,n,dtype="<i8")
assert m["query_positions"] == positions.tolist()
phase = (positions + 1 - 64) // 128
assert (np.flatnonzero(np.diff(phase)) + 1).tolist() == [127,255,383]
shape = {"q": (384,16,128), "k": (n,4,128), "v": (n,4,128)}
assert (m["layers"], m["kv_heads"], m["query_heads"], m["dim"]) == (36,4,16,128)
names = {f"layer_{i:02d}.npz" for i in range(36)}
assert {f.name for f in raw.glob("*.npz")} == m["layer_file_sha256"].keys() == names
old_raw = read(historical/"capture-manifests/raw/smollm3/pg19-65536/manifest.json")
assert list(old_raw["operand_sha256_le_u16"]) == list(m["operand_sha256_le_u16"])
print(f"Model, tokenizer, book, prior and new prompt hashes, and 384-token continuation verified.",flush=True)
for i in range(36):
    name = f"layer_{i:02d}.npz"
    file = raw / name
    assert hash_file(file) == m["layer_file_sha256"][name]
    assert old_raw["layer_file_sha256"][name] != m["layer_file_sha256"][name]
    with np.load(file,allow_pickle=False) as z:
        assert set(z.files) == {"query_positions",*shape}
        zp = z["query_positions"]
        assert zp.dtype == "<i8" and np.array_equal(zp,positions)
        for operand, expected_shape in shape.items():
            words = z[operand]
            assert words.shape == expected_shape and words.dtype == "<u2"
            assert not np.any((words & 0x7f80)==0x7f80)
            assert data_sha(words) == m["operand_sha256_le_u16"][str(i)][operand]
            assert old_raw["operand_sha256_le_u16"][str(i)][operand] != m["operand_sha256_le_u16"][str(i)][operand]
print(json.dumps({"manifest_sha256":hash_file(raw/"manifest.json"),
                 "layer17_sha256":m["layer_file_sha256"]["layer_17.npz"],
                 "all_archives":len(names),"all_tensor_hashes":len(names)*len(shape),
                 "positions":[int(positions[0]),int(positions[-1])],"phases":(np.unique(phase)*128).tolist()},sort_keys=True))
