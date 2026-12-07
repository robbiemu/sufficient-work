"""Verify native operands, replay growing layer zero, and price exact codecs."""

import argparse
import gzip
import json
from pathlib import Path
import zlib

import numpy as np

from append import MIN_TAIL, PAGE, replay_growth
from check_mass_formats import verified_layouts
from exact_formats import CACHE_BYTES, CHUNK_WORDS, as_rows, dictionary, distinct_rows, page_models
from physical import digest, rotate


def exact_census(rows, prefill, pool):
    spans = dict(all=rows, prefill=rows[:prefill], decode=rows[prefill:], sealed=rows[:pool])
    return dict(sha256_le_u16=digest(rows), row_words=rows.shape[1],
                rows={name: int(len(operand)) for name, operand in spans.items()},
                distinct={name: distinct_rows(operand) for name, operand in spans.items()})


def check_schedule(job, native, tokens):
    next_start = 0
    for start, stop, mode in job["schedule"]:
        assert start == next_start < stop <= job["rows"]
        if mode == "prefill":
            assert stop <= job["prefill_rows"] and stop - start <= native["prefill_chunk_rows"]
        elif mode == "decode":
            assert job["prefill_rows"] <= start and stop - start == 1
        else:
            raise AssertionError(mode)
        next_start = stop
    assert next_start == len(tokens)
    assert digest(tokens) == job["tokens_sha256_le_u32"]
    assert digest(tokens[:job["prefill_rows"]]) == job["prefill_sha256_le_u32"]
    assert tokens[job["prefill_rows"]:].tolist() == job["generated"]


def analyze(root, native):
    work = {}
    for prompt in native["prompts"]:
        name = prompt["id"]
        folder = root / name
        tokens = np.load(folder / "token_ids.npy", allow_pickle=False)
        prefill = prompt["prefill_rows"]
        n = prompt["rows"]
        pool = max(0, n - MIN_TAIL) // PAGE * PAGE
        assert n == len(tokens) and tokens.dtype == np.dtype("<u4")
        if not pool:
            raise ValueError("need at least one complete seal")
        check_schedule(prompt, native, tokens)
        layers = {}
        result = dict(layers=layers)
        for num, hashes in prompt["operand_sha256_le_u16"].items():
            with np.load(folder / f"layer_{int(num):02d}.npz") as data:
                arrays = {field: data[field] for field in data.files}
            for field, words in arrays.items():
                assert words.dtype == np.dtype("<u2") and words.shape == (n, 2, 128)
                assert digest(words) == hashes[field]
            np.testing.assert_array_equal(rotate(arrays["key_pre"], np.arange(n)), arrays["key"])
            if num == "0":
                result["growth"] = replay_growth(prompt, tokens, arrays)
            matrices = {field: as_rows(operand) for field, operand in arrays.items()}
            matrices["joint_pre_key_value"] = np.concatenate((matrices["key_pre"], matrices["value"]), axis=1)
            row_counts = {name: exact_census(rows, prefill, pool) for name, rows in matrices.items()}
            for which in arrays:
                row_counts[which]["distinct_by_kv_head"] = [
                    distinct_rows(arrays[which][:, head]) for head in range(2)
                ]
            chunks = {}
            lossless = {}
            split = {}
            for operand in ("key_pre", "value", "joint_pre_key_value"):
                rows = matrices[operand]
                chunks[operand] = [dictionary(rows[:pool], n, width) for width in CHUNK_WORDS if width <= rows.shape[1]]
                lossless[operand] = page_models(rows[:pool], tokens, n)
                if operand in ("key_pre", "value"):
                    split[operand] = dictionary(rows[:pool], n, rows.shape[1], cache_bytes=CACHE_BYTES // 2)
            packed_keys = [verified_layouts(arrays["key"][:pool, head])["deflate"] for head in range(2)]
            packed_key_read = sum(layout["packed"] for layout in packed_keys) + (n - pool) * 512
            layers[num] = dict(operands=row_counts, sealed_chunks=chunks, split_rows_with_half_cache=split,
                               sealed_page_codecs=lossless,
                               archived_exact_post_key_comparator=dict(groups=packed_keys, full_read_bytes=packed_key_read,
                                                                       plus_exact_literal_value_bytes=packed_key_read
                                                                       + lossless["value"]["literal"]["read_bytes"]),
                               dense_pair_read_bytes=n * 1024)
        work[name] = result
        print(name, n, "rows and", pool, "sealed rows", flush=True)
    return work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--expected", type=Path)
    args = parser.parse_args()
    native = json.loads((args.native / "native.json").read_bytes())
    evidence = dict(native=native, numpy=np.__version__, zlib_runtime=zlib.ZLIB_RUNTIME_VERSION,
                    results=analyze(args.native, native))
    if args.expected:
        expected = json.loads(gzip.decompress(args.expected.read_bytes()))
        assert evidence == expected, "replayed operand digests or ledgers differ from the published receipt"
    data = json.dumps(evidence, sort_keys=True, separators=(",", ":")) + "\n"
    args.output.write_bytes(gzip.compress(data.encode(), mtime=0))


if __name__ == "__main__":
    main()
