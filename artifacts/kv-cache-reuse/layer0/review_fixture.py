"""Check exact prototypes under same-token variants and an all-miss LRU schedule."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np

from joint_v2 import CACHE_ENTRIES, DIM, GROUPS, PAIR_BYTES, attention, cold_tiles, operand_hashes, write_store
from replay_exact import independent_attention, lru_misses, rotated


def digest(words):
    return sha256(words.tobytes()).hexdigest()


def run(work):
    rng = np.random.default_rng(15)
    pool, n = 768, 896
    nclasses = CACHE_ENTRIES + 1
    shape = (nclasses, GROUPS, DIM)
    key = rng.integers(0x3E00, 0x3F80, shape, dtype="<u2")
    value = rng.integers(0x3D00, 0x3F50, shape, dtype="<u2")
    tokens = np.arange(nclasses, dtype="<u4")
    # Token zero has a K-only variant and a V-only variant.
    tokens[1:3] = tokens[0]
    key[2] = key[0]
    value[1] = value[0]
    assert not np.array_equal(key[1], key[0])
    assert not np.array_equal(value[2], value[0])

    ids = np.arange(n) % nclasses
    tokens, key, value = tokens[ids], key[ids], value[ids]
    expected_key = rotated(key)
    built = write_store(work / "joint", tokens, key, value, pool)
    root = work / "joint"
    assert built["prototypes"] == nclasses
    assert built["variant_prototypes"] == 2
    assert lru_misses(ids[:pool], CACHE_ENTRIES) == pool
    full_hashes = {"k": digest(expected_key), "v": digest(value)}
    assert operand_hashes(cold_tiles(root, n, {})) == full_hashes
    assert operand_hashes(cold_tiles(root, n, {}, CACHE_ENTRIES)) == full_hashes

    calls = []
    for use in (832, 864, n):
        q = rng.integers(0x3C00, 0x3E80, (12, DIM), dtype="<u2")
        bill = {}
        expected = independent_attention(q, expected_key[:use], value[:use]).astype("<f8")
        cold = attention(q, cold_tiles(root, use, {})).astype("<f8")
        bounded = attention(q, cold_tiles(root, use, bill, CACHE_ENTRIES)).astype("<f8")
        assert cold.tobytes() == bounded.tobytes() == expected.tobytes()
        assert bill["prototype_reads"] == pool
        assert bill["read_bytes"] == 128 + 2 * pool + use * PAIR_BYTES
        calls.append({
            "visible_rows": use,
            "misses": bill["prototype_reads"],
            "bounded_read_bytes": bill["read_bytes"],
            "dense_read_bytes": use * PAIR_BYTES,
            "output_sha256_le_f64": digest(expected),
        })
        if use == 832:
            snapshot = work / "first-query"
            snapshot.mkdir()
            for name in ("header.bin", "prototypes.bin", "indices.bin"):
                copyfile(root / name, snapshot / name)
            with (root / "tail.bin").open("rb") as stream:
                (snapshot / "tail.bin").write_bytes(stream.read((use - pool) * PAIR_BYTES))
            truncated = attention(q, cold_tiles(snapshot, use, {}, CACHE_ENTRIES)).astype("<f8")
            assert truncated.tobytes() == expected.tobytes()

    return {
        "sealed_rows": pool,
        "classes": nclasses,
        "lru_slots": CACHE_ENTRIES,
        "variant_prototypes": built["variant_prototypes"],
        "first_query_uses_physically_truncated_tail": True,
        "first_query_uses_token_book": False,
        "verified_operand_words": key.size + value.size,
        "raw_operand_hashes": full_hashes,
        "queries": calls,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        args.output.write_text(json.dumps(run(Path(work)), indent=2) + "\n")
