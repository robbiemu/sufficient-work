"""Replay the fixed readers on all preregistered native two-head groups."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "robust-order"))
from storage import BF_UNIT, DIMENSION, GRAIN, Meter, SOURCE_ROW, Writer, bf_units
from reader import query
from observe import audit
from chain import dense
from prefix_compare import adaptive_query, price, seal_checkpoints


def digest(path):
    with Path(path).open("rb") as stream:
        return __import__("hashlib").file_digest(stream, "sha256").hexdigest()


def run(capture, layer):
    metadata = json.loads((capture / "manifest.json").read_text())
    archive = capture / f"layer-{layer:02}.npz"
    expected = metadata["captures"][archive.name]
    assert digest(archive) == expected["file_sha256"]
    with np.load(archive, allow_pickle=False) as values:
        data = {k: values[k].copy() for k in values.files}
    for name, value in data.items():
        assert sha256(value.tobytes(order="C")).hexdigest() == expected["arrays"][name]["sha256"]
    assert data["query_words"].shape == (4, 2, 128)
    assert data["query_positions"].tolist() == [4096, 4097, 16384, 16385]
    rows = np.empty(len(data["key_words"]), dtype=SOURCE_ROW)
    rows["key"] = data["key_words"]
    rows["value"] = data["value_words"]
    writer = Writer()
    calls = []
    cursor = 0
    for number, position in enumerate(data["query_positions"]):
        count = int(position) + 1
        while cursor < count:
            writer.append(rows[cursor])
            cursor += 1
        prefix = rows[:count]
        raw, previous_index, previous_writer = seal_checkpoints(prefix, GRAIN)
        assert raw == bytes(writer.raw)
        new_source, new_index = writer.readers()
        old_source = Meter(lambda a, n: raw[a:a+n])
        old_index = Meter(lambda a, n: previous_index[a:a+n])
        dense_source = Meter(lambda a, n: raw[a:a+n])
        heads = []
        for head, supplied in enumerate(data["query_words"][number]):
            q = tuple(bf_units(int(x)) for x in supplied)
            source, index = Meter(new_source.get), Meter(new_index.get)
            words, details = query(source, index, writer.handle, q)
            current = {"reader": details, "cold": price(source, index),
                       "dense_observer": audit(prefix, q, words)}
            source, index = Meter(old_source.get), Meter(old_index.get)
            old_words, old_details = adaptive_query(source, index, q)
            previous = {"reader": old_details, "cold": price(source, index),
                        "output_FP32_sha256": sha256(old_words.tobytes()).hexdigest()}
            if old_details["branch"] == "dense":
                assert source.paid() == len(raw)
                dense_source.get(0, len(raw))
                dense_words = old_words
            else:
                dense_words = dense(dense_source, count, q)
            dense_hash = sha256(dense_words.tobytes()).hexdigest()
            if sha256(old_words.tobytes()).hexdigest() != dense_hash:
                previous["dense_observer"] = audit(prefix, q, old_words)
            heads.append({"native_query_head": head, "approximate_order": current,
                          "previous_exact_order": previous,
                          "dense_output_FP32_sha256": dense_hash,
                          "new_words_equal_dense_words": bool(np.array_equal(words, dense_words))})
        call = {
            "query_position": int(position), "cache_rows": count, "native_group_size": 2,
            "original_KV_bytes": len(raw), "source_sha256": sha256(raw).hexdigest(),
            "supplied_queries_B": 2 * DIMENSION * 2,
            "emitted_outputs_B": 2 * DIMENSION * 4,
            "approximate_order_shared": price(new_source, new_index),
            "previous_exact_order_shared": price(old_source, old_index),
            "dense_shared_KV_B": dense_source.paid(),
            "causal_writer_through_this_prefix": writer.receipt(),
            "previous_index_single_seal": previous_writer,
            "previous_index_sha256": sha256(previous_index).hexdigest(),
            "heads": heads,
        }
        calls.append(call)
        print(json.dumps({"layer": layer, "rows": count,
                          "branches": [h["approximate_order"]["reader"]["branch"] for h in heads],
                          "shared": call["approximate_order_shared"]}), file=sys.stderr, flush=True)
    return {
        "design_sha256": digest(HERE / "design.md"),
        "capture_manifest_sha256": digest(capture / "manifest.json"),
        "capture_archive_sha256": digest(archive), "layer": layer,
        "model": metadata["model"], "model_revision": metadata["revision"],
        "head_dimension": 128, "native_group_size": 2, "kv_group": 0,
        "calls": calls,
        "scope": "New CPU BF16 teacher-forced capture, independent of the missing original SmolLM3 archives. Backing traffic, not wall-clock speed. Dense mathematical target uses these same native words.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--layer", type=int, choices=[0, 13, 27], required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.capture, args.layer)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
