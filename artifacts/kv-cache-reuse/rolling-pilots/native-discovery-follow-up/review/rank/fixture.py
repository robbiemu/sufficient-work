"""Exercise overlapping ranks, identical exact winners, retention and dense repair."""

from argparse import ArgumentParser
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

import numpy as np


def load(name, path):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fixture(reader, codec):
    ranks = (np.array([2, 5, 11, 127, 129, 253]),
             np.array([1, 5, 42, 126, 129, 130, 255]))
    cold = 256
    sealed = 384
    cells = np.arange(387 * 128, dtype=np.uint32).reshape(-1, 128)
    words = (((120 + cells % 14) << 7) | ((cells // 7) % 128)).astype("<u2")
    words[:, 0] = 0x3F80
    words[[0, 1, 2, 5, cold, sealed+1], 0] = 0x4000
    bank = codec.encode_bank(words)
    store = reader.PublishedKeys(bank, codec.Backing, words[:cold], *ranks)
    assert store.sizes == {"shared": 2, "cold_only": 4, "last_only": 5, "complement": 245}
    assert sum(size["new_rows"] for size in store.initial_writes.values()) == 640
    short_suffix = words[cold:cold+3].copy()
    snapshot = reader.QueryKeys(store, 0, ranks[0], cold, short_suffix)
    store.add(words[cold:sealed])
    assert store.novel.rows == 128 and snapshot.recent.pool == 0
    rows = []
    windows = [(0, cold, cold+3, snapshot)] + [
        (phase, sealed, len(words), reader.QueryKeys(store, phase, rank, sealed, words[sealed:]))
        for phase, rank in enumerate(ranks)
    ]
    for phase, pool, visible, query in windows:
        order = np.r_[ranks[phase], np.arange(cold, visible)]
        actual = query[order]
        assert np.array_equal(actual, words[order])
        winner = int(order[actual[:, 0].argmax()])
        assert winner == (2, 1)[phase]
        sparse = query.ledger()
        assert sparse["selected_rank_bitmap_B"] == 128
        assert sparse["second_rank_on_dense_B"] == 0
        assert not any(sparse["complement"].values())
        assert not any(sparse[("last_only", "cold_only")[phase]].values())
        assert sparse["chronological_append_and_suffix"]["raw_suffix"] == 3 * 256
        assert sparse["chronological_append_and_suffix"]["signed_mantissas"] == (pool-cold)*128
        dense = query.complete(ranks[1-phase], {"raw_ids": order, "raw": actual})
        assert np.array_equal(dense, words[:visible])
        assert dense[:, 0].argmax() == 0
        completed = query.ledger()
        assert completed["second_rank_on_dense_B"] == 128
        assert completed["chronological_append_and_suffix"] == sparse["chronological_append_and_suffix"]
        assert sum(completed[name]["signed_mantissas"] for name in reader.FIELDS) == cold*128
        rows.append({"phase": phase, "pool": pool, "visible": visible, "selected_ids": order.tolist()[:len(ranks[phase])],
                     "sparse_first_exact_tie": winner, "dense_first_exact_tie": 0,
                     "sparse_ledger": sparse, "dense_paid_ledger": completed,
                     "dense_BF16_sha256": sha256(dense.tobytes()).hexdigest()})
    return {"cold_partition_rows": store.sizes, "padded_cold_rows": 640, "checks": rows}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("partitioned_reader", type=Path)
    parser.add_argument("backing_codec", type=Path)
    args = parser.parse_args()
    assert __debug__
    result = fixture(load("reader_fixture", args.partitioned_reader),
                     load("codec_fixture", args.backing_codec))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
