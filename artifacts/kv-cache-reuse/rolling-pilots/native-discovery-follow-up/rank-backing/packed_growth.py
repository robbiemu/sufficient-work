"""Replay growing BF16 prefixes with the same rank-partitioned exact reader."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from packed_root import (
    LINE, PACKED_BACKING_PIN, TRAIN_PIN, PublishedKeys, QueryKeys,
    aligned_size, file_digest, ledger_bytes, transferred,
)

GROWTH_PIN = "8b87340039147e354d2e77dbdd8c13b22a1e3c99246f23a601ebe8da4e8f111c"
RECEIPT_PIN = "454451d7ef00603e1a5e399f0fa27643047fcfa56fc53d6ba04812d5fdeeaa91"


def one(grow, bank, factory, m, path, original):
    d = grow.d
    current = {}
    initial, subset, dense = grow.publish_at, d.raw_subset, d.complete

    def publish(n, out):
        q, k, values = initial(n, out)
        ids = np.fromfile(out/"rank.bin", dtype="<u2").astype(int)
        backing = PublishedKeys(bank, factory, k[:m], ids, ids)
        reader = QueryKeys(backing, 0, ids, m, k[m:])
        current.update(reader=reader, backing=backing)
        return q, k, values

    def read_subset(q, keys, ids, pool, visible):
        return subset(q, current["reader"], ids, pool, visible)

    def finish(q, keys, values, pool, chosen, store, side_B):
        reader = current["reader"]
        decoded = reader.complete(reader.rank, chosen)
        result = dense(q, decoded, values, pool, chosen, store, side_B)
        result["K_B"] = side_B + ledger_bytes(reader.ledger())
        return result

    with patch.object(grow, "publish_at", publish), patch.object(d, "raw_subset", read_subset), \
         patch.object(d, "complete", finish):
        observed = grow.one(m, path)
    assert observed == original and observed["issued"]
    measurements = current["reader"].ledger()
    for name in ("complement", "cold_only", "last_only"):
        assert not any(measurements[name].values())
    raw_exact_B = (observed["rank_rows"] + 64) * 256
    root_B = observed["K_B"] - raw_exact_B
    assert root_B == sum(aligned_size(p.stat().st_size, LINE) for p in path.iterdir() if p.name != "norm.bin")
    backing = current["backing"]
    return dict(
        **observed, packed_K_B=root_B+ledger_bytes(measurements), logical_exact_transfer=measurements,
        paid_root_B=root_B, packed_row_reads=observed["rank_rows"]+64,
        fused_publication_K_B=backing.resident_bytes()+root_B+64*256,
        value_norm_publication_B=LINE, unfused_input_K_B=m*256,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("aggregate", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.aggregate))
    receipt = args.aggregate / "receipts/growth.json"
    assert file_digest(args.aggregate/"growth_fixture.py") == GROWTH_PIN
    assert file_digest(receipt) == RECEIPT_PIN
    import growth_fixture as grow
    grow.d.setup(grow.REPO)
    sys.path.insert(0, str(grow.REPO/"artifacts/kv-cache-reuse/rolling-pilots/regional-hull/packed-backing"))
    import packed_backing
    assert file_digest(Path(packed_backing.__file__)) == PACKED_BACKING_PIN
    archive = grow.RAW / "ruler-65536/layer_17.npz"
    assert file_digest(archive) == TRAIN_PIN
    with np.load(archive, allow_pickle=False) as src:
        alphabet = packed_backing.encode_bank(src["k"][:,0])
    old = json.loads(receipt.read_bytes())
    with TemporaryDirectory() as scratch:
        results = [one(grow, alphabet, packed_backing.Backing, r["m"], Path(scratch), r) for r in old]
    args.destination.write_text(json.dumps(results, indent=2, sort_keys=True)+"\n")
    print([(r["m"], r["packed_K_B"], r["fused_publication_K_B"], r["unopened"]) for r in results])


if __name__ == "__main__":
    main()
