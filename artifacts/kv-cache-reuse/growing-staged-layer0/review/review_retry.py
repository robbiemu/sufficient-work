"""Independently reconstruct the archive retry from the literal writer byte streams."""
from argparse import ArgumentParser
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import struct
import sys

import numpy as np


def main(args):
    sys.path.insert(0, str(args.packet))
    from screen import input_case, setup

    planes, growth = setup(args.repo)
    independent_file = (args.repo / "artifacts/kv-cache-reuse/growing-layer0"
                         / "independent-review/independent_reader.py")
    spec = importlib.util.spec_from_file_location("prior_independent_growing_reader", independent_file)
    independent = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = independent
    spec.loader.exec_module(independent)

    case = "archive:ruler-niah_multikey_1-seed-40-24576"
    d = json.loads((args.packet / "trial-archive-full.json").read_text())
    ridge = d["calls"][14]
    n_target = ridge["n"]
    tokens, pre, post, vals, schedule, prefill, queries, _ = input_case(
        args.repo, args.inputs, args.archives, case, growth)

    store = growth.Store(16384)
    for start, end, phase in schedule:
        for i in range(start, end):
            store.append(int(tokens[i]), pre[i], post[i], vals[i])
        store.publish()
        if end == n_target:
            break

    # Read the full header and chronological IDs. Fetch only the two 256-byte
    # group-1 fields of every literal class, spill, and visible ring row.
    bill = len(store.header)
    magic, n, pool, nclass, nspill, ring = struct.unpack_from("<8sIIIII", store.header)
    assert (magic, n, pool, nclass, nspill, ring) == (
        b"QKVAPP02", n_target, ridge["pool"], ridge["classes"], ridge["spill"], 192)
    refs = np.frombuffer(store.ids, dtype="<u2").copy()
    assert len(refs) == pool
    bill += refs.nbytes

    def fields(wire, indexes):
        nonlocal bill
        positions = list(indexes)
        reads = np.empty((len(positions), 2, 128), dtype="<u2")
        for j, i in enumerate(positions):
            for k, offset in enumerate((256, 768)):
                segment = wire[1024 * i + offset : 1024 * i + offset + 256]
                assert len(segment) == 256
                bill += len(segment)
                reads[j, k] = np.frombuffer(segment, dtype="<u2")
        return reads

    bank = fields(store.bank, range(nclass))
    spill = fields(store.spill, range(nspill))
    tail = fields(store.raw, (i % ring for i in range(pool, n)))
    sealed = np.flatnonzero(refs != 65535)
    raw_positions = np.flatnonzero(refs == 65535)
    restored = np.empty((n, 2, 128), dtype="<u2")
    restored[sealed] = bank[refs[sealed]]
    restored[sealed, 0] = independent.regenerate(restored[sealed, :1], sealed)[:, 0]
    restored[raw_positions] = spill
    restored[pool:] = tail
    np.testing.assert_array_equal(restored[:, 0], post[:n, 1])
    np.testing.assert_array_equal(restored[:, 1], vals[:n, 1])
    certified = ridge["forced_retry"]
    q = planes.rg.decode(queries[n - 1][6:12])
    k = planes.rg.decode(restored[:, 0])
    v = planes.rg.decode(restored[:, 1])
    result, bounds, integer_retry = planes.rg.dense_retry(q, k, v)
    assert not integer_retry
    np.testing.assert_array_equal(bounds, certified["bound"])
    result_digest = sha256(result.astype("<f8").tobytes()).hexdigest()
    assert result_digest == certified["output_sha256"]
    assert bill == certified["increased_read_bytes"] == certified["fallback_bytes"] == 1862784
    stage = ridge["groups"][1]["staged"]
    assert certified["v_bytes"] == stage["v_bytes"]
    residual_unpaid = stage["pages"] - stage["opened"]
    v_unpaid = nclass - stage["v_bytes"] // 256
    assert (residual_unpaid, v_unpaid) == (545, 2992)
    incremental = 128 * residual_unpaid + 256 * v_unpaid
    assert incremental == 835712
    print(json.dumps(dict(archive_offset=14, visible_rows=n, sealed_rows=pool,
                          classes=nclass, spills=nspill, tail=n-pool, charged=bill,
                          residual_unpaid=residual_unpaid, values_unpaid=v_unpaid,
                          arithmetic_completion_bytes=incremental,
                          max_directed_bound=float(bounds.max()), output_sha256=result_digest),
                     sort_keys=True))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("repo", "packet", "inputs", "archives"):
        cli.add_argument(name, type=Path)
    main(cli.parse_args())
