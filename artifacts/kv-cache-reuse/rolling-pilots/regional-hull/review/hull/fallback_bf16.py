"""Exercise an ordinary finite input with zero value energy and no range violation."""
import argparse
import importlib.util
import json
from pathlib import Path
import struct
import traceback

import numpy as np


def regression(source, repo, config, output):
    spec = importlib.util.spec_from_file_location("hull_under_review", source)
    hull = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(hull)
    hull.configure(repo, config)
    bank = np.zeros((), dtype=hull.POLY)
    bank["M"] = np.eye(128, dtype=np.int16) * 4096
    bank["a"][:, 0] = 4096
    fine = hull.ph.Records(np.eye(128, dtype=np.int64) * 512, np.full(128, 2, dtype=int))
    writer = hull.Writer([bank.tobytes()] * 2, fine)
    n, m = 129, 128
    keys = np.zeros((n, 128), dtype="<u2")
    values = np.zeros_like(keys)
    q = np.zeros((4, 128), dtype=np.float64)
    writer.write(keys, m, values)
    vmax, = struct.unpack("<d", writer.norm)
    ref = dict(pool=m, visible=n, offset=0, split=dict(query_K_B=n*256), signed=dict(query_K_B=n*256))
    snapshots = {}
    for module, key, label in [(hull, "Reader", "reader"), (hull.walker, "KeyReads", "K"),
                               (hull.issuer, "ValueStore", "V")]:
        cls = getattr(module, key)
        def keep(*args, cls=cls, label=label):
            instance = cls(*args)
            snapshots[label] = instance
            return instance
        setattr(module, key, keep)
    try:
        result = hull.serve_one(writer, q, keys, values, ref, {}, 65536, "frontier", vmax)
    except AssertionError as error:
        frame = traceback.extract_tb(error.__traceback__)[-1]
        result = dict(exception="AssertionError", file=Path(frame.filename).name,
                      line=frame.lineno, text=frame.line)
    dense, ceiling = hull.completion.dense_words(q, hull.p.prior.decode(keys), hull.p.prior.decode(values),
                                                hull.iv, hull.gate)
    assert np.all(dense == 0) and ceiling == [0.] * 4
    record = dict(sparse_result=result, certified_dense_bound=ceiling, dense_out_word0=float(dense[0,0]),
                  separately_paid_norm_B=128, sparse_ledger=snapshots["reader"].ledger() if "reader" in snapshots else {},
                  sparse_raw_K_B=256*len(snapshots["K"].dots) if "K" in snapshots else 0,
                  sparse_raw_V_B=256*(len(snapshots["V"].stored)+n-m) if "V" in snapshots else 0,
                  fresh_dense_K_B=keys.nbytes, fresh_dense_V_B=values.nbytes)
    record["K_after_dense_B"] = (sum(record["sparse_ledger"].values()) +
                                  record["sparse_raw_K_B"] + record["fresh_dense_K_B"])
    record["V_after_dense_B"] = record["sparse_raw_V_B"] + record["fresh_dense_V_B"]
    output.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(json.dumps(record, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for arg in ("source", "repo", "config", "output"):
        parser.add_argument(arg, type=Path)
    regression(**vars(parser.parse_args()))
