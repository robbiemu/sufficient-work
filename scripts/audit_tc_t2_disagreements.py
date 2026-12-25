#!/usr/bin/env python3
"""Run the pre-existing directed Decimal audit on every raw disagreement."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
from time import perf_counter

from audit_tc_t2_cutoff import audit
from replay_tc_t2_certified import digest, trace_data


def check(root, path):
    record = json.loads(path.read_text())
    (w, x, y, v, t, cuts), meta = trace_data(root/record["trace"])
    if any(record[k] != value for k, value in meta.items() if k != "common_validation_ms"):
        raise ValueError("receipt does not identify the pinned inputs and thresholds")
    witnesses = {(r["candidate"], r["query_slot"], r["cut_slot"]): r for r in record["witnesses"]}
    errors = {tuple(idx) for r in record["methods"].values() for idx in r["audit"]["raw_errors"]}
    for i, j, k in sorted(errors):
        expected = witnesses[i, j, k]
        tau = Decimal.from_float(float(cuts[j, k]))
        start = perf_counter()
        result = audit(w, None, x[i], v[j], int(y[i]), int(t[j]), tau)
        elapsed = perf_counter()-start
        lo, hi = map(Decimal.from_float, expected["interval"])
        left, right = map(Decimal, result["score_interval"])
        if max(lo, left) > min(hi, right):
            raise AssertionError("disjoint intervals")
        if result["decision"] != ("accept" if expected["decision"] else "reject"):
            raise AssertionError("undecided or wrong flag")
        yield dict(trace=record["trace"], input_sha256=meta["input_sha256"],
                   receipt_sha256=digest(path), candidate=i, query=meta["query_ids"][j],
                   cutoff=str(tau), cutoff_bits32=meta["cutoff_bits32"][j][k],
                   elapsed_s=elapsed, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("receipts", type=Path, nargs="+")
    args = parser.parse_args()
    for path in args.receipts:
        for result in check(args.inputs, path):
            print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
