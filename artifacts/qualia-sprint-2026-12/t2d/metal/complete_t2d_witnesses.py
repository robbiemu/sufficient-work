#!/usr/bin/env python3
"""Extend the selected CPU audits to every distinct observed cutoff disagreement."""

import argparse
from decimal import Decimal
import json
from pathlib import Path

from replay_t2d_metal import DOMAINS, capture, digest, directed_audit


def pair(row):
    return row["cutoff"], row["row"], row["query"]


def complete(args, domain):
    source_hash, values = capture(args, domain)
    weights, bias, rows, labels, validation, val_labels, _, _ = values
    freeze = json.loads((args.output/f"{domain}-frozen.json").read_text())
    timing = json.loads((args.output/f"{domain}-timing.json").read_text())
    if source_hash != freeze["capture_sha256"] or digest(args.output/f"{domain}-operator.npz") != timing["operator_sha256"]:
        raise ValueError("the frozen inputs or device output changed")
    cutoffs = list(freeze["cutoffs"].values())
    compare = json.loads((args.output/f"{domain}-cpu-comparison.json").read_text())
    requested = sorted({pair(row) for row in compare["disagreements"]})
    verified = {pair(row): row for row in map(json.loads, (args.output/f"{domain}-directed.jsonl").read_text().splitlines())}
    if not set(verified).issubset(requested):
        raise ValueError("the selected checks must be a subset of the observed disagreements")
    with (args.output/f"{domain}-all-directed.jsonl").open("x") as stream:
        for cutoff, row, query in requested:
            identity = cutoff, row, query
            if identity in verified:
                result = verified[identity]
            else:
                check = directed_audit(weights, bias, rows[row], validation[query], int(labels[row]),
                                       int(val_labels[query]), Decimal.from_float(cutoffs[cutoff][query]))
                result = dict(cutoff=cutoff, row=row, query=query, **check)
            stream.write(json.dumps(result, allow_nan=False) + "\n")
            stream.flush()
            print(f"{domain} row={row} query={query} cutoff={cutoff} {result['decision']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("capture", "capture-manifest", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    for domain in DOMAINS:
        complete(args, domain)


if __name__ == "__main__":
    main()
