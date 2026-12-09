#!/usr/bin/env python3
"""Dense diagnostic for the proposal cost of uniform and ideal leaf caps."""

import argparse
import json
import math
from pathlib import Path

import numpy as np


def decode(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("ledger", type=Path, nargs="+")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    profiles = []
    for ledger in args.ledger:
        for case in json.loads(ledger.read_bytes())["cases"]:
            history = case["case"].removeprefix("smollm3-")
            path = args.raw / "smollm3" / history / "layer_17.npz"
            with np.load(path, allow_pickle=False) as archive:
                k = decode(archive["k"][:, 0])
                q = decode(archive["q"][:, :4])
                positions = archive["query_positions"]
            for r in case["rows"]:
                m, off = r["pool"], r["offset"]
                n = int(positions[off]) + 1
                scores = q[off] @ k[:n].T / math.sqrt(k.shape[1])
                w = np.exp(scores[:, :m] - scores.max(axis=1, keepdims=True))
                tau = np.exp2(-np.asarray(r["stops"]) / 4)
                true = np.minimum(1., w / tau[:, None]).max(axis=0).sum()
                region = w.reshape(len(w), -1, 16).max(axis=2)
                ideal = 16 * np.minimum(1., region / tau[:, None]).max(axis=0).sum()
                profiles.append(dict(case=case["case"], offset=off, pool=m,
                                     mean_weight=w.mean(axis=1).tolist(),
                                     uniform_to_actual_mass=(1. / w.mean(axis=1)).tolist(),
                                     expected_shared_sample=float(true),
                                     expected_ideal_16_row_proposals=float(ideal),
                                     ideal_leaf_inflation=float(ideal / true)))
    with args.output.open("x") as stream:
        json.dump(profiles,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
