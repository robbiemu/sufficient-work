#!/usr/bin/env python3
"""Post-run true ordinary mass pressure for page omission at both endpoints."""
import argparse
import math
from pathlib import Path

import numpy as np

from exact_slack import data, prior, wire

ETA = (1e-4, 0.001, (0.05**2)/(1+0.05**2), 0.005, 0.01, 0.02, 0.05)


def mass_profile(capture, output):
    _, queries, keys, values, rows = data(capture)
    result = []
    for q, row in zip(queries, rows):
        m, n = row["m"], row["n"]
        logits = q @ prior.decode(keys[:n]).T / math.sqrt(wire.D)
        weights = np.exp(logits-logits.max(axis=1, keepdims=True))
        weights /= weights.sum(axis=1, keepdims=True)
        pages = weights[:, :m].reshape(len(q), -1, wire.PAGE).sum(axis=-1)
        order = np.argsort(pages.max(axis=0), kind="stable")  # low to high
        mass = np.cumsum(pages[:, order], axis=1)
        individual_best = np.cumsum(np.sort(pages, axis=1), axis=1)
        result.append(dict(offset=row["offset"], total_pages=pages.shape[1],
            sampled_weight_blind_outline=dict(
                methodology="True masses in the dense verifier. No clock, sample stopping or issue check.",
                maximum_omitted_fraction_if_order_omits={k: mass[:,k-1].tolist() for k in
                                                        (1,2,4,8,16,32,64,128,256)},
                threshold_results=[dict(max_full_ordinary_fraction=eta,
                         maximum_omitted_in_this_order=int(np.count_nonzero(np.max(mass, axis=0) <= eta)),
                         upper_on_number_omittable_any_order=int(np.count_nonzero(
                             np.max(individual_best, axis=0) <= eta))) for eta in ETA])))
    prior.save_json(output, result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    mass_profile(args.capture, args.output)

