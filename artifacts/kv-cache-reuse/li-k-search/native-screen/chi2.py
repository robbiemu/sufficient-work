"""Exploratory binary64 diagnostic, added after the frozen range screen.

These numbers are not directed certificates or metered reader outputs. They
test whether an averaged likelihood-ratio condition merits implementation.
The frozen ranks, input words and key-only bases are not retuned.
"""
import argparse
from pathlib import Path
import json
import math

import numpy as np


def values(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def lse(vector):
    maximum = vector.max()
    return float(maximum + np.log(np.exp(vector - maximum).sum()))


def run(capture, bases):
    results = []
    for layer in (0, 13, 27):
        with np.load(capture / f"layer-{layer:02}.npz", allow_pickle=False) as z:
            keys, vals = values(z["key_words"]), values(z["value_words"])
            queries, positions = values(z["query_words"]), z["query_positions"].copy()
        for index, pos in enumerate(positions):
            n = int(pos) + 1
            k, v = keys[:n], vals[:n]
            basis = np.load(bases / f"basis-{layer:02}-{n}.npy", allow_pickle=False)
            energy = (v * v).sum(axis=1)
            for head, q in enumerate(queries[index]):
                s = k @ q / math.sqrt(128)
                ds = lse(s)
                p = np.exp(s - ds)
                m2, o = p @ energy, p @ v
                for rank in (1, 2, 4, 8, 16, 32, 64, 96, 127):
                    b = basis[:, :rank]
                    t = k @ (b @ (b.T @ q)) / math.sqrt(128)
                    dt = lse(t)
                    pp = np.exp(t - dt)
                    mp2, op = pp @ energy, pp @ v
                    # Roundoff can make an exactly nonnegative expression tiny
                    # and negative. This clipping is explicitly diagnostic.
                    chi2 = max(0, math.expm1(ds + lse(2*t-s) - 2*dt))
                    chi, ratio = math.sqrt(chi2), math.sqrt(mp2 / m2)
                    results.append({"layer": layer, "n": n, "h": head, "r": rank,
                                    "chi2": chi2, "chi_bound": chi, "ratio": ratio,
                                    "proxy_exact_error": float(np.linalg.norm(op-o) / math.sqrt(m2)),
                                    "bound_c039": chi + .039 * ratio,
                                    "bound_c0028": chi + .0028 * ratio})
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--bases", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.capture, args.bases), indent=2) + "\n")
