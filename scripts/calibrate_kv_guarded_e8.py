#!/usr/bin/env python3
"""Fit four upward lattice-radius classes on two pinned original calibration prompts."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import distance_upper, up
from kv_guarded_e8_values import lattice_radius
from kv_lattice_native import NativeLatticeCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_selective_lattice import ARTIFACTS


DENOMINATOR = 1024


def fit(histogram):
    """Exact integer dynamic program minimizing total excess on the dyadic grid."""
    support = np.flatnonzero(histogram).tolist()
    interior = [v for v in support if 0 < v < DENOMINATOR]
    counts = np.r_[0, np.cumsum(histogram)]
    weights = np.r_[0, np.cumsum(histogram * np.arange(len(histogram)))]
    def cost(a, b):
        return int(b * (counts[b+1] - counts[a+1]) - (weights[b+1] - weights[a+1]))
    # Each occupied cell is rounded to its smallest chosen upper endpoint.
    # An interior endpoint in an empty gap can move left without increasing loss.
    state = {-1: (0, ())}
    for i in range(4):
        new = {}
        for endpoint in ([DENOMINATOR] if i == 3 else interior):
            choices = [(c + cost(prev, endpoint), seq + (endpoint,)) for prev, (c, seq) in state.items()
                       if prev < endpoint and counts[prev + 1] < counts[endpoint + 1]]
            if choices:
                new[endpoint] = min(choices)
        state = new
    return state[DENOMINATOR]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--traces", required=True, type=Path)
    parser.add_argument("--long-library", required=True, type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    pinned = cohort_manifest(args.artifacts, "original")
    prompts = [p for p in pinned.values() if p["split"] == "calibration" and p["split_index"] == 0]
    if len(prompts) != 2 or {p["workload"] for p in prompts} != {"pg19", "ruler"}:
        raise ValueError("expected the first original calibration prompt of each workload")
    samples, hashes = [], {}
    for p in prompts:
        folder = args.traces / p["id"]
        files = prompt_layer_hashes(folder, p, pinned)
        for layer in (0, 13, 27):
            name = f"layer_{layer:02d}.npz"
            with verified_layer(folder / name, files) as capture:
                values = capture["v"]
                for group in range(2):
                    start = sha256(f"{p['id']}/{layer}/{group}".encode()).digest()[0] % 64
                    samples.append(np.ascontiguousarray(values[start:p["query_positions"][0]:64, group]))
            hashes[f"{p['id']}/{name}"] = files[name]
    words = np.concatenate(samples)
    codec = NativeLatticeCodec(args.long_library)
    payload = codec.pack(words)
    scales = np.ascontiguousarray(payload[:, :2]).view("<u2").ravel()
    base = lattice_radius(scales, np.full(len(words), 3, dtype=np.uint8))
    residual = distance_upper(expand_bf16(words), codec.decode(payload))
    if np.any(residual > base):
        raise ArithmeticError("calibration residual outside the uniform lattice radius")
    ratio = np.divide(residual, base, out=np.zeros_like(residual), where=base > 0.)
    cells = np.where(residual == 0., 0, np.minimum(DENOMINATOR, np.ceil(DENOMINATOR * up(ratio)))).astype(int)
    histogram = np.bincount(cells, minlength=DENOMINATOR + 1)
    excess, levels = fit(histogram)
    record = dict(denominator=DENOMINATOR, levels=levels, rows=len(words), excess_units=excess,
                  layer_sha256=hashes, sample_sha256=sha256(words.astype("<u2").tobytes()).hexdigest(),
                  canonical_sha256=sha256(payload.tobytes()).hexdigest(),
                  cell_counts={str(k): int(histogram[k]) for k in np.flatnonzero(histogram)})
    args.output.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(levels, len(words), excess)


if __name__ == "__main__":
    main()
