#!/usr/bin/env python3
"""Assemble four pinned near-32K Spark inputs and independent BF16 references."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from kv_cert_intervals import norm_bounds
from kv_cert_reference import dense_reference_bounds
from replay_kv_centered_summary import HEADS, PAGE, WIDTH, seal_values
from replay_kv_decoder_headroom import expand_bf16

MANIFEST = ROOT / "artifacts/kv_decoder_fresh_continuation_manifest.json"
PINS = (
    ("pg19", "pg19-test-5956-32768", 0, 1),
    ("pg19", "pg19-test-5956-32768", 27, 0),
    ("ruler", "ruler-niah_multikey_1-seed-13-32768", 0, 1),
    ("ruler", "ruler-niah_multikey_1-seed-13-32768", 27, 0),
)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_inputs(captures, out, reference):
    manifest = json.loads(MANIFEST.read_text())
    prompts = {p["id"]: p for p in manifest["prompts"]}
    out.mkdir(parents=True, exist_ok=True)
    cells = []
    for workload, name, layer, group in PINS:
        p = prompts[name]
        filename = f"layer_{layer:02d}.npz"
        path = captures / name / filename
        source = p["layer_file_sha256"][filename]
        if digest(path) != source:
            raise ValueError(f"capture digest mismatch for {path}")
        with np.load(path) as raw:
            if raw["query_positions"].tolist() != p["query_positions"]:
                raise ValueError(f"query positions mismatch for {path}")
            n = p["query_positions"][0] + 1
            sealed = p["prefill_length"] // PAGE * PAGE
            q = raw["q"][0, group * HEADS:(group + 1) * HEADS]
            k, v = raw["k"][:n, group], raw["v"][:n, group]
        q64, k64, v64 = expand_bf16(q), expand_bf16(k), expand_bf16(v)
        stat = seal_values(v64[:sealed].reshape(-1, PAGE, WIDTH))
        center = (stat.center.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
        lo, hi = norm_bounds(v64[:sealed])
        target = out / f"{workload}-L{layer}-g{group}.npz"
        np.savez(target, q=q, k=k, v=v, center=center, operator=stat.operator,
                 center_error=stat.center_error, cap_lo=lo.max(), cap_hi=hi.max(),
                 key_peak=np.abs(k64[:sealed]).max(), sealed=sealed)
        dense = dense_reference_bounds(q64, k64, v64)
        cells.append({
            "file": target.name, "sha256": digest(target), "trace_sha256": source,
            "prompt": name, "layer": layer, "group": group,
            "position": n - 1, "sealed": sealed,
            "dense_lower": dense.lower.tolist(), "dense_upper": dense.upper.tolist(),
            "peak_square_units": str(dense.peak_square_units),
        })
        print(target.name, n, sealed, flush=True)
    reference.write_text(json.dumps({"manifest_sha256": digest(MANIFEST), "cells": cells},
                                    indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    write_inputs(args.captures, args.out, args.reference)


if __name__ == "__main__":
    main()
