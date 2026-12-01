#!/usr/bin/env python3
"""Reprice unchanged calibrated radius-selector decisions with direct value wires and both key layouts."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from kv_lattice_residue import line
from replay_kv_lattice_residue import BUDGETS, digest, key, percentile


def identity(r):
    return (*key(r), int(r["position"]))


def read_widths(path):
    with gzip.open(path, "rt") as f:
        values = {}
        for row in csv.DictReader(f):
            i = identity(row)
            if i in values:
                raise ValueError("duplicate value layout identity")
            values[i] = row
        return values


def summarize(before, after, dense, older, with_union):
    out = {"p95_dense_percent": percentile(100 * after / dense, 95), "by_budget": {}}
    for pct in BUDGETS:
        old = 100 * before <= pct * dense
        new = 100 * after <= pct * dense
        row = {
            "previous": int(old.sum()),
            "new": int(new.sum()),
            "kept": int((old & new).sum()),
            "lost": int((old & ~new).sum()),
            "gained": int((~old & new).sum()),
        }
        if with_union:
            incumbent = 100 * older <= pct * dense
            row.update(previous_union=int((incumbent | old).sum()), new_union=int((incumbent | new).sum()))
        out["by_budget"][str(pct)] = row
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    args = ap.parse_args()
    direct_path = args.artifacts / "kv_decoder_lattice_residue_groups_16k.csv.gz"
    compact_path = args.artifacts / "kv_decoder_lattice_residue_compact_groups_16k.csv.gz"
    keys_path = args.artifacts / "kv_decoder_guarded_e8_groups_16k.jsonl.gz"
    direct, compact = read_widths(direct_path), read_widths(compact_path)
    with gzip.open(keys_path, "rt") as f:
        matches = {}
        for r in map(json.loads, f):
            i = identity(r)
            if i in matches or "rank4_calibrated" not in r["methods"]:
                raise ValueError("missing or duplicated calibrated method")
            matches[i] = r
    if len(matches) != 7168 or set(matches) != set(direct) or set(matches) != set(compact):
        raise ValueError("incomplete calibrated full-cohort join")
    ids = sorted(matches)
    n = np.array([i[-1] for i in ids], dtype=np.int64)
    dense = 512 * n
    older = np.array([int(direct[i]["best_archived_backing"]) for i in ids], dtype=np.int64)
    methods = [matches[i]["methods"]["rank4_calibrated"] for i in ids]
    for i, m in zip(ids, methods, strict=True):
        src = matches[i]
        v = 79 * i[-1]
        if (
            m["short_rows"]
            or m["value_fields"]["long_payload"] != v
            or m["value_fields"]["descriptor"] != 16
            or m["value_bytes"] != v + 16
            or sum(m["value_fields"].values()) != v + 16
            or len(m["certified_per_head"]) != 6
            or max(m["certified_per_head"]) > 0.05
            or int(src["dense_bytes"]) != 512 * i[-1]
            or int(direct[i]["dense_bytes"]) != int(src["dense_bytes"])
            or int(compact[i]["dense_bytes"]) != int(src["dense_bytes"])
        ):
            raise ArithmeticError("incompatible vector, radius or dense accounting")

    def col(field):
        return np.array([int(m[field]) for m in methods], dtype=np.int64)

    results = {}
    for k, prefix in (("ordinary", ""), ("mixed", "mixed_")):
        base = col(prefix + "backing_bytes")
        aligned = col(prefix + "aligned_backing_bytes")
        prior_rereads = col(prefix + "value_reread_bytes")
        scans, rem = np.divmod(prior_rereads, 79 * n + 16)
        if np.any(rem) or np.any(base != col(prefix + "key_bytes") + 79 * n + 16 + col("norm_bytes")):
            raise ArithmeticError("calibrated stream does not decompose into charged fields")
        table = {}
        for label, ledger, kind in (
            ("canonical", None, ""),
            ("direct88", direct, "adaptive88"),
            ("parity", compact, "parity"),
            ("directory", compact, "directory"),
            ("compact79", compact, "compact79"),
            ("compact80", compact, "compact80"),
            ("compact82", compact, "compact82"),
            ("compact88", compact, "compact88"),
        ):
            tight = 79 * n if ledger is None else np.array([int(ledger[i][kind + "_bytes"]) for i in ids])
            padded = line(79 * n) if ledger is None else np.array([int(ledger[i][kind + "_aligned"]) for i in ids])
            delta = tight - 79 * n
            full = base + delta
            table[label] = {
                "tight": summarize(base, full, dense, older, True),
                "aligned": summarize(aligned, aligned + padded - line(79 * n), dense, older, False),
                "full_value_rereads": summarize(
                    base + prior_rereads, full + prior_rereads + scans * delta, dense, older, False
                ),
            }
        results[k] = table
    result = {
        "groups": len(ids),
        "calibration_descriptor_bytes_retained": 16,
        "aligned_descriptor_charge_retained": 128,
        "all_long_rows": True,
        "key_layouts": results,
        "protocol": (
            "Retain every archived calibrated all-long decision, six-head certificate, descriptor, norm and "
            "key bill. Replace only the longitudinal 79-byte stream by the causal direct value record "
            "and its row directory. Reprice each actual historical value reread by the same size delta."
        ),
        "input_sha256": {p.name: digest(p.read_bytes()) for p in (direct_path, compact_path, keys_path)},
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
