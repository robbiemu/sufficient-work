#!/usr/bin/env python3
"""Recheck saved compact pressures against the 5% value-RMS target."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, norm_bounds, up
from replay_li_levels import decode


EPSILON_LO = down(.05)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def accept(pressure, mhi, rmslo):
    return np.isfinite(pressure) & (pressure >= 0) & (up(pressure * mhi) <= down(EPSILON_LO * rmslo))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "receipt", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    assert sha(args.manifest) == "dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b"
    pinned = {p["id"]: p for p in manifest["prompts"]}
    with gzip.open(args.receipt, "rt") as stream:
        cases = [case for line in stream if (case := json.loads(line)).get("route") == "native_sealed"]
    assert len(cases) == 64
    rows = []
    for (prompt, layer) in sorted({(c["prompt"], c["layer"]) for c in cases}):
        p = pinned[prompt]
        name = f"layer_{layer:02d}.npz"
        capture = args.captures / prompt / name
        assert sha(capture) == p["layer_file_sha256"][name]
        with np.load(capture, allow_pickle=False) as stream:
            qs, ks, vs, positions = (stream[key] for key in ("q", "k", "v", "query_positions"))
        for case in (c for c in cases if (c["prompt"], c["layer"]) == (prompt, layer)):
            offset, g = case["offset"], case["group"]
            assert case["position"] == positions[offset] == p["query_positions"][offset]
            assert case["capture_file_sha256"] == p["layer_file_sha256"][name]
            n = case["position"] + 1
            values = decode(vs[:n, g])
            lo, hi = norm_bounds(values)
            mhi = float(hi.max())
            minimum = float(lo.min())
            pressure = np.asarray(case["pressure"])
            absolute = up(pressure * mhi)
            accepted = accept(pressure, mhi, minimum)
            # This dense diagnostic is an oracle for the scale. It uses raw K/V
            # and ordinary FP64 and provides no additional online acceptance.
            scores = decode(qs[offset, g * 6:g * 6 + 6]) @ decode(ks[:n, g]).T / np.sqrt(qs.shape[-1])
            w = np.exp(scores - scores.max(1)[:, None])
            squares = np.einsum("ij,ij->i", values, values)
            rms = np.sqrt((w @ squares) / w.sum(1))
            directed = np.asarray(case["directed_error_upper"])
            rows.append({**case, "visible_rows": n, "value_max_upper": mhi,
                         "value_min_lower": minimum, "min_guard_pass": accepted.tolist(),
                         "required_rms_share": (pressure / .05).tolist(),
                         "dense_rms": rms.tolist(), "oracle_rms_pressure": (absolute / rms).tolist(),
                         "oracle_recertify": (absolute <= .05 * rms).tolist(),
                         "oracle_directed_error_over_rms": (up(directed * mhi) / rms).tolist()})
    summary = {}
    for workload in ("pg19", "ruler"):
        subset = [r for r in rows if r["workload"] == workload]
        summary[workload] = {"groups": len(subset),
                             "min_all_heads": sum(all(r["min_guard_pass"]) for r in subset),
                             "oracle_all_heads": sum(all(r["oracle_recertify"]) for r in subset),
                             "min_passing_heads": sum(sum(r["min_guard_pass"]) for r in subset),
                             "oracle_passing_heads": sum(sum(r["oracle_recertify"]) for r in subset),
                             "max_oracle_upper": max(max(r["oracle_directed_error_over_rms"]) for r in subset)}
    args.output.write_text(json.dumps({"manifest_sha256": sha(args.manifest), "input_sha256": sha(args.receipt),
                                       "source_sha256": sha(Path(__file__)), "summary": summary, "rows": rows},
                                      indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
