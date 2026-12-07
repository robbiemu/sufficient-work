#!/usr/bin/env python3
"""Recover the existing first-entry stopping schedules on new greedy traces."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from lower_stop import predict
from replay_stop import GRID, li
from replay_join import sha, write_gzip
from replay_leaf_width import read_operands, stats


def replay(args):
    pin = json.loads(args.manifest.read_bytes())
    rows = []
    for pidx, prompt in enumerate(pin["prompts"]):
        for file, digest in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.split("_")[-1])
            qbits, kbits, vbits = read_operands(args.captures, prompt, file, digest)
            for group in range(2):
                keys, vals = li.decode(kbits[:, group]), li.decode(vbits[:, group])
                v2 = np.einsum("ij,ij->i", vals, vals)
                for offset in pin["primary_offsets"]:
                    if offset >= len(prompt["query_positions"]):
                        continue
                    pos = prompt["query_positions"][offset]
                    n = pos + 1
                    m = (n - 64) // 128 * 128
                    q = li.decode(qbits[offset, 6 * group:6 * group + 6])
                    scores = q @ keys[:n].T / math.sqrt(q.shape[-1])
                    weights = np.exp(scores - scores.max(1, keepdims=True))
                    marks = 1. - np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, pos])).random(m)
                    e = np.searchsorted(-GRID, -weights[:, :m] / marks, side="left")
                    floor = np.where(e < len(GRID), np.nextafter(GRID[np.minimum(e, len(GRID) - 1)] * marks, 0.), 0.)
                    assert np.all(floor <= weights[:, :m])
                    levels = [predict(w, vals[:n], v2[:n], m, marks, lo) for w, lo in zip(weights, floor)]
                    fallback = any(j is None for j in levels)
                    chosen = GRID[np.array([j if j is not None else len(GRID) - 1 for j in levels])]
                    hit = weights[:, :m] >= chosen[:, None] * marks
                    eff = np.where(hit, np.maximum(weights[:, :m], chosen[:, None]), 0.)
                    with_tail = np.concatenate((eff, weights[:, m:]), axis=1)
                    numerator = with_tail @ vals[:n]
                    denominator = with_tail.sum(1)
                    reference = (weights @ vals[:n]) / weights.sum(1)[:, None]
                    rms = np.sqrt((weights @ v2[:n]) / weights.sum(1))
                    out = numerator / denominator[:, None]
                    for head, level in enumerate(levels):
                        if level is None:
                            out[head] = reference[head]
                    error = np.linalg.norm(out - reference, axis=1) / rms
                    assert np.all(error <= .05)
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"], context=prompt["nominal_context"],
                                     layer=layer, group=group, offset=offset, position=pos, n=n, pool=m,
                                     methods={"first_entry": {"levels": levels, "fallback": fallback,
                                                              "sampled_rows": m if fallback else int(hit.any(0).sum()),
                                                              "worst_error": float(error.max()), "light_allowed": True}}))
        print(prompt["id"], flush=True)
    return rows


def summarize(rows):
    out = {}
    for workload, context in sorted({(r["workload"], r["context"]) for r in rows}):
        panel = [r for r in rows if (r["workload"], r["context"]) == (workload, context)]
        out[f"{workload}-{context}"] = dict(calls=len(panel),
            sample_rows=stats(r["methods"]["first_entry"]["sampled_rows"] for r in panel),
            sample_frac=stats(r["methods"]["first_entry"]["sampled_rows"]/r["pool"] for r in panel),
            fallbacks=sum(r["methods"]["first_entry"]["fallback"] for r in panel),
            max_observed_error=max(r["methods"]["first_entry"]["worst_error"] for r in panel))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("captures", "manifest", "output"):
        p.add_argument(field, type=Path)
    args = p.parse_args()
    rows = replay(args)
    write_gzip(args.output, {"sha256": {"source": sha(Path(__file__)), "manifest": sha(args.manifest)},
                             "summary": summarize(rows), "rows": rows})


if __name__ == "__main__":
    main()
