#!/usr/bin/env python3
"""Check outward prefix norm metadata and screen ordinary unsampled mass."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, norm_bounds
from lower_stop import predict
from replay_stop import GRID, li


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("captures", "manifest", "stops", "direct", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_bytes())
    reference = json.loads(args.stops.read_bytes())["rows"]
    stops = {(row["prompt"], row["layer"], row["group"], row["position"]): row for row in reference}
    direct = json.loads(args.direct.read_bytes())["first_entry"]
    entries = {tuple(row[:4]): row[4] for row in direct}
    rows = []
    for pidx, prompt in enumerate(manifest["prompts"]):
        for name, digest in prompt["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            path = args.captures / prompt["id"] / name
            with path.open("rb") as src:
                assert hashlib.file_digest(src, "sha256").hexdigest() == digest
            with np.load(path, allow_pickle=False) as arrays:
                q, k, v = (arrays[key] for key in ("q", "k", "v"))
                assert arrays["query_positions"].tolist() == prompt["query_positions"]
            for group in range(2):
                keys, values = li.decode(k[:,group]), li.decode(v[:,group])
                squares = np.einsum("ij,ij->i", values, values)
                # Equivalent to streaming one max update per append and storing
                # the current upper at each immutable 128-row tile boundary.
                vmax_by_row = np.maximum.accumulate(norm_bounds(values)[1])
                assert np.all(vmax_by_row >= np.sqrt(squares))
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    key = (prompt["id"], layer, group, pos)
                    n, m = stops[key]["n"], stops[key]["pool"]
                    assert n == pos + 1 and m % 128 == 0
                    qs = li.decode(q[offset,group * 6:(group + 1) * 6])
                    logits = (qs @ keys[:n].T) / math.sqrt(qs.shape[1])
                    weights = np.exp(logits - logits.max(axis=1, keepdims=True))
                    rng = np.random.default_rng(np.random.SeedSequence([7, pidx, layer, group, pos]))
                    draws = 1. - rng.random(m)
                    enter = np.searchsorted(-GRID, -weights[:, :m] / draws, side="left")
                    floor = np.where(enter < len(GRID), down(GRID[np.minimum(enter, len(GRID) - 1)] * draws), 0.)
                    assert np.all(floor <= weights[:, :m])
                    hit = []
                    for head, w in enumerate(weights):
                        operands = (w, values[:n], squares[:n], m, draws)
                        vmax = vmax_by_row[m - 1]
                        assert predict(*operands, w, vmax=vmax) == stops[key]["methods"]["bennett"]["levels"][head]
                        hit.append(predict(*operands, floor[head], vmax=vmax))
                    assert hit == entries[key]
                    hit_mask = weights[:, :m] >= GRID[hit, None] * draws
                    # Every head gets credit for all values read by any head,
                    # as well as the entire exact tail.
                    visible = hit_mask.any(axis=0)
                    omitted = weights[:, :m][:, ~visible].sum(axis=1) / weights.sum(axis=1)
                    rows.append(dict(prompt=prompt["id"], layer=layer, group=group, position=pos,
                                     workload=prompt["workload"], upper_norm=vmax,
                                     ordinary_unread_share=omitted.tolist()))
    assert len(rows) == len(stops) == 256
    print("Outward norm field preserves 3,072 head/arm stopping decisions.")
    summary = {}
    for workload in ("pg19", "ruler"):
        worst = [max(r["ordinary_unread_share"]) for r in rows if r["workload"] == workload]
        summary[workload] = {"groups": len(worst), "below_5pct_ordinary_unread": sum(x <= .05 for x in worst),
                             "p50_worst_head_unread": sorted(worst)[(len(worst) - 1) // 2],
                             "p95_worst_head_unread": sorted(worst)[(95 * len(worst) - 1) // 100]}
    args.output.write_text(json.dumps({"summary": summary, "rows": rows}, separators=(",", ":")) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
