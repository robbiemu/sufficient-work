#!/usr/bin/env python3
"""Recompute the archived 32-row decisions and split four original-panel cells."""
import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np

import replay_li_levels as li
from replay_leaf_width import ROOT, REVISION, archived_summary, build_index, digest, replay_query, summary, write_receipt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("spark_inputs", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()

    source = ROOT / "artifacts/kv_decoder_fresh_continuation_manifest.json"
    manifest = json.loads(source.read_bytes())
    pins = ROOT / "artifacts/kv-summary-sprint/spark-dense-reference.json.gz"
    with gzip.open(pins, "rt") as f:
        spark = json.load(f)
    assert spark["manifest_sha256"] == digest(source)
    archived_file = ROOT / "artifacts/kv-summary-sprint/li-spatial.json.gz"
    archived = archived_summary(archived_file)
    captures = {q["id"]: (i, q) for i, q in enumerate(manifest["prompts"])}
    rows = []
    for cell in spark["cells"]:
        prompt, layer, group, pos = (cell[k] for k in ("prompt", "layer", "group", "position"))
        index, manifest_prompt = captures[prompt]
        assert manifest_prompt["layer_file_sha256"][f"layer_{layer:02d}.npz"] == cell["trace_sha256"]
        assert pos == manifest_prompt["query_positions"][0]
        path = args.spark_inputs / cell["file"]
        assert digest(path) == cell["sha256"]
        with np.load(path, allow_pickle=False) as f:
            vectors = []
            for field, shape in (("q", (6, 128)), ("k", (pos + 1, 128)), ("v", (pos + 1, 128))):
                b = f[field]
                assert b.shape == shape and b.dtype == np.dtype("<u2")
                assert np.all((b & 0x7f80) != 0x7f80)
                vectors.append(li.decode(b))
            q, k, v = vectors
        n = pos + 1
        m = (n - 64) // 128 * 128
        v2 = np.einsum("ij,ij->i", v, v)
        seed = [7, index, layer, group, pos]
        box = build_index(k[:m])
        legacy_perm, center, radius = li.leaves(k[:m], spatial=True)
        logits = q @ k.T / math.sqrt(128)
        ref = logits.max(1)
        logw = logits - ref[:, None]
        ball = (q @ center.T + np.linalg.norm(q, axis=1)[:, None] * radius) / math.sqrt(128) - ref[:, None]
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
        uniforms = 1. - rng.random(m)
        for row in replay_query(q, k, v, v2, n, m, seed, box):
            original, = (r for r in archived if (r["prompt"], r["layer"], r["group"], r["offset"], r["epsilon"])
                         == (prompt, layer, group, 0, row["epsilon"]))
            assert (row["sampled_rows"], row["levels"], row["pool"], row["n"]) == (
                original["sampled_rows"], original["levels"], original["pool"], original["n"]
            )
            counts = original["reconstructed_candidate_rows"]
            control = row["widths"]["32"]["oracle"]
            assert control["candidate_rows"] == counts["row_maximum_over"]
            assert control["whole_leaf_rows"] == counts["whole_maximum_over"]
            assert control["necessary_whole_leaf_rows"] == counts["whole_necessary_over"]
            # The archived ball used unrounded binary64 centers. Reproduce
            # that arm separately from the new stored BF16 center arm.
            shift = -np.log(li.GRID[row["levels"]])[:, None]
            legacy = li.diagnostics((logw[:, :m] + shift).max(0)[legacy_perm], uniforms[legacy_perm],
                                    (ball + shift).max(0), n)
            assert legacy["ball_rows"] == counts["ball_over"]
            assert all(legacy[key] == original[key] for key in legacy)
            row["legacy_ball_rows"] = legacy["ball_rows"]
            row.update(workload=cell["file"].split("-")[0], prompt=prompt, layer=layer, group=group, offset=0,
                       position=pos, original_32_matches=True)
            rows.append(row)
        print(f"Reproduced archived 32-row decisions for {cell['file']} at all four tolerances", flush=True)
    output = dict(revision=REVISION, fresh_manifest_sha256=digest(source), spark_receipt_sha256=digest(pins),
                  pinned_li_archive_sha256=digest(archived_file), offsets=[0], rows=rows, summary=summary(rows))
    write_receipt(args.output, output)


if __name__ == "__main__":
    main()
