#!/usr/bin/env python3
"""Apply the prior sealed-prefix query transport replay to actual greedy queries."""

import argparse
import gzip
import json
from pathlib import Path
from collections import defaultdict

import numpy as np

from replay_kv_decoder_headroom import expand_bf16
from replay_leaf_width import digest, array_digest, read_operands
import replay_temporal as temporal

HERE = Path(__file__).resolve().parent


def greedy_rows(args, panel):
    temporal.WIDTHS = (32, 128, 1024, 8192)
    rows, contexts = [], []
    for p in panel["prompts"]:
        qs = p["query_positions"]
        assert qs == list(range(p["prefill_length"], p["prefill_length"] + 64))
        tokens = np.load(args.captures / p["id"] / "token_ids.npy", allow_pickle=False)
        assert tokens.dtype == np.dtype("<u4")
        assert array_digest(tokens) == p["token_ids_sha256_le_u32"]
        assert tokens[qs].tolist() == p["generated_ids"]
        assert array_digest(tokens[:qs[0]]) == p["prefill_sha256_le_u32"]
        for file, expected in p["layer_file_sha256"].items():
            q, k, _ = read_operands(args.captures, p, file, expected)
            layer = int(Path(file).stem.split("_")[-1])
            for group in range(2):
                first = len(rows)
                x = temporal.group_replay(
                    rows, p, layer, group, expand_bf16(k[:,group]),
                    expand_bf16(q[:,6*group:6*(group+1)]), panel["primary_offsets"], {})
                for row in rows[first:]:
                    row["nominal_context"] = p["nominal_context"]
                contexts.append(dict(prompt=p["id"], layer=layer, group=group,
                                     nominal_context=p["nominal_context"], **x))
                print(p["id"], layer, group, flush=True)
    return rows, contexts


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("captures","manifest","output"):
        ap.add_argument(k,type=Path)
    args=ap.parse_args()
    panel=json.loads(args.manifest.read_bytes())
    rows,contexts=greedy_rows(args,panel)
    grouped=defaultdict(list)
    for r in rows:
        for layer, group, context in ((r["layer"],r["group"],r["nominal_context"]),
                                       ("all","all",r["nominal_context"]),
                                       ("all","all","all")):
            key = "/".join(map(str,(r["workload"],context,layer,group,r["order"],r["width"])))
            grouped[key].append(r)
    result=dict(
        rows=rows,
        summary={k: temporal.group_summary(s) for k,s in grouped.items()},
        metadata=dict(
            numpy=np.__version__,contexts=contexts,
            first_selected_offset_is_cold=True, actual_greedy_capture=True,
            historical_refresh_policy="All fixed-lag and prior-bank results condition on explicitly priced historical exact profiles. No archived packed harvest masks were supplied on this capture.",
            sha256=dict(source=digest(Path(__file__)),manifest=digest(args.manifest),
                        temporal=digest(HERE/"replay_temporal.py"),
                        bounds=digest(HERE/"temporal_bound.py"))),
    )
    with args.output.open("wb") as f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as out:
            out.write(json.dumps(result,sort_keys=True,separators=(",", ":"),allow_nan=False).encode())


if __name__ == "__main__":
    main()
