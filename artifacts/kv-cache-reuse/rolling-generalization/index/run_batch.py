"""Compute selected layer receipts for every already-completed raw manifest."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys

from replay_index import MODELS, ROOT, digest_file, run_archive, write

sys.path.insert(0,str(ROOT/"artifacts/kv-lazy-tree/head-specific/native-frontier"))


def run(raw, out):
    source = Path(__file__).with_name("replay_index.py")
    protocol = Path(__file__).with_name("protocol.md")
    source_sha, protocol_sha = digest_file(source), digest_file(protocol)
    for meta in sorted(raw.glob("*/*/manifest.json")):
        entry = json.loads(meta.read_bytes())
        model, workload, nominal = entry["model_key"],entry["workload"],entry["nominal_context"]
        if model not in MODELS:
            continue
        N, H, G = MODELS[model]
        assert (entry["layers"],entry["query_heads"],entry["kv_heads"]) == (N,H,G)
        for layer in (0,(N-1)//2,N-1):
            path = meta.with_name(f"layer_{layer:02d}.npz")
            target = out/model/f"{workload}-{nominal}"/f"layer_{layer:02d}.json.gz"
            if target.is_file():
                with gzip.open(target,"rt") as f:
                    prev = json.load(f)
                if (prev["source_sha256"] == source_sha
                        and prev["protocol_sha256"] == protocol_sha
                        and len(prev["rows"]) == 2
                        and all(r["input_sha256"] == entry["layer_file_sha256"][path.name]
                                and r["capture_manifest_sha256"] == digest_file(meta)
                                for r in prev["rows"])):
                    continue
            rows = run_archive(path,model,workload,nominal,layer)
            write(target,dict(source_sha256=source_sha,protocol_sha256=protocol_sha,rows=rows))


if __name__ == "__main__":
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("raw",type=Path)
    args.add_argument("output",type=Path)
    ns=args.parse_args()
    run(ns.raw,ns.output)
