"""The published fixed-axis projection reader on the same native source words."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "projection"))
from projection import SOURCE_ROW, bf_units, bill, ports_for, query, seal
from observer import audit


def run(capture, layer):
    manifest = json.loads((capture / "manifest.json").read_text())
    archive = capture / f"layer-{layer:02}.npz"
    assert sha256(archive.read_bytes()).hexdigest() == manifest["captures"][archive.name]["file_sha256"]
    with np.load(archive, allow_pickle=False) as z:
        keys, values = z["key_words"].copy(), z["value_words"].copy()
        queries, positions = z["query_words"].copy(), z["query_positions"].copy()
    calls = []
    for queries_at_position, position in zip(queries, positions, strict=True):
        count = int(position) + 1
        rows = np.empty(count, dtype=SOURCE_ROW)
        rows["key"], rows["value"] = keys[:count], values[:count]
        files, objects, writer = seal(rows, "adaptive", spacing=64, axis=0)
        shared = ports_for(files)
        heads = []
        for supplied in queries_at_position:
            q = tuple(bf_units(int(w)) for w in supplied)
            ports = ports_for(files)
            words, details = query(ports, q, "adaptive")
            heads.append({"reader": details, "bill": bill(ports, objects),
                          "original_RMS_observer": audit(rows, q, words)})
            for name, port in ports.items():
                shared[name].lines.update(port.lines)
        calls.append({"query_position": int(position), "cache_rows": count,
                      "source_sha256": sha256(rows.tobytes()).hexdigest(),
                      "heads": heads, "two_head_shared": bill(shared, objects),
                      "single_seal_writer": writer, "dense_shared_KV_B": count * 512})
    return {"layer": layer, "native_group_size": 2, "axis": 0, "spacing": 64,
            "capture_manifest_sha256": sha256((capture / "manifest.json").read_bytes()).hexdigest(),
            "design_sha256": sha256((HERE / "design.md").read_bytes()).hexdigest(),
            "calls": calls}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--layer", type=int, choices=(0, 13, 27), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.capture, args.layer), indent=2, sort_keys=True) + "\n")
