"""Select rows from pinned public splits without inspecting any model outcomes."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
PLAN = Path(__file__).resolve().parents[1] / "plans"
DIGEST = {
    "dev": "2b19bde1ed8ca6b482fb283abc90e8e0d9d228947029c0b91795d64b28b3bc3f",
    "test": "74a41822ce7d3def56e1682f958469c04642a5336a5ce912fa375fdb90fb25d7",
    "validation": "66cdf0b090ccb657d18d13cd81e31fdc55c3467da9642ffb178653268a97c8ef",
}
GROUPS = [
    "abstract_algebra astronomy college_computer_science college_mathematics "
    "college_physics electrical_engineering machine_learning high_school_statistics",
    "business_ethics high_school_european_history high_school_world_history jurisprudence "
    "philosophy professional_law sociology world_religions",
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(source, split):
    path = source / f"mmlu-{split}.parquet"
    if sha(path) != DIGEST[split]:
        raise ValueError(split)
    by = defaultdict(list)
    for row in pq.read_table(path, use_threads=False).to_pylist():
        task = row["subject"]
        assert 0 <= row["answer"] < 4 and len(row["choices"]) == 4
        row.update(index=len(by[task]), split=split)
        by[task].append(row)
    return by


def build(source):
    draws = json.loads((PLAN / "draws.json").read_text())
    assert sha(PLAN / "training.md") == draws["training_plan_sha256"]
    dev, test, val = [rows(source, split) for split in DIGEST]
    tasks = [s for g in ("development", "audit", "final") for s in draws[g]]
    assert len(tasks) == len(set(tasks)) == 57 and set(tasks) == set(dev) == set(test) == set(val)
    panels = {}
    for s in tasks:
        ids = sorted(range(len(test[s])), key=lambda i: (
            hashlib.sha256(f"tc-night-v1/{s}/{i}".encode("ascii")).digest(), i))[:64]
        assert len(ids) == 64 and len(dev[s]) == 5
        panels[s] = [*dev[s][:4], *(test[s][i] for i in ids)]
    pairs = [[row for task in group.split() for row in val[task][:4]] for group in GROUPS]
    assert all(len(group) == 32 for group in pairs)
    return dict(panels=panels, calibration=pairs, draw_digest=sha(PLAN / "draws.json"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("source", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    obj = build(args.source)
    with args.output.open("x") as f:
        json.dump(obj, f, sort_keys=True, separators=(",", ":"))
        f.write("\n")
    print(len(obj["panels"]), "subjects,", len(obj["calibration"]), "groups,", sha(args.output))
