"""Check paired source schedules against the original receipts and lifecycle.

Run without arguments on the deposited records, or supply raw replay roots.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json

from aggregate import BANK, CASES, CHECKPOINTS, EVIDENCE, SIZES, line, nearest_rank, pretty, stream


def verify(r, a):
    for field in ("nominal", "offset", "visible", "proposals", "issued", "output_sha256"):
        assert r[field] == a[field], field
    assert r["seed"] == 2026121117 + r["visible"] - 65216
    assert r["eager_bits"] == a["random_bits"]
    assert r["full"] + r["partial"] == r["proposals"]
    assert min(r["full"], r["partial"], r["gap_bits"]) >= 0
    assert r["mark_bits"] >= 8*r["partial"] + 64*r["full"]
    assert r["deferred_bits"] % 64 == 0 and r["deferred_bits"] <= r["eager_bits"]
    assert 0 <= r["deferred_bits"] - r["mark_bits"] - r["gap_bits"] < 64
    assert r["deferred_joint_B"] == a["joint_B"] + line(r["deferred_bits"]//8)
    assert len(r["address_sha256"]) == 6
    for key in [r["wire_sha256"], r["trace_sha256"], *r["address_sha256"].values()]:
        assert len(bytes.fromhex(key)) == 32
    return dict(**r, joint_B=a["joint_B"], eager_B=a["with_source_B"],
                source_lines_B=r["deferred_joint_B"]-a["joint_B"], split_B=a["split_joint_B"])


def describe(rows):
    keys = ("partial", "full", "proposals", "eager_bits", "gap_bits", "mark_bits", "deferred_bits",
            "joint_B", "eager_B", "deferred_joint_B", "source_lines_B", "split_B")
    return dict(calls=len(rows), less_source=sum(r["deferred_bits"] < r["eager_bits"] for r in rows),
                unchanged_bill=sum(r["deferred_joint_B"] == r["eager_B"] for r in rows),
                cheaper_than_split=sum(r["deferred_joint_B"] < r["split_B"] for r in rows),
                dense=sum(not r["issued"] for r in rows),
                p95={k: nearest_rank(rows, k, 95) for k in keys},
                total={k: sum(row[k] for row in rows) for k in keys})


def collect(source, primary, export=None):
    histories, windows, native, hashes, costs = {}, {}, [], {}, {}
    if export:
        export.mkdir(parents=True, exist_ok=True)
    for case in (*CASES, "nested"):
        nested = case == "nested"
        size = 1152 if nested else 384
        original = f"{case}-0-{size}"
        base = [json.loads(x) for x in stream(primary, original).splitlines()]
        meta = json.loads((primary/(original+".json")).read_bytes())
        assert len(base) == size
        rows = []
        for first in range(0, size, 384):
            stem = f"{case}-source-{first}-{first+384}"
            data = stream(source, stem)
            hashes[stem] = sha256(data).hexdigest()
            entries = data.splitlines()
            assert len(entries) == 384
            for i, line_bytes in enumerate(entries):
                result = json.loads(line_bytes)
                core = base[first+i]
                row = verify(result, core)
                rows.append(row)
                if i in CHECKPOINTS:
                    name = f"{case}-{row['nominal']}-{i}-source.json"
                    detail = (source/name).read_bytes()
                    record = json.loads(detail)
                    assert record["row"] == result
                    assert record["source"] == meta["source"] and record["bank"] == meta["bank"] == BANK
                    bill = record["receipt"]
                    assert bill["source"] == "external-getrandbits"
                    assert bill["random_bits"] == row["deferred_bits"]
                    for key in ("gap_bits", "mark_bits", "proposals"):
                        assert bill[key] == row[key]
                    if not nested:
                        ref = json.loads((EVIDENCE/f"{case}-{i}.json").read_bytes())["reader"]
                        assert row["address_sha256"] == ref["traffic"]["address_sha256"]
                        trace = sha256(json.dumps(ref["attempts"], sort_keys=True).encode()).hexdigest()
                        assert trace == row["trace_sha256"]
                    if export:
                        (export/name).write_bytes(detail)
            if export:
                (export/(stem+".jsonl.gz")).write_bytes(gzip.compress(data, compresslevel=9, mtime=0))
        if nested:
            windows = {str(n): describe(rows[j*384:(j+1)*384]) for j, n in enumerate(SIZES)}
        else:
            native.extend(rows)
        histories[case] = describe(rows)
        totals = histories[case]["total"]
        norms = sum(x["norm_B"] for x in base)
        a, b = meta["dyadic"]["fused_B"]+norms, meta["split"]["fused_B"]+norms
        costs[case] = dict(fused_B=a+totals["joint_B"], eager_B=a+totals["eager_B"],
                           deferred_B=a+totals["deferred_joint_B"], split_B=b+totals["split_B"])
    return dict(histories=histories, nested_windows=windows, six_separate=describe(native),
                jsonl_sha256=hashes, lifecycle=costs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("source", nargs="?", type=Path, default=EVIDENCE/"source")
    p.add_argument("--primary", type=Path, default=EVIDENCE/"walk")
    p.add_argument("--export", type=Path, help="deposit in a new or empty folder")
    args = p.parse_args()
    if args.export and args.export.exists() and any(args.export.iterdir()):
        p.error("export requires a new or empty directory")
    summary = collect(args.source, args.primary, args.export)
    if args.export:
        (args.export/"summary.json").write_bytes(pretty(summary))
    else:
        assert summary == json.loads((EVIDENCE/"source/summary.json").read_bytes()), "source replay differs"
    print("case               p95 K/V    + eager  + deferred   split K/V    fused delta incl deferred source")
    for key, h in summary["histories"].items():
        a, b = h["p95"], summary["lifecycle"][key]
        print(f"{key:16} {a['joint_B']:9} {a['eager_B']:10} {a['deferred_joint_B']:11}"
              f" {a['split_B']:11} {b['deferred_B']-b['split_B']:16}")
