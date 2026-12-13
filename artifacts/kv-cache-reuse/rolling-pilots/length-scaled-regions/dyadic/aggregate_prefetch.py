"""Recompute the one-call prefetch bill from authenticated first-prefix line masks."""
from argparse import ArgumentParser
from array import array
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

from aggregate import CASES, EVIDENCE, SIZES, nearest_rank, pretty, stream


BITS = tuple(tuple(i for i in range(8) if x & (1 << i)) for x in range(256))


def count(x):
    return x.bit_count() if hasattr(int, "bit_count") else bin(x).count("1")


def addresses(data):
    ids = array("Q", (i*8 + j for i, x in enumerate(data) for j in BITS[x]))
    assert ids.itemsize == 8
    if sys.byteorder != "little":
        ids.byteswap()
    return sha256(ids).hexdigest()


def regions(lines, width):
    # Count regions touched by a prefix or by the exact native sink.
    assert width in (4, 8)
    if width == 8:
        mask = (1 << (2*((lines.bit_length()+1)//2))) - 1
        lines = (lines | (lines >> 1)) & (mask//3)
    return count(lines | 1)


def collect_case(case, data, primary, source):
    size = 1152 if case == "nested" else 384
    main = stream(primary, f"{case}-0-{size}").splitlines()
    wire = [r for i in range(0, size, 384)
            for r in stream(source, f"{case}-source-{i}-{i+384}").splitlines()]
    records = data.splitlines()
    assert len(main) == len(wire) == len(records) == size
    rows = []
    previous = prior_lines = 0
    for ix, (a, b, c) in enumerate(zip(main, wire, records)):
        core, paired, row = map(json.loads, (a, b, c))
        for k in ("nominal", "offset", "visible", "issued", "output_sha256"):
            assert row[k] == paired[k] == core[k]
        assert row["offset"] == ix % 384
        assert row["random_bits"] == paired["eager_bits"] == core["random_bits"]
        for k in ("address_sha256", "trace_sha256"):
            assert row[k] == paired[k]
        mask = bytes.fromhex(row["first_mask"])
        assert len(mask)*32 == core["pool"]
        assert addresses(mask) == paired["address_sha256"]["code_1_lines"]
        if ix % 384 == 0:
            previous = prior_lines = 0
        demand = int.from_bytes(mask, "little")
        actual = previous | demand
        waste = count(previous & ~demand)*128
        assert previous.bit_length() <= prior_lines <= 8*len(mask)
        old_demand = count(demand & ((1 << prior_lines)-1))
        predicted = count(previous)
        minimum = 128*max(0, predicted-old_demand)
        maximum = 128*min(predicted, prior_lines-old_demand)
        uniform = Fraction(128*predicted*(prior_lines-old_demand), max(1, prior_lines))
        assert minimum <= waste <= maximum and minimum <= uniform <= maximum
        assert core["prefix_1_B"] == count(demand)*128
        assert row["predicted_B"] == count(previous)*128 and row["unused_B"] == waste
        assert row["physical_prefix_1_B"] == count(actual)*128 == core["prefix_1_B"]+waste
        assert row["joint_B"] == core["joint_B"]+waste
        total, width = core["regions"], core["pool"]//core["regions"]
        before = total-regions(demand, width) if core["issued"] else 0
        after = total-regions(actual, width) if core["issued"] else 0
        assert 0 <= after <= before
        if core["issued"]:
            sink_mask = (1 << (width//4)) - 1
            assert before == core["skipped"] - int(not (demand & sink_mask))
        rows.append(dict(predicted_B=row["predicted_B"], used_B=row["predicted_B"]-waste,
                         unused_B=waste, uniform=uniform, minimum_B=minimum, maximum_B=maximum,
                         demand_B=core["prefix_1_B"], actual_B=row["physical_prefix_1_B"],
                         joint_B=row["joint_B"], base_B=core["joint_B"], split_B=core["split_joint_B"],
                         with_eager_B=core["with_source_B"]+waste,
                         with_deferred_B=paired["deferred_joint_B"]+waste,
                         whole_before=before, whole_after=after, dense=int(not core["issued"])))
        previous, prior_lines = demand, 8*len(mask)
    for i, r in enumerate(rows):
        next_B = 0 if i % 384 == 383 else r["demand_B"]
        r["launch_B"] = r["base_B"] - r["used_B"] + next_B
        if i % 384 == 383:
            assert sum(t["joint_B"]-t["launch_B"] for t in rows[i-383:i+1]) == 0
    return rows


def stats(rows):
    total = {k: sum(r[k] for r in rows) for k in rows[0]}
    p95 = {k: nearest_rank(rows, k, 95) for k in rows[0] if k.endswith("_B")}
    def wins(k):
        return sum(r[k] < r["split_B"] for r in rows)
    uniform = total.pop("uniform")
    return dict(calls=len(rows), p95=p95, total=total,
                uniform_expected_unused_B=[uniform.numerator, uniform.denominator],
                peak_preloaded_B=max(r["predicted_B"] for r in rows),
                largest_waste_B=max(r["unused_B"] for r in rows),
                wins=wins("joint_B"), wins_before=wins("base_B"), wins_incl_eager=wins("with_eager_B"),
                wins_incl_deferred=wins("with_deferred_B"),
                wins_by_launch=wins("launch_B"),
                any_skips=sum(bool(r["whole_after"]) for r in rows),
                any_skips_before=sum(bool(r["whole_before"]) for r in rows))


def collect(root, primary, source, export=None):
    histories, hashes, windows, all_native = {}, {}, {}, []
    if export:
        export.mkdir(parents=True, exist_ok=True)
    for case in (*CASES, "nested"):
        stem = case+"-prefetch"
        body = stream(root, stem)
        hashes[case] = sha256(body).hexdigest()
        rows = collect_case(case, body, primary, source)
        histories[case] = stats(rows)
        if case == "nested":
            windows = {str(n): stats(rows[k*384:(k+1)*384]) for k, n in enumerate(SIZES)}
        else:
            all_native.extend(rows)
        if export:
            (export/(stem+".jsonl.gz")).write_bytes(gzip.compress(body, compresslevel=9, mtime=0))
    return dict(histories=histories, nested_windows=windows, six_separate=stats(all_native),
                jsonl_sha256=hashes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", nargs="?", type=Path, default=EVIDENCE/"prefetch")
    p.add_argument("--primary", type=Path, default=EVIDENCE/"walk")
    p.add_argument("--source", type=Path, default=EVIDENCE/"source")
    p.add_argument("--export", type=Path)
    args = p.parse_args()
    if args.export and args.export.exists() and any(args.export.iterdir()):
        p.error("export requires a new or empty directory")
    result = collect(args.root, args.primary, args.source, args.export)
    if args.export:
        (args.export/"summary.json").write_bytes(pretty(result))
    else:
        assert result == json.loads((EVIDENCE/"prefetch/summary.json").read_bytes())
    print("case              calls  cheaper  skipped   p95 joint   unused total")
    for case, h in result["histories"].items():
        print(f"{case:16} {h['calls']:6} {h['wins']:8} {h['any_skips']:8}"
              f" {h['p95']['joint_B']:11} {h['total']['unused_B']:14}")
