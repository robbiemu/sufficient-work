"""Reprice phase traffic and size the simultaneously provisioned serialized fields."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path


def aligned(byte_count):
    return 128 * ((byte_count + 127) // 128)


def warm_capacity(bill, pages, candidates):
    selected_fields = aligned(240 * candidates)
    priority_scratch = aligned(8 * candidates) + aligned((pages + 7) // 8)
    rank_and_mass_scratch = aligned(8 * pages) + aligned(48 * pages)
    paired_fields = ("streaming_accumulators", "spool_directory", "histogram",
                     "tile_priority", "exponents")
    return (bill["spool_write"] + selected_fields + priority_scratch + rank_and_mass_scratch
            + sum(bill[name] // 2 for name in paired_fields))


def summarize(directory, static):
    phases = {}
    peaks = {}
    for receipt in sorted(directory.glob("*.json")):
        if receipt.name == "run.json":
            continue
        regional = json.loads(receipt.read_bytes())
        baseline_record = (static / receipt.with_suffix(".json.gz").name).read_bytes()
        assert hashlib.sha256(baseline_record).hexdigest() == regional["source"]["published_receipt_sha256"]
        baseline = json.loads(gzip.decompress(baseline_record))
        for row, base in zip(regional["rows"], baseline["rows"], strict=True):
            assert all(row[key] == base[key] for key in ("group", "offset", "phase", "sealed"))
            bill = row["paid"]["bill"]
            group = row["group"]
            phase = phases.setdefault(f"group_{group}_{row['phase']}", Counter())
            phase.update(bill)
            phase["calls"] += 1
            phase["charged_total"] += row["paid"]["bytes"]
            assert sum(bill.values()) == row["paid"]["bytes"]
            static_arm = base["arms"]["static"]
            pages = row["sealed"] // 128
            synopsis = 9088 * pages + 256 if group == 1 else 0
            rank = aligned(2 * pages) if group == 1 else 0
            if group == 1 and row["phase"] == "warm":
                assert not row["paid"]["fallback"]
                capacity = warm_capacity(bill, pages, row["paid"]["candidates"])
            else:
                capacity = static_arm["scratch_bytes"]
                if group == 1:
                    capacity += aligned(48 * pages) + aligned(8 * pages)
            sizes = {
                "serialized_scratch_capacity": capacity,
                "persistent_synopsis": synopsis,
                "persistent_rank": rank,
                "persistent_total": static_arm["persistent_bytes"] + synopsis + rank,
            }
            for label, size in sizes.items():
                name = f"group_{group}_{label}"
                if name not in peaks or size > peaks[name]["bytes"]:
                    peaks[name] = {"bytes": size, "history": regional["id"], "offset": row["offset"]}
    return {"phase_bill": phases, "peaks": peaks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "source_static", "transfer", "transfer_static", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = {
        "source": summarize(args.source, args.source_static),
        "transfer": summarize(args.transfer, args.transfer_static),
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
