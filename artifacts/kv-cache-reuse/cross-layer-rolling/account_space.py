"""Bill persistent cache capacity from the independently rebuilt tile prices."""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path

LINE = 128
RAW_PAIR_BYTES = 512


def align(size):
    return ((size + LINE - 1) // LINE) * LINE


def report(prices):
    group_peak = defaultdict(int)
    stack_bytes = defaultdict(lambda: defaultdict(int))
    for case in prices["files"]:
        for key_pages, value_pages in zip(case["keys"], case["banks"], strict=True):
            for offset, position in enumerate(case["positions"]):
                visible = position + 1
                pages = (visible - 64) // LINE
                raw_tail = RAW_PAIR_BYTES * (visible - pages * LINE)
                directory = align(32 + 8 * (pages + 1))
                split_directory = align(32 + 16 * (pages + 1))
                fixed = raw_tail + directory + sum(key_pages[:pages])
                value_records = value_pages[:pages]
                original = sum(row[0] for row in value_records)
                complete = sum(min(old, prefix + refine, joined)
                               for old, prefix, refine, joined in value_records)
                split = sum(prefix + refine for _, prefix, refine, _ in value_records)
                amounts = {
                    "original_complete": fixed + directory + original,
                    "tilewise_complete": fixed + directory + complete,
                    "frozen_rolling": fixed + split_directory + split + 896 * pages,
                    "compact_rolling": fixed + split_directory + split + align(784 * pages),
                }
                for arm, capacity in amounts.items():
                    group_peak[arm] = max(group_peak[arm], capacity)
                    stack_bytes[case["case"], offset][arm] += capacity

    result = {}
    for arm, capacity in sorted(group_peak.items()):
        result[arm] = {
            "peak_group_persistent_B": capacity,
            "peak_stack_persistent_B": max(row[arm] for row in stack_bytes.values()),
            "peak_stack_extra_vs_tilewise_complete_B": max(
                row[arm] - row["tilewise_complete"] for row in stack_bytes.values()),
            "serialized_query_scratch_B": 0,
        }
    return {"stack_snapshots": len(stack_bytes), "arms": result}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("prices", type=Path)
    cli.add_argument("receipt", type=Path)
    args = cli.parse_args()
    with gzip.open(args.prices, "rt", encoding="utf-8") as source:
        result = report(json.load(source))
    args.receipt.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
