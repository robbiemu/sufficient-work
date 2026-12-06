"""Compute paired nearest-rank timing summaries from the two Spark receipts."""

import argparse
import json
import math
from pathlib import Path
from statistics import median

PAGES = [
    ("read_2", "read_1"),
    ("proxy_1", "read_1"),
    ("update_2", "update_1"),
    ("guarded_2", "guarded_1"),
    ("guarded_2_spill", "guarded_2"),
    ("pass_guard_output", "pass_guard"),
    ("handoff_spill", "handoff_base"),
    ("handoff_split", "handoff_base"),
]
SYNS = [
    ("handoff_split", "handoff_base"),
    ("handoff_split_host_wait", "handoff_split"),
]
SELECTORS = [("cheap_next", "fixed_next"), ("live_two_tail", "fixed_order")]


def stats(values):
    values = sorted(values)
    n = len(values)
    if n == 0 or not all(map(math.isfinite, values)):
        raise ValueError("timing series must be finite and nonempty")

    def at(fraction):
        return values[math.ceil(fraction * n) - 1]

    return dict(p05=round(at(.05), 6), p50=round(median(values), 6), p95=round(at(.95), 6))


def tabulate(rows, fields, pairs, clocks):
    keys = sorted({tuple(row[f] for f in fields) for row in rows})
    for key in keys:
        cases = {row["arm"]: row for row in rows if tuple(row[f] for f in fields) == key}
        results = {}
        for clock in clocks:
            arrays = {arm: row[clock] for arm, row in cases.items()}
            if len({len(a) for a in arrays.values()}) != 1:
                raise ValueError("paired timings must contain the same number of samples")
            results[clock] = dict(
                arms={arm: stats(a) for arm, a in arrays.items()},
                paired={f"{a} minus {b}": stats(x-y for x, y in zip(arrays[a], arrays[b]))
                        for a, b in pairs},
            )
        yield dict(zip(fields, key), **results)


def read(path):
    with path.open() as source:
        return [json.loads(line) for line in source]


def main():
    here = Path(__file__).resolve().parent
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--page", type=Path, default=here / "page-spark.jsonl")
    arg.add_argument("--selection", type=Path, default=here / "selector-spark.jsonl")
    args = arg.parse_args()
    page, selection = read(args.page), read(args.selection)
    paired_clocks = ("event_us", "wall_us")
    sync = [r for r in page if r.get("host_synchronized")]
    p = [r for r in page if "arm" in r and not r.get("host_synchronized")]
    s = [r for r in selection if "arm" in r]
    print(json.dumps(dict(
        page=list(tabulate(p, ("groups", "banks"), PAGES, paired_clocks)),
        synchronized_handoff=list(tabulate(sync, ("groups",), SYNS, ("wall_us",))),
        selection=list(tabulate(s, ("groups", "fixture"), SELECTORS, paired_clocks)),
    ), indent=2))


if __name__ == "__main__":
    main()
