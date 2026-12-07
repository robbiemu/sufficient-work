"""Compare archived query-byte percentiles per KV group and per layer invocation."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

from summarize import percent, percentile, sha


ARMS = ("shared", "static", "full_coded")


def group_calls(primary, control):
    with gzip.open(primary, "rt") as stream:
        cases = json.load(stream)["cases"]
    ablation = json.loads(control.read_text())
    assert ablation["receipt_sha256"] == sha(primary)
    cold = {(row["history"], row["group"]): row for row in ablation["cold"]}
    assert len(cold) == len(ablation["cold"])

    calls = defaultdict(dict)
    for case in cases:
        warm = {(row["group"], row["offset"]): row for row in case["static"]}
        assert len(warm) == len(case["static"])
        for row in case["rows"]:
            group, offset = row["group"], row["offset"]
            assert not (row["fallback"] or row["retry"] or row["missing_snapshot"])
            if offset:
                static = warm.pop((group, offset))
                assert not static["fallback"]
                static_bytes = static["total"]
            else:
                static = cold.pop((row["history"], group))
                assert static["candidate"] == row["candidate"]
                static_bytes = static["static"]
            key = (row["workload"], row["history"], offset)
            assert group not in calls[key]
            calls[key][group] = dict(n=row["n"], shared=row["candidate"], static=static_bytes,
                                      full_coded=row["full_coded"])
        assert not warm
    assert not cold
    return calls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("static_control", type=Path)
    args = parser.parse_args()
    calls = group_calls(args.primary, args.static_control)
    print("| Workload | Read unit | Observations | Shared p95 | Static p95 | Full-coded p95 |")
    print("| --- | --- | ---: | ---: | ---: | ---: |")
    for workload, label in (("pg19", "PG-19"), ("ruler", "RULER")):
        groups, invocations = [], []
        for (source, _, _), rows in calls.items():
            if source != workload:
                continue
            assert rows.keys() == {0, 1} and rows[0]["n"] == rows[1]["n"]
            groups.extend(rows.values())
            invocations.append({field: rows[0][field] + rows[1][field] for field in ("n", *ARMS)})
        for unit, rows in (("KV group", groups), ("Layer invocation", invocations)):
            values = [float(percentile([percent(row[arm], row["n"]) for row in rows], 95)) for arm in ARMS]
            shared, static, full = (f"{value:.2f}%" for value in values)
            print(f"| {label} | {unit} | {len(rows)} | {shared} | {static} | {full} |")


if __name__ == "__main__":
    main()
