"""Diagnose transfer tails while holding region and value choices fixed."""

import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def nearest95(values):
    return sorted(values)[(95 * len(values) + 99) // 100 - 1]


def summarize(directory):
    panels = defaultdict(list)
    digests = {}
    for receipt in sorted(directory.glob("*.json")):
        if receipt.name == "run.json":
            continue
        raw = receipt.read_bytes()
        digests[receipt.name] = hashlib.sha256(raw).hexdigest()
        history = json.loads(raw)
        cell = f"{history['workload']}/{history['context']}"
        for row in history["rows"]:
            if row["group"] != 1 or row["phase"] != "warm":
                continue
            paid = row["paid"]
            assert not paid["fallback"]
            bill = paid["bill"]
            total = paid["bytes"] - row["static_bytes"]
            exact = bill["key_read"] - row["static_key_bytes"]
            value = bill["value_read"] - row["static_v_bytes"]
            synopsis = bill["synopsis_read"]
            other = total - exact - value - synopsis
            panels[cell].append((1024 * row["rows"], total, value, synopsis, other))

    result = {}
    for cell, rows in sorted(panels.items()):
        modes = defaultdict(list)
        for raw, total, value, synopsis, other in rows:
            modes["measured"].append(Fraction(total, raw))
            modes["no_extra_selected_v"].append(Fraction(total - max(value, 0), raw))
            modes["no_extra_other_traffic"].append(Fraction(total - max(other, 0), raw))
            modes["both_waived"].append(Fraction(total - max(value, 0) - max(other, 0), raw))
            modes["free_synopsis_read"].append(Fraction(total - synopsis, raw))
        result[cell] = {name: float(100 * nearest95(deltas)) for name, deltas in modes.items()}
    return {"receipt_sha256": digests, "warm_paired_p95_pp": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = summarize(args.receipts)
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
