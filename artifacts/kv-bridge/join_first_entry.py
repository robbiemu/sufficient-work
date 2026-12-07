#!/usr/bin/env python3
"""Join independently recomputed grid-entry stops to existing call identities."""

import argparse
import hashlib
import json
from pathlib import Path


def identity(row):
    return tuple(row[k] for k in ("prompt", "layer", "group", "position"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base", "entries", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    receipt = json.loads(args.base.read_bytes())
    raw_entries = args.entries.read_bytes()
    direct = json.loads(raw_entries)
    entries = {tuple(row[:4]): row[4:] for row in direct["first_entry"]}
    assert len(entries) == len(direct["first_entry"]) == direct["group_calls"]
    assert set(entries) == {identity(row) for row in receipt["rows"]}
    for row in receipt["rows"]:
        levels, sampled_rows, maximum_error = entries[identity(row)]
        assert len(levels) == 6 and all(0 <= level < 161 for level in levels)
        row["methods"]["first_entry"] = dict(levels=levels, sampled_rows=sampled_rows,
                                             fallback=False, max_error_over_rms=maximum_error,
                                             light_allowed=True)
    receipt.setdefault("grid_indices", {})["first_entry"] = list(range(161))
    receipt["first_entry_source_sha256"] = hashlib.sha256(raw_entries).hexdigest()
    receipt["first_entry_source"] = str(args.entries)
    receipt["first_entry_base_sha256"] = hashlib.sha256(args.base.read_bytes()).hexdigest()
    args.output.write_text(json.dumps(receipt, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
