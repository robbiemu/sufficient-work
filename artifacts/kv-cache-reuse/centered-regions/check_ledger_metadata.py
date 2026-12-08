"""Check that the post-freeze ledger correction only touches mandatory-cost diagnostics."""
import argparse
import json
from pathlib import Path

from summarize import load


def check(original, corrected):
    a, a_sha = load(original)
    b, b_sha = load(corrected)
    source = [a.pop("source_sha256"), b.pop("source_sha256")]
    corrected_groups = 0
    checked_groups = 0
    assert len(a["histories"]) == len(b["histories"])
    for before, after in zip(a["histories"], b["histories"]):
        assert len(before["calls"]) == len(after["calls"])
        for old_call, new_call in zip(before["calls"], after["calls"]):
            for mode in ("full", "staged"):
                for old, new in zip(old_call["methods"][mode]["groups"], new_call["methods"][mode]["groups"]):
                    costs = new["components"]
                    expected = sum(costs[name] for name in ("header", "ids", "exact_tail"))
                    expected += costs["keys"] if "keys" in costs else costs["coarse_keys"]
                    reported = new.pop("mandatory_key_bytes")
                    assert reported == expected
                    corrected_groups += old.pop("mandatory_key_bytes") != reported
                    checked_groups += 1
    assert a == b
    return dict(original_sha256=a_sha, corrected_sha256=b_sha, repricer_sha256=source,
                verified_groups=checked_groups, changed_diagnostics=corrected_groups)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "corrected"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.original, args.corrected), indent=2, sort_keys=True))
