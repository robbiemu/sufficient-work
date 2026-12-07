"""Verify regenerated layer-zero outputs, ledgers, and source hashes against the archive."""
import argparse
import json
from pathlib import Path
import sys


RECEIPTS = {
    "greedy-joint.json": "greedy-v2/joint-results.json",
    "seventh-joint.json": "seventh-v2/joint-results.json",
    "middle-joint.json": "middle-v2/joint-results.json",
    "joint-summary.json": "joint-summary.json",
}


def require_equal(expected, actual, location):
    if type(expected) is not type(actual):
        raise ValueError(f"{location}: expected {type(expected).__name__}, got {type(actual).__name__}")
    if isinstance(expected, dict):
        if expected.keys() != actual.keys():
            missing = sorted(expected.keys() - actual.keys())
            extra = sorted(actual.keys() - expected.keys())
            raise ValueError(f"{location}: missing fields {missing!r}, extra fields {extra!r}")
        for name, value in expected.items():
            require_equal(value, actual[name], f"{location}.{name}")
    elif isinstance(expected, list):
        if len(expected) != len(actual):
            raise ValueError(f"{location}: expected {len(expected)} entries, got {len(actual)}")
        for index, (left, right) in enumerate(zip(expected, actual)):
            require_equal(left, right, f"{location}[{index}]")
    elif expected != actual:
        raise ValueError(f"{location}: expected {expected!r}, got {actual!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archived", type=Path)
    parser.add_argument("replayed", type=Path)
    args = parser.parse_args()
    try:
        for expected, actual in RECEIPTS.items():
            archived = json.loads((args.archived / expected).read_bytes())
            replayed = json.loads((args.replayed / actual).read_bytes())
            require_equal(archived, replayed, expected)
            print(f"{expected} matches every archived field")
    except (OSError, ValueError) as error:
        sys.exit(str(error))


if __name__ == "__main__":
    main()
