"""Compare the reference replay with its archived receipt."""

import argparse
import hashlib
import json
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="JSON produced by fixture.py")
    args = parser.parse_args()

    archived = json.loads(Path(__file__).with_name("receipt.json").read_text())
    source = Path(__file__).with_name("fixture.py")
    if hashlib.sha256(source.read_bytes()).hexdigest() != archived["source_sha256"]:
        raise SystemExit("The fixture source hash differs from the archived receipt")

    replay = json.loads(args.output.read_text())
    if not isinstance(replay, dict) or not isinstance(replay.get("queries"), list):
        raise SystemExit("The replay must contain a query list")
    if len(replay["queries"]) != len(archived["queries"]):
        raise SystemExit("The replay query count differs from the archived receipt")

    field = "dense_observer_RMS"
    differences = 0
    for query, archived_query in zip(replay["queries"], archived["queries"]):
        expected = archived_query[field]
        observed = query.get(field) if isinstance(query, dict) else None
        prefix = archived_query["n"]
        if not isinstance(observed, list) or len(observed) != len(expected):
            raise SystemExit(f"Invalid dense observer values for prefix {prefix}")
        for head, (actual, reference) in enumerate(zip(observed, expected)):
            adjacent = (math.nextafter(reference, -math.inf), math.nextafter(reference, math.inf))
            if not isinstance(actual, float) or actual not in (reference, *adjacent):
                raise SystemExit(f"Dense observer mismatch at prefix {prefix}, head {head}")
            differences += actual != reference
        query[field] = expected

    if json.dumps(replay, sort_keys=True) != json.dumps(archived, sort_keys=True):
        raise SystemExit("Replay fields outside dense observer RMS differ from the archived receipt")
    print(f"Reference replay matches with {differences} one-ULP dense observer differences")


if __name__ == "__main__":
    main()
