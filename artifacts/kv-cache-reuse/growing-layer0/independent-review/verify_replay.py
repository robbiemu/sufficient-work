"""Compare a pinned replay receipt with its full reference or a reference subset."""

import argparse
import gzip
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("reproduced", type=Path)
    args = parser.parse_args()
    expected = json.loads(gzip.decompress(args.reference.read_bytes()))
    actual_bytes = args.reproduced.read_bytes()
    actual = json.loads(gzip.decompress(actual_bytes))
    assert actual["results"]
    expected["results"] = {name: expected["results"][name] for name in actual["results"]}
    expected_bytes = (json.dumps(expected, sort_keys=True, separators=(",", ":")) + "\n").encode()
    assert actual == expected
    assert actual_bytes == gzip.compress(expected_bytes, mtime=0)
    print("Receipt and boundary fixtures match byte for byte", sorted(actual["results"]))


if __name__ == "__main__":
    main()

