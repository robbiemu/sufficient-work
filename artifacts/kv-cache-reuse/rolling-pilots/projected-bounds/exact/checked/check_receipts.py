#!/usr/bin/env python3
"""Compare the frozen and checked payloads and authenticate source pins."""

import argparse
from hashlib import sha256
import json
from pathlib import Path


SOURCE_FILES = ("physical_rows.py", "polytope.py", "row_cells.py")


def digest(data):
    return sha256(data).hexdigest()


def checked_payload(receipt, sources):
    body = json.loads(receipt.read_bytes())
    hashes = {name: digest((sources/name).read_bytes()) for name in SOURCE_FILES}
    if body.pop("sources") != hashes:
        raise ValueError(f"Wrong source provenance in {receipt}")
    return body


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path, nargs="?")
    args = parser.parse_args()
    packet = Path(__file__).resolve().parent
    original = packet.parent
    new = packet/"physical-ext-256.json"
    old_payload = checked_payload(original/new.name,original)
    new_payload = checked_payload(new,packet)
    if old_payload != new_payload:
        raise ValueError("Checked and frozen receipt payloads differ")
    if args.replay and args.replay.read_bytes() != new.read_bytes():
        raise ValueError("Fresh replay and checked receipt bytes differ")
    canonical = json.dumps(new_payload,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    print(f"Shared receipt payload SHA-256 {digest(canonical)}")
    for end in new_payload["ends"]:
        print(end["offset"],end["bought_K_B"],end["proof"]["fp32_word_sha256"])


if __name__ == "__main__":
    main()
