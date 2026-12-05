"""Capture the expanded ReKV panel at layers 0 and 27."""
import argparse
from pathlib import Path

import capture_deeper


PREPARED_SHA256 = "7f5c0e972939ecbd9180f6c63c875f451bd093b7c1634c56303a6a91c9109d00"


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--tokens", type=Path)
    args, _ = parser.parse_known_args()
    if args.tokens is not None:
        capture_deeper.LAYER0_RECEIPT = args.tokens / "prepared.json"
    capture_deeper.LAYER0_SHA256 = PREPARED_SHA256
    capture_deeper.LAYERS = (0, 27)
    capture_deeper.main()


if __name__ == "__main__":
    main()
