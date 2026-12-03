#!/usr/bin/env python3
"""Select one remaining T3b case and run the sealed isolated checkpoint worker."""

import argparse
from hashlib import sha256
from pathlib import Path
import sys


SEALED_SHA256 = "51995cb5474e7842e4f01f500d49e08647b0ad8f7b58d16e4ab3216e7c156303"
REMAINING_CASES = {(37, 64), (83, 5), (83, 64)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=int)
    parser.add_argument("--k", required=True, type=int)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--cpu-reference", action="store_true")
    args = parser.parse_args()
    if (args.seed, args.k) not in REMAINING_CASES:
        parser.error("choose one of seed/k 37/64, 83/5 or 83/64")

    sealed_path = Path(__file__).with_name("run_isolated_case.py")
    source = sealed_path.read_bytes()
    if sha256(source).hexdigest() != SEALED_SHA256:
        raise ValueError("isolated checkpoint worker has a different source digest")
    worker = {"__name__": "t3b_isolated_worker", "__file__": str(sealed_path)}
    exec(compile(source, str(sealed_path), "exec"), worker)
    worker["SEED"] = args.seed
    worker["K"] = args.k
    sys.argv = [str(sealed_path), "--digits", str(args.digits), "--output-dir", str(args.output_dir)]
    if args.cpu_reference:
        sys.argv.append("--cpu-reference")
    worker["main"]()


if __name__ == "__main__":
    main()
