#!/usr/bin/env python3
"""Export the layer fixture as post-Walsh binary32 groups for the A4 pack replay."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from replay_hadamard_signs import dyadic_signs, walsh


WIDTH = 128


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("output_dir", type=Path)
    mask = parser.add_mutually_exclusive_group()
    mask.add_argument("--signs", choices=("dyadic", "plain"), default="dyadic")
    mask.add_argument("--policy-report", type=Path, help="use each projection's deployed signs")
    parser.add_argument("--splits", nargs="+", help="split names (default: all except cal)")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    policies = None if args.policy_report is None else json.loads(args.policy_report.read_text())["projections"]

    report = {"group_width": WIDTH, "dtype": "<f4", "signs": "policy" if policies else args.signs,
              "projections": []}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        splits = fixture["splits"]
        known = set(splits.tolist())
        chosen = args.splits if args.splits else sorted(known - {"cal"})
        if not chosen or not set(chosen) <= known:
            raise ValueError(f"unknown or empty split selection for {sorted(known)}")
        selected = np.isin(splits, chosen)
        report["splits"] = chosen
        for index, name in enumerate(fixture["projection_names"]):
            rows = fixture[f"p{index}_x"]
            if (rows.ndim != 2 or rows.dtype != np.float32 or len(rows) != len(splits)
                    or rows.shape[1] % WIDTH or not np.isfinite(rows).all()):
                raise ValueError(f"invalid activation rows for {name}")
            signs = np.ones(WIDTH, dtype=np.int64)
            policy = None
            if policies is not None:
                projection = policies[str(name)]
                policy = projection["policies"][projection["deployed"]]
                signs = np.asarray(policy["signs"])
                if signs.shape != (WIDTH,) or not np.isin(signs, [-1, 1]).all():
                    raise ValueError(f"invalid policy signs for {name}")
            elif args.signs == "dyadic":
                calibration = rows[splits == "cal"].reshape(-1, WIDTH)
                if not calibration.size:
                    raise ValueError("the fixture has no sign calibration rows")
                temperature = np.sqrt(2 * np.log(2 * calibration.size))
                signs = dyadic_signs(calibration, temperature)
            groups = rows[selected].reshape(-1, WIDTH)
            rotated = np.ascontiguousarray(walsh(groups * signs) / np.sqrt(WIDTH), dtype="<f4")
            if not np.isfinite(rotated).all():
                raise ValueError(f"rotation overflow for {name}")
            filename = f"p{index}.bin"
            rotated.tofile(args.output_dir / filename)
            item = {
                "name": str(name), "file": filename, "rows": int(selected.sum()),
                "groups_per_row": rows.shape[1] // WIDTH, "groups": len(rotated),
                "sha256": hashlib.sha256(rotated).hexdigest(), "mask": signs.tolist(),
            }
            if policy is not None:
                item["alpha"] = policy["alpha"]
            report["projections"].append(item)
    (args.output_dir / "groups.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
