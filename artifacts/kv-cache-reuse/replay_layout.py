"""Run the pinned layout experiments with explicit input paths."""
import argparse
import runpy
import sys
from pathlib import Path

import layout_screen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "capture_parent", "pinned_manifest", "middle_manifest", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("experiment", choices=("layout_screen", "small_prefix", "actual_caps", "pivot_paid", "middle"))
    args = parser.parse_args()
    layout_screen.WB = args.repository
    layout_screen.CAPTURE = args.capture_parent
    layout_screen.SCRATCH = args.output
    layout_screen.MANIFEST = args.pinned_manifest
    layout_screen.DONOR = args.middle_manifest
    layout_screen.FROZEN = args.repository / "artifacts/kv-bridge/stops_first_entry.json.gz"
    layout_screen.SIGNED = args.repository / "artifacts/kv-key-discovery/signed-panel.json.gz"
    sys.argv = [args.experiment]
    if args.experiment == "layout_screen":
        layout_screen.main()
    else:
        runpy.run_module(args.experiment, run_name="__main__")


if __name__ == "__main__":
    main()
