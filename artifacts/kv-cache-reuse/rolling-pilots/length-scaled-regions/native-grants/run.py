"""Run the native-grant experiments with reviewed row-zero accounting."""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


REPLAYS = (
    "adaptive",
    "old_rank",
    "paired_probe",
    "scaled_pick",
    "scaled_pick_compare",
    "slack",
    "spotcheck",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, help="evidence checkout root")
    parser.add_argument("command", choices=(*REPLAYS, "fixture", "check-origin"))
    parser.add_argument("arguments", nargs=argparse.REMAINDER,
                        help="replay arguments after the checkout root")
    args = parser.parse_args()
    if not __debug__:
        parser.error("the replays require assertion-enabled Python")
    if args.command in {"fixture", "check-origin"} and args.arguments:
        parser.error(f"{args.command} takes no replay arguments")

    repo = args.repo.resolve()
    packet = Path(__file__).resolve().parent
    python = [sys.executable, "-B"]

    with TemporaryDirectory(prefix="native-grants-") as scratch:
        repaired = Path(scratch) / "sources"
        subprocess.run([*python, packet / "repair_origin_accounting.py", packet, repaired],
                       check=True)
        if args.command == "check-origin":
            script = packet.parent / "review" / "grants" / "repair_recheck.py"
            arguments = [repo, packet, repaired]
        elif args.command == "fixture":
            script = repaired / "fixture.py"
            arguments = []
        else:
            script = repaired / f"{args.command}.py"
            arguments = [repo, *args.arguments]
        return subprocess.run([*python, script, *arguments], cwd=repo).returncode


if __name__ == "__main__":
    sys.exit(main())
