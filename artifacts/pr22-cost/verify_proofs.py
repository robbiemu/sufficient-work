"""Build and replay the five calibration proofs, checking each named axiom audit."""
import os
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
COUNTS = {"loss": 55, "wide": 12, "thresholds": 4, "rectangle": 27, "menu": 18}
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(
    r"^'([^'\n]+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])$",
    re.MULTILINE,
)


def check_log(requested, output):
    """LossGate and WideDigits print their reports alongside the other checks."""
    names = []
    for name, raw in REPORT.findall(output):
        names.append(name)
        dependencies = {s.strip() for s in raw.split(",")} if raw else set()
        extra = dependencies - ALLOWED
        if extra:
            raise ValueError(f"{name} depends on unexpected axioms {sorted(extra)}")
    if names != requested:
        raise ValueError("Missing, extra or reordered axiom reports")


def verify(package):
    directory = ROOT / "lean" if package == "loss" else ROOT / package / "lean"
    requested = [line.removeprefix("#print axioms ") for line in
                 (directory / "Audit.lean").read_text().splitlines() if line.startswith("#print axioms ")]
    if len(set(requested)) != len(requested) or len(requested) != COUNTS[package]:
        raise ValueError(f"Unexpected audit list for {package}")
    command = (["bash", "verify.sh"] if package == "loss"
               else [sys.executable, "-SB", "verify.py"])
    run = subprocess.run(command, cwd=directory, env=dict(os.environ, PYTHON=sys.executable),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(run.stdout, end="", flush=True)
    run.check_returncode()
    # The other three packages validate the raw reports inside their own verifiers.
    if package in ("loss", "wide"):
        check_log(requested, run.stdout)
    print(f"{package}: checked {len(requested)} declarations and the replay.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parts = sys.argv[1:] or list(COUNTS)
    if not set(parts) <= COUNTS.keys():
        raise SystemExit("Expected one or more of " + ", ".join(COUNTS))
    for part in parts:
        verify(part)
