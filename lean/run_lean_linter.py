"""Run from lean/ after the proof builds. See ../docs/lean-linter.md."""

from collections import Counter
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time


REVISION = "2d62a7ce028ebdcae3e3d1ae470bcf0951b7f05c"  # keithadler/lean-linter v0.8.0
MODULES = """
    WalshSigns KVReads FixedGridQuantization GradientSelection GaugeFloors
    ProbeLimits CalibrationInformation SharedAxes DecisionCertificates
    WalshSigns.Scan.Product WalshSigns.Research.RectangularTrades
    WalshSigns.Research.PaleyExtension WalshSigns.Research.CirculantLayer
    WalshSigns.Research.BlockRanges WalshSigns.Research.CoreDistance
    WalshSigns.Research.FlatTemplates WalshSigns.PaleyWords WalshSigns.PaleyParity
    KVReads.Li KVReads.RefineKV.Switching KVReads.Research.ScoreFeatures
    KVReads.SharedMarks.ChargedFixedBF16 KVReads.Halfspace.TransferBounds
    WalshSigns.Research.Circulant WalshSigns.Research.PaleySplit
""".split()
# Keep the order of allChecks in the pinned LeanLinter.lean for summary validation.
CHECKS = ("mislabel namespace doc-mislabel duplicate duplicate-sym "
          "duplicate-instance vacuous").split()


def lint_modules(groups):
    if not groups:
        return MODULES
    # A partial CI run only built the entry points for its selected groups.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    from lean_ci import owner

    return [module for module in MODULES if owner(module) in groups]


def validate(result, modules=MODULES):
    # An import exception and a successful run with findings both exit 1.
    header, *stats = result.stderr.splitlines() or [""]
    roots = [module.split(".")[0] for module in modules]
    prefix = r"lean-linter 0\.8\.0: ([1-9][0-9]*) declarations under "
    match = re.fullmatch(prefix + re.escape("[" + ", ".join(roots) + "]"), header)
    if not match or len(stats) != len(CHECKS):
        raise ValueError("missing or incomplete lean-linter summary")
    rows = [json.loads(line) for line in result.stdout.splitlines()]
    counts = Counter()
    for row in rows:
        if not (isinstance(row, dict) and row.get("check") in CHECKS
                and all(isinstance(row.get(k), str) and row[k]
                        for k in ("module", "declaration", "message"))
                and row["module"].split(".")[0] in roots
                and type(row.get("line")) is int and row["line"] > 0):
            raise ValueError("invalid lean-linter finding")
        counts[row["check"]] += 1
    for check, line in zip(CHECKS, stats):
        if not re.fullmatch(rf"{check}: {counts[check]} \([0-9]+ ms\)", line):
            raise ValueError(f"missing or inconsistent summary for {check}")
    if result.returncode != int(bool(rows)):
        raise ValueError(f"unexpected lean-linter exit {result.returncode}")
    return match[1], counts


def main():
    modules = lint_modules(os.environ.get("LEAN_CI_GROUPS", "").split())
    if not modules:
        raise ValueError("No linter entry points in the selected groups")
    with tempfile.TemporaryDirectory() as directory:
        tool = Path(directory)
        subprocess.run(["git", "init", "-q"], cwd=tool, check=True)
        subprocess.run(["git", "fetch", "-q", "--no-tags", "--depth=1",
                        "https://github.com/keithadler/lean-linter.git", REVISION],
                       cwd=tool, check=True)
        subprocess.run(["git", "checkout", "-q", "--detach", REVISION], cwd=tool, check=True)
        shutil.copyfile("lean-toolchain", tool / "lean-toolchain")
        subprocess.run(["lake", "build", "lean-linter"], cwd=tool, check=True)
        # This library uses only Lean and has a separate project configuration.
        if "DecisionCertificates" in modules:
            subprocess.run(["lake", "-f", "decision-certificates.toml", "--no-cache",
                            "--wfail", "build", "DecisionCertificates"], check=True)
        start = time.monotonic()
        # Keep Lake progress messages out of the linter's strict stderr protocol.
        result = subprocess.run(["lake", "-q", "env", tool / ".lake/build/bin/lean-linter",
                                 "--json", "--checks", ",".join(CHECKS), *modules],
                                text=True, capture_output=True)
        elapsed = time.monotonic() - start

    for line in result.stderr.splitlines():
        print("lean-linter |", line)
    declarations, counts = validate(result, modules)
    print(result.stdout, end="")
    details = ", ".join(f"{name} {counts[name]}" for name in CHECKS)
    report = (f"Lean linter advisory ({len(modules)}/{len(MODULES)} entry points) found **{sum(counts.values())}** items in "
              f"{declarations} declarations ({elapsed:.2f} s). {details}. "
              "See the step log for locations and messages.")
    print(report)
    if "GITHUB_STEP_SUMMARY" in os.environ:
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary:
            print(report, file=summary)


if __name__ == "__main__":
    main()
