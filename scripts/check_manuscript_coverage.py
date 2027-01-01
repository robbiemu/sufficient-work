"""Check the links and local imports in lean/Manuscripts.md without invoking Lean."""

import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess


ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "lean/Manuscripts.md"
IMPORT = re.compile(r"^(?:(?:public|private|meta|all) +)*import (?:all )?([\w.]+)", re.M)


def tracked_sources(include_untracked=False):
    options = ["--cached", "--others", "--exclude-standard"] if include_untracked else []
    names = subprocess.check_output(
        ["git", "ls-files", "-z", *options, "--", "*.lean", "*.tex"], cwd=ROOT
    ).decode().split("\0")
    return {ROOT / name for name in names if name}


def reachable(linked, files, modules):
    """Follow project imports from explicit proof and replay entry points."""
    project = set(modules.values())
    seen = set()
    todo = list(linked)
    while todo:
        path = todo.pop()
        if path in seen:
            continue
        if path not in files or not path.is_file():
            raise SystemExit(f"Missing or untracked source: {path}")
        seen.add(path)
        if path in project:
            todo.extend(modules[m] for m in IMPORT.findall(path.read_text()) if m in modules)
    return seen


def manifest_paths(roots, extras, files, modules, subdir="KVReads"):
    """Return a verifier's complete local import closure and its declared non-Lean inputs."""
    checked = reachable({ROOT / "lean" / subdir / name for name in roots}, files, modules)
    expected = {str(p.relative_to(ROOT)) for p in checked} | set(extras) | {
        "lean/lake-manifest.json", "lean/lakefile.toml", "lean/lean-toolchain",
    }
    return expected, len(checked)


def verify_manifest(name, paths):
    expected, source_count = paths
    rows = (ROOT / "lean" / f"{name}-SHA256SUMS").read_text().splitlines()
    entries = [line.split("  ", 1) for line in rows]
    listed = [path for _, path in entries]
    if len(listed) != len(set(listed)):
        raise SystemExit(f"Duplicate {name} manifest entry")
    if set(listed) != expected:
        raise SystemExit(f"{name} manifest paths differ: {sorted(set(listed) ^ expected)}")
    for digest, path in entries:
        if sha256((ROOT / path).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"{name} manifest mismatch: {path}")
    print(f"Verified {len(rows)} {name} inputs including {source_count} local Lean files.")


def halfspace_paths(files, modules):
    return manifest_paths(
        ("VerifyHalfspaceAxioms.lean", "Halfspace/Geometry/Replay.lean",
         "Halfspace/Sampling/Replay.lean", "Halfspace/Replay.lean"),
        ("drafts/certified-attention-from-integer-halfspace-sums-v2.tex",
         "drafts/certified-attention-from-integer-halfspace-sums-v2.pdf",
         "lean/KVReads/Halfspace/reference.py"),
        files, modules,
    )


def li_paths(files, modules):
    return manifest_paths(
        ("VerifyLiAxioms.lean", "Li/Index/Replay.lean", "Li/Marks/Replay.lean",
         "Li/Cost/Oracle/Replay.lean", "Li/Accuracy/Replay.lean", "Li/Replay.lean"),
        ("drafts/certified-candidate-generation-for-li.tex",
         "drafts/certified-candidate-generation-for-li.pdf",
         "lean/KVReads/Li.md", "lean/KVReads/Li/reference.py"),
        files, modules,
    )


def scan_paths(files, modules):
    return manifest_paths(
        ("CheckScanAxioms.lean", "CheckCappedEnergyAxioms.lean"),
        ("drafts/shared-signs-from-a-table-or-circuit-v2.tex",
         "drafts/shared-signs-from-a-table-or-circuit-v2.pdf",
         "lean/WalshSigns/Scan/README.md", "lean/WalshSigns/Scan/Replay/reference.py"),
        files, modules, subdir="",
    )


def walsh_cover_paths(files, modules):
    guide = "drafts/walsh-circuit-covers-guide.md"
    figures = re.findall(r"!\[.*?\]\((walsh-circuit-covers-figures/[^)]+\.png)\)",
                         (ROOT / guide).read_text())
    return manifest_paths(
        ("CheckWalshCoverAxioms.lean", "CheckWalshCoverStatements.lean"),
        ["lean/walsh-cover.toml", "lean/WalshCover/README.md",
         "drafts/walsh-circuit-covers.tex", "drafts/walsh-circuit-covers.pdf",
         guide, "drafts/walsh-circuit-covers-guide.pdf",
         "artifacts/walsh-cover/check_examples.py", "artifacts/walsh-cover/render_guide.py",
         "artifacts/walsh-cover/README.md"] + [f"drafts/{name}" for name in figures],
        files, modules, subdir="",
    )


def tc_manuscript_paths(files, modules):
    papers = (
        "sharp-probe-limits-for-gradient-selection",
        "information-cost-of-tiled-calibration",
        "when-two-products-share-a-quantized-factor",
    )
    packages = ("ProbeLimits", "CalibrationInformation", "SharedAxes")
    supplements = ["README.md", "replay.sh", "selection/fresh.patch", "selection/check.py",
                   "selection/README.md", "direction/README.md", "direction/direction_coverage.py",
                   "direction/direction_coverage.txt"] + [
        f"{name}/{file}" for name in ("calibration", "designs", "pilot", "one-mask")
        for file in ("README.md", "check.py", "check.txt")
    ]
    return manifest_paths(
        [f"Check{package}Axioms.lean" for package in packages]
        + ["CheckTCStatements.lean", "ProbeLimits/Replay.lean"],
        [f"drafts/{paper}.{ext}" for paper in papers for ext in ("tex", "pdf")]
        + [f"lean/{package}/README.md" for package in packages]
        + [f"artifacts/pr22-review/{name}" for name in supplements]
        + ["artifacts/pr22-cost/SHA256SUMS",
           "artifacts/tc-followup/reviews/fresh/inputs.sha256",
           "artifacts/tc-followup/reviews/depth-lines/inputs.sha256"]
        + ["lean/tc-manuscripts.toml", "lean/ProbeLimits/replay.py",
           "lean/CalibrationInformation/reference.py", "docs/tc-manuscripts.md",
           "docs/tc-criteria.md", "artifacts/tc-decision-sprint/SHA256SUMS",
           "artifacts/tc-overnight/SHA256SUMS", "artifacts/tc-followup/SHA256SUMS",
           "artifacts/tc-followup/reviews/known-order/check.py",
           "artifacts/tc-followup/normal-bits/construction.py",
           "artifacts/tc-overnight/t/theory/pilot_kendall.py",
           "artifacts/tc-overnight/t/theory/uniform32.txt"],
        files, modules, subdir="",
    )


def inventory(include_untracked=False):
    files = tracked_sources(include_untracked)
    links = re.findall(r"\]\(([^)]+[.](?:tex|lean))\)", INDEX.read_text())
    linked = {(INDEX.parent / name).resolve() for name in links}
    modules = {
        ".".join(path.relative_to(ROOT / "lean").with_suffix("").parts): path
        for path in files
        if path.is_relative_to(ROOT / "lean") and path.suffix == ".lean"
    }

    project = set(modules.values())
    # Linking the package umbrella accounts for its own source. Require each
    # imported proof to have a route from a written entry independently.
    umbrella = ROOT / "lean/KVReads.lean"
    seen = reachable(linked - {umbrella}, files, modules)
    if umbrella in linked and umbrella in files:
        seen.add(umbrella)
    if files - seen:
        missing = "\n".join(str(p.relative_to(ROOT)) for p in sorted(files - seen))
        raise SystemExit(f"Unlisted TeX or unreachable Lean sources:\n{missing}")

    papers = {p for p in files if p.suffix == ".tex"}
    print(f"Linked {len(papers)} TeX sources. Reached {len(project)} project and "
          f"{len(files - papers - project)} external Lean files.")
    for path in sorted(papers):
        if not path.with_suffix(".pdf").is_file():
            print("No adjacent PDF:", path.relative_to(ROOT))
    verify_manifest("HALFSPACE", halfspace_paths(files, modules))
    verify_manifest("LI", li_paths(files, modules))
    verify_manifest("SCAN", scan_paths(files, modules))
    verify_manifest("TC-MANUSCRIPTS", tc_manuscript_paths(files, modules))
    verify_manifest("WALSH-COVER", walsh_cover_paths(files, modules))


def charged_manifest():
    # Preserve the old index byte for byte. Never redirect a proof or skip a hash.
    manifest = ROOT / "lean/CHARGED-BF16-SHA256SUMS"
    rows = manifest.read_text().splitlines()
    for row in rows:
        digest, path = row.split("  ", 1)
        if path == "lean/README.md":
            path = "lean/README-43ba6a4.md"
        if sha256((ROOT / path).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Charged manifest mismatch: {path}")
    print(f"Verified {len(rows)} charged-manifest entries using the archived index.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-untracked", action="store_true",
                        help="also check new non-ignored sources before staging a draft")
    inventory(parser.parse_args().include_untracked)
    charged_manifest()
