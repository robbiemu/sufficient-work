"""Select Lean verification groups relative to a successful main run."""

import json
import os
from pathlib import Path
import re
import subprocess

from check_manuscript_coverage import IMPORT, ROOT, reachable, tracked_sources


GROUPS = {"signs", "kv", "li", "grid", "cost", "tc", "cover", "decision"}
# DecisionCertificates is built by the advisory linter. WalshCover and the
# standalone cost packages have no entry points in that linter.
LINT_GROUPS = GROUPS - {"cover", "cost"}
WORKFLOW = ".github/workflows/lean.yml"
GLOBAL = {
    WORKFLOW, "scripts/lean_ci.py", "scripts/test_lean_ci.py",
    "scripts/check_manuscript_coverage.py", ".gitattributes", ".gitmodules",
}
# Assign directories as well as imported modules. The audits also enumerate
# files, and run_scan_audit.py generates imports for WalshSigns.Research.
ROOTS = {
    "signs": "WalshSigns Verify CheckAxioms CheckScanAxioms CheckCappedEnergyAxioms "
             "CheckCirculantAxioms CheckPaleyAxioms CheckPaleyBranchingAxioms CheckPaleyParityAxioms",
    "kv": "KVReads",
    "grid": "FixedGridQuantization GradientSelection GaugeFloors CheckFixedGridQuantizationAxioms "
            "CheckGradientSelectionAxioms CheckGaugeFloorsAxioms ReplayTC",
    "tc": "ProbeLimits CalibrationInformation SharedAxes CheckProbeLimitsAxioms "
          "CheckCalibrationInformationAxioms CheckSharedAxesAxioms CheckTCStatements",
    "cover": "WalshCover CheckWalshCoverAxioms CheckWalshCoverStatements",
    "decision": "DecisionCertificates DecisionReplay CheckDecisionCertificatesAxioms",
}
OWNER = {root: group for group, roots in ROOTS.items() for root in roots.split()}

# Non-import inputs used by the command lines and their Python replays.
EXTRA = {
    "cover": ("artifacts/walsh-engineering-note/proof/",),
    "signs": ("lean/run_scan_audit.py", "lean/SCAN-SHA256SUMS"),
    "kv": ("artifacts/qualia-sprint-2026-12/k1b3/", "artifacts/qualia-sprint-2026-12/rekv/"),
    "grid": ("lean/replay_tc_reference.py", "scripts/exact_tc_c4_coupled.py",
             "scripts/exact_tc_gradient_observations.py", "scripts/exact_gf_correlated_rounding.py"),
    "cost": ("artifacts/pr22-cost/", "artifacts/tc-overnight/shared/",
             "artifacts/tc-followup/calibration/", "artifacts/tc-overnight/checks/night_guard.py"),
    "tc": ("artifacts/tc-followup/normal-bits/", "artifacts/tc-followup/reviews/known-order/",
           "artifacts/tc-followup/probes/known-order/", "artifacts/tc-overnight/t/theory/"),
}
# The scan manifest also controls generated imports and therefore reruns signs.
MANIFESTS = {f"lean/{name}-SHA256SUMS" for name in
             ("HALFSPACE", "LI", "CHARGED-BF16", "TC-MANUSCRIPTS", "WALSH-COVER")}


def owner(module):
    if module.startswith("KVReads.Li.") or module in {"KVReads.Li", "KVReads.VerifyLi", "KVReads.VerifyLiAxioms"}:
        return "li"
    return OWNER.get(module.split(".")[0])


def check_imports(source, modules):
    # The coverage walker only follows canonical single-line imports. Look
    # for other import tokens, even after a comment or a module declaration.
    depth = 0
    for line in source.split("\n"):
        for token in re.findall(r"/-|-/|--|\bimport\b", line):
            if token == "/-":
                depth += 1
            elif token == "-/" and depth:
                depth -= 1
            elif not depth and token == "--":
                break
            elif not depth and token == "import":
                match = IMPORT.fullmatch(line)
                if not match or (match[1] not in modules and
                                 match[1].split(".")[0] not in {"Init", "Lean", "Mathlib"}):
                    raise ValueError("unsupported import")
    if depth:
        raise ValueError("ambiguous comments")


def proof_inputs():
    """Follow local imports from every group, including its audits and replays."""
    files = tracked_sources()
    modules = {".".join(p.relative_to(ROOT / "lean").with_suffix("").parts): p
               for p in files if p.is_relative_to(ROOT / "lean") and p.suffix == ".lean"}
    roots = {group: set() for group in GROUPS}
    for module, path in modules.items():
        group = owner(module)
        if path.is_symlink():
            raise ValueError("indirect Lean source")
        if group:
            roots[group].add(path)
        elif module != "ManuscriptAudit":
            raise ValueError("unmapped Lean module")
        check_imports(path.read_text(), modules)
    return {group: {p.relative_to(ROOT).as_posix() for p in reachable(paths, files, modules)}
            for group, paths in roots.items()}


def select(changed, inputs):
    """Changes include both sides of moves. Git compares blob IDs and modes."""
    selected = set()
    for path in changed:
        if path in GLOBAL:
            return GROUPS
        groups = {g for g, paths in inputs.items() if path in paths}
        groups.update(g for g, prefixes in EXTRA.items() if path.startswith(prefixes))
        if groups:
            selected.update(groups)
        elif path.endswith(".lean"):
            # Deleted sources and unknown external packages have no live graph.
            return GROUPS
        elif path.startswith("lean/"):
            if path.endswith(".md") or path in MANIFESTS:
                continue
            group = owner(path[5:].replace("/", "."))
            if path.endswith(".py") and group:
                selected.add(group)
            else:
                # Includes shared configuration, toolchains and unknown inputs.
                return GROUPS
    return selected


def baseline(history, repo):
    for run in history["workflow_runs"]:
        if run["event"] not in ("push", "schedule") or run["head_branch"] != "main":
            continue
        if (run["path"] != WORKFLOW or run["head_repository"]["full_name"] != repo
                or run["status"] != "completed" or run["conclusion"] != "success"
                or not re.fullmatch("[0-9a-f]{40}", run["head_sha"])):
            break
        return run["head_sha"]
    raise ValueError("no successful main baseline")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def plan(event, history, repo, base):
    if event not in ("pull_request", "push"):
        return GROUPS, "forced full verification"
    try:
        ref = baseline(json.loads(history.read_text()), repo)
        if not re.fullmatch("[0-9a-f]{40}", base):
            raise ValueError("missing base")
        # Compare against the tested merge tree on PRs. Never take a PR head
        # or a newer, unrelated main commit as proof of an earlier result.
        git("merge-base", "--is-ancestor", ref, base)
        git("merge-base", "--is-ancestor", base, "HEAD")
        diff = git("diff", "--no-renames", "--name-only", "-z", ref, "HEAD", "--")
        changed = set(diff.decode().split("\0")) - {""}
        return select(changed, proof_inputs()), f"compared with verified main {ref}"
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError, SystemExit):
        return GROUPS, "no usable verified baseline or dependency graph"


def job_outputs(selected):
    """Route required groups and run one linter over all selected entry points."""
    outputs = {g: "run" if g in selected else "skip" for g in GROUPS - {"decision"}}
    # DecisionCertificates builds inside the advisory linter, on whichever
    # runner hosts it. There are no files to transfer for that group alone.
    other = selected - {"tc", "decision"}
    outputs["proofs"] = "run" if other or selected == {"decision"} else "skip"
    lint = "none"
    if "tc" in selected:
        lint = "combined" if other & LINT_GROUPS else "tc"
    elif selected & LINT_GROUPS:
        lint = "proofs"
    return dict(outputs, lint=lint, groups=" ".join(sorted(selected)))


def main():
    selected, reason = plan(os.environ["GITHUB_EVENT_NAME"],
                            Path(os.environ["RUNNER_TEMP"]) / "lean-history.json",
                            os.environ["GITHUB_REPOSITORY"], os.environ.get("LEAN_BASE", ""))
    required = GROUPS - {"decision"}
    with open(os.environ["GITHUB_OUTPUT"], "a") as out:
        for key, value in sorted(job_outputs(selected).items()):
            print(f"{key}={value}", file=out)
    # An advisory step can time out even on a green run. Never count its
    # DecisionCertificates build as a successful proof verification.
    report = (f"### Lean verification ({reason})\n\n"
              f"- **Run**  {', '.join(sorted(required & selected)) or 'none'}\n"
              f"- **Reuse**  {', '.join(sorted(required - selected)) or 'none'}\n"
              f"- **Advisory lint scope**  {', '.join(sorted(LINT_GROUPS & selected)) or 'none'}\n")
    print(report)
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as out:
        out.write(report)


if __name__ == "__main__":
    main()
