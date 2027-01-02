"""Advise when only one side of a manuscript's Lean correspondence changed."""

from io import BytesIO
import os
from pathlib import Path
import posixpath
import re
import subprocess
import tarfile
from urllib.parse import quote

from check_manuscript_coverage import IMPORT
from lean_ci import git


INDEX = "lean/Manuscripts.md"
# These checks combine several papers. Count changes to the check itself
# for each paper without treating the other papers' imports as its proof.
SHARED = {
    "lean/ReplayTC.lean": {"FixedGridQuantization", "GradientSelection", "GaugeFloors"},
    "lean/CheckTCStatements.lean": {"ProbeLimits", "CalibrationInformation", "SharedAxes"},
}


def families(sources):
    """One family per row. Earlier editions can use the same Lean development."""
    table = sources[INDEX].split("## From manuscripts to checks\n", 1)[1].split("\n## ", 1)[0]
    modules = {path[5:-5].replace("/", "."): path for path in sources if path.endswith(".lean")}
    imports = {path: {modules[m] for m in IMPORT.findall(sources[path]) if m in modules}
               for path in modules.values()}
    for row in table.splitlines():
        if not row.startswith("|"):
            continue
        links = [posixpath.normpath("lean/" + link)
                 for link in re.findall(r"\]\(([^)]+[.](?:tex|pdf|lean))\)", row)]
        papers = {path for path in links if path.endswith(".tex")}
        roots = {path for path in links if path.endswith(".lean")}
        if not papers or not roots:
            continue
        if "lean/CheckScanAxioms.lean" in roots:
            roots.add("lean/CheckCappedEnergyAxioms.lean")
        # Artifact builds can put the PDF under output/pdf with a descriptive name.
        papers.update(path for path in links if path.endswith(".pdf"))
        todo = list(roots - SHARED.keys())
        proofs = set()
        while todo:
            path = todo.pop()
            if path not in proofs:
                proofs.add(path)
                todo.extend(imports.get(path, ()))
        for check, packages in SHARED.items():
            if any(f"lean/Check{package}Axioms.lean" in roots for package in packages):
                proofs.add(check)
        yield papers, proofs


def snapshot(ref):
    # Read blobs without checking out a second worktree. The old graph still
    # identifies deleted files and entry points removed in this change.
    data = git("archive", "--format=tar", ref, "--", INDEX, "lean/*.lean")
    with tarfile.open(fileobj=BytesIO(data)) as archive:
        return {entry.name: archive.extractfile(entry).read().decode()
                for entry in archive if entry.isfile()}


def differences(changed, before, after):
    groups = list(families(after))
    for papers, proofs in families(before):
        for names, paths in groups:
            if names & papers:
                names.update(papers)
                paths.update(proofs)
                break
        else:
            groups.append((papers, proofs))

    for papers, proofs in groups:
        paper = changed & (papers | {p[:-4] + ".pdf" for p in papers if p.endswith(".tex")})
        lean = changed & proofs
        if bool(paper) == bool(lean):
            continue
        if paper:
            path = min(paper, key=lambda p: (not p.endswith(".tex"), p))
            yield path, (f"{quote(path)} changed without a related Lean edit. "
                         "Review the formal statements linked in lean/Manuscripts.md.")
        else:
            path = min(lean)
            targets = ", ".join(quote(p) for p in sorted(papers) if p.endswith(".tex"))
            yield path, (f"{quote(path)} changed without a paper edit. "
                         f"Review the claims in the corresponding manuscript family ({targets}).")


def check(base):
    if not re.fullmatch("[0-9a-f]{40}", base):
        raise ValueError("missing base")
    diff = git("diff", "--no-renames", "--name-only", "-z", base, "HEAD", "--")
    changed = set(diff.decode().split("\0"))
    if not any(p.endswith((".lean", ".pdf", ".tex")) for p in changed):
        return []
    return list(differences(changed, snapshot(base), snapshot("HEAD")))


def main():
    try:
        warnings = check(os.environ.get("LEAN_BASE", ""))
    except (OSError, ValueError, IndexError, KeyError, tarfile.TarError, subprocess.CalledProcessError):
        print("::warning::Could not compare manuscript and Lean changes. Check the manuscript index manually.")
        return
    if warnings:
        with Path(os.environ["GITHUB_STEP_SUMMARY"]).open("a") as summary:
            print("### Paper and Lean review\n\nOnly one side changed in these families. "
                  "An editorial change or proof refactor can be intentional.\n", file=summary)
            for path, message in warnings:
                print(f"::warning file={quote(path)},title=Paper and Lean review::{message}")
                print(f"- {message}", file=summary)


if __name__ == "__main__":
    main()
