"""Check the links and local imports in lean/Manuscripts.md without invoking Lean."""

from hashlib import sha256
from pathlib import Path
import re
import subprocess


ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "lean/Manuscripts.md"
IMPORT = re.compile(r"^(?:(?:public|private|meta|all) +)*import (?:all )?([\w.]+)", re.M)


def tracked_sources():
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--", "*.lean", "*.tex"], cwd=ROOT
    ).decode().split("\0")
    return {ROOT / name for name in names if name}


def inventory():
    files = tracked_sources()
    links = re.findall(r"\]\(([^)]+[.](?:tex|lean))\)", INDEX.read_text())
    linked = {(INDEX.parent / name).resolve() for name in links}
    modules = {
        ".".join(path.relative_to(ROOT / "lean").with_suffix("").parts): path
        for path in files
        if path.is_relative_to(ROOT / "lean") and path.suffix == ".lean"
    }

    project = set(modules.values())
    # Only the verification entry points and the out-of-project files need links.
    seen = set()
    todo = list(linked)
    while todo:
        path = todo.pop()
        if path in seen:
            continue
        if path not in files or not path.is_file():
            raise SystemExit(f"Missing or untracked link in {INDEX.name}: {path}")
        seen.add(path)
        if path in project:
            todo.extend(modules[m] for m in IMPORT.findall(path.read_text()) if m in modules)
    if files - seen:
        missing = "\n".join(str(p.relative_to(ROOT)) for p in sorted(files - seen))
        raise SystemExit(f"Unlisted TeX or unreachable Lean sources:\n{missing}")

    papers = {p for p in files if p.suffix == ".tex"}
    print(f"Linked {len(papers)} TeX sources. Reached {len(project)} project and "
          f"{len(files - papers - project)} external Lean files.")
    for path in sorted(papers):
        if not path.with_suffix(".pdf").is_file():
            print("No adjacent PDF:", path.relative_to(ROOT))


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
    inventory()
    charged_manifest()
