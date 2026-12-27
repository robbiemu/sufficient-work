"""Read-only checks for the local follow-up. Python 3.11 with assertions."""
import argparse
from functools import cache
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote

X = Path(__file__).resolve().parents[1]
ROOT = X.parents[1]
INDEX = X / "SHA256SUMS"
# Some old manifests used the original local names before correction.
OLD_NAMES = {
    ("probes/rank-policy/initial-manifest.txt", "README.md"): "first.md",
    ("axes/column-price/first.sha256", "README.md"): "first.md",
    ("axes/dependence/initial-manifest.txt", "README.md"): "first.md",
    ("axes/layer-partner/weighted/initial-manifest.txt", "partner.md"): "original-partner.md",
}
LOCAL = {"axes/column-price/first.sha256", "affine/inputs.sha256", "cover/early.sha256"}
LINE = re.compile(r"([0-9a-f]{64})  (.+)")
LINK = re.compile(r"\[([^\]\n]*)\]\(([^)\n ]+)\)")


def require(ok, reason):
    if not ok:
        raise ValueError(str(reason))


@cache
def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def files():
    result = set()
    for path in X.rglob("*"):
        require(not path.is_symlink(), path)
        if not path.is_dir():
            require(path.is_file(), path)
            result.add(path)
    return result


def verify_sum(manifest):
    if manifest.is_relative_to(X):
        rel = manifest.relative_to(X).as_posix()
    else:
        rel = manifest.relative_to(ROOT).as_posix()
    local = rel in LOCAL or manifest.name=="SHA256SUMS" or manifest.name.endswith("-manifest.txt")
    base = manifest.parent if local else ROOT
    if rel=="artifacts/tc-decision-sprint/SHA256SUMS":
        base = ROOT
    seen = set()
    for line in manifest.read_text().splitlines():
        match = LINE.fullmatch(line)
        require(match, f"invalid digest line in {rel}")
        expected, name = match.groups()
        name = OLD_NAMES.get((rel,name), name)
        require(not Path(name).is_absolute(), (rel,name))
        path = base/name
        require(not path.is_symlink(), path)
        path = path.resolve(strict=True)
        require(path.is_relative_to(ROOT) and path.is_file(), path)
        require(path not in seen, (rel,name))
        require(digest(path)==expected, f"digest mismatch in {rel} for {name}")
        seen.add(path)
    require(seen, rel)
    return seen


def integrity():
    entries = files()
    pinned = verify_sum(INDEX)
    require(pinned == entries-{INDEX}, "inventory differs from root SHA256SUMS")
    n = len(pinned)
    pins, manifests, links = 0, 0, 0
    for path in sorted(pinned):
        if (path.name=="SHA256SUMS" or path.suffix==".sha256"
                or path.name.endswith("-manifest.txt")):
            pins += len(verify_sum(path))
            manifests += 1
        if path.suffix==".md":
            for label, target in LINK.findall(path.read_text()):
                # Ignore bracketed LaTeX factors followed by parenthesized expressions.
                if "\\" in label and target in ("0", "q-1", "1-kz/2"):
                    continue
                if target.startswith(("https://", "http://", "mailto:", "#", "doi:")):
                    continue
                name = unquote(target.split("#",1)[0])
                dest = (path.parent/name).resolve()
                require(dest.is_relative_to(ROOT) and dest.exists(), (path, target))
                links += 1
    print("inventory", n, "files", sum(p.stat().st_size for p in pinned), "bytes")
    print("nested manifests",manifests,"entries",pins,"local link targets",links)
    for archive in sorted(verify_sum(X/"checks/base.sha256")):
        print(archive.parent.name, "base entries", len(verify_sum(archive)))
    print("root index SHA-256", digest(INDEX), flush=True)


def check(script, transcript=None, *, numpy=False):
    env = os.environ.copy()
    for key in ("PYTHONPATH","PYTHONHOME","PYTHONOPTIMIZE"):
        if key!="PYTHONPATH" or not numpy:
            env.pop(key,None)
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1")
    env.update(PYTHONDONTWRITEBYTECODE="1",HF_HUB_OFFLINE="1",TRANSFORMERS_OFFLINE="1")
    cmd = [sys.executable, "-B", *([] if numpy else ["-S"]), str(X/script)]
    data = subprocess.check_output(cmd, cwd=ROOT, env=env)
    if transcript is None:
        print(data.decode().strip())
    else:
        require(data == (X/transcript).read_bytes(), f"transcript mismatch for {script}")
    print("ok",script,flush=True)


T = (
    "probes/known-order", "probes/known-coverage", "probes/rank-policy", "reviews/rank-policy",
    "reviews/known-order", "reviews/known-lower", "reviews/known-coverage",
    "reviews/probes", "reviews/selection-cost", "reviews/conditional-model",
    "reviews/direction-cost", "reviews/front-page", "reviews/closure-scope",
)
C = (
    "interfaces/thresholds", "reviews/gap-count", "reviews/value-bit",
    "reviews/cell-price", "reviews/cell-menu", "reviews/vector", "reviews/lookup",
    "../tc-overnight/c4/independent",
)
MATH = (
    "weighted-global", "two-wise", "independent-width", "dependence-gap",
    "threewise-source", "padding-gap", "padding-family", "padded-triples",
    "pair-width", "weak-pair", "mode-width",
)
OP4 = (
    "reviews/shared-manuscript", "reviews/op4-guide", "reviews/bit",
    "reviews/independence", "reviews/cover", "reviews/signed-minor",
    "fixed-menu", "reviews/fixed-menu", "address-bit", "reviews/address-bit",
    "reviews/dependence-article",
    *(f"{folder}/{name}" for name in MATH for folder in ("axes","reviews")),
)
SUITES = {"T":T, "C":C, "OP4":OP4}


def replay(keys):
    check("worker/ledger.py")
    check("worker/inventory.py")
    check("../../scripts/check_tc_sprint.py")
    for key in keys:
        if key=="T":
            check("reports/measurements.py", "reports/measurements.txt")
            check("probes/known-lower/check.py")
            check("reviews/measurements/costs.py","reviews/measurements/costs.txt")
            check("reviews/measurements/recount.py","reviews/measurements/recount.txt")
            check("reviews/old-replay/check_affine.py")
        if key=="C":
            check("../tc-overnight/c4/replay_any_books.py","../tc-overnight/c4/replay_any_books.txt")
        for folder in SUITES[key]:
            check(folder+"/check.py", folder+"/check.txt")


def main():
    require(__debug__ and sys.version_info>=(3,11), "use Python 3.11+ with assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--index-only", action="store_true", help="check files and links only")
    ap.add_argument("--section", choices=tuple(SUITES), help="run just one replay suite")
    ap.add_argument("--numpy", action="store_true", help="also check the NumPy 2.3.5 lattice and early sprint replays")
    args = ap.parse_args()
    require(not (args.index_only and (args.section or args.numpy)), "choose one replay option")
    require(not args.numpy or args.section in ("OP4", None), "the lattice replay belongs to OP4")
    integrity()
    if not args.index_only:
        replay((args.section,) if args.section else SUITES)
        if args.numpy:
            check("reviews/full-menu/check.py", "reviews/full-menu/check.txt", numpy=True)
            if args.section is None:
                check("../../scripts/check_tc_extensions.py", numpy=True)
    print("Verification passed.")


if __name__=="__main__":
    main()
