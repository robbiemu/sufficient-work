"""Build a local reading copy or a complete overlay in a new ZIP."""
import argparse
from hashlib import sha256
from pathlib import Path
import zipfile

import verify as v

OLD = v.ROOT/"artifacts/tc-overnight"
EXTRA = (
    "README.md","CONTRIBUTING.md","AGENTS.md",
    "artifacts/tc-overnight/SHA256SUMS",
    "artifacts/tc-overnight/shared/fused/stack.json",
    "artifacts/tc-overnight/c4/independent/check.py",
    "artifacts/tc-overnight/c4/independent/check.txt",
    *("artifacts/tc-overnight/shared/"+n+".py" for n in
      "frontier measurement price_tree budget joint_menu wire fusion stack_point".split()),
)


def reading_copy(paths):
    # Leave large result tables out. Retain the two optimized curves, their
    # receipts and the public bank menu for the compact query and solver.
    wanted = {p for p in paths if (p.suffix in (".md",".py",".lean",".toml",".sha256",".txt")
              or p.name in ("lean-toolchain","SHA256SUMS") or v.X/"frontier" in p.parents)}
    wanted.discard(v.INDEX)
    wanted.update(v.ROOT/p for p in EXTRA)
    for audit in ("pr-opening","front-page"):
        wanted.update(v.verify_sum(v.X/"reviews"/audit/"inputs.sha256"))
    wanted.add(v.X/"calibration/curves/solve-009.json.gz")
    # Include the reviewed manuscript's base-commit references. Do not glob
    # previously untracked input files from elsewhere in the worktree.
    for line in (OLD/"SHA256SUMS").read_text().splitlines():
        m = v.LINE.fullmatch(line)
        v.require(m,"old index syntax")
        h,name = m.groups()
        if name.endswith(".md"):
            p = OLD/name
            v.require(p.resolve().is_relative_to(OLD) and v.digest(p)==h,p)
            wanted.add(p)
    for p in paths:
        if p.name=="inputs.sha256":
            for q in v.verify_sum(p):
                if q.parent==v.ROOT/"records" and q.suffix==".md":
                    wanted.add(q)
    return wanted


def build(target,paths,small):
    v.require(target.suffix==".zip" and not target.resolve().is_relative_to(v.X),target)
    chosen = reading_copy(paths) if small else paths
    files = {p.relative_to(v.ROOT).as_posix():p for p in chosen}
    expected = {}
    with zipfile.ZipFile(target, "x") as z:
        def add(name,data):
            entry = zipfile.ZipInfo(name,(2026,12,26,0,0,0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            compression = zipfile.ZIP_STORED if name.endswith(".gz") else zipfile.ZIP_DEFLATED
            z.writestr(entry,data,compress_type=compression,compresslevel=6)
            expected[name] = sha256(data).hexdigest()

        for name,path in sorted(files.items()):
            v.require(path.is_file() and not path.is_symlink(),path)
            v.require(path.resolve().is_relative_to(v.ROOT) and ".." not in Path(name).parts,path)
            add(name,path.read_bytes())
            v.require(expected[name]==v.digest(path),name)
        if small:
            start = (v.X/"checks/start.md").read_text()
            add("START.md",start.replace("](../","](artifacts/tc-followup/").encode())
            add("REVIEW.sha256","".join(h+"  "+n+"\n" for n,h in sorted(expected.items())).encode())
    with zipfile.ZipFile(target) as z:
        v.require(z.namelist()==list(expected),"ZIP inventory differs")
        for name,h in expected.items():
            v.require(sha256(z.read(name)).hexdigest()==h,name)
    print("verified ZIP",target,len(expected),"entries",target.stat().st_size,"bytes")
    print("SHA-256",v.digest(target))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path,help="a new .zip outside the follow-up directory")
    ap.add_argument("--full",action="store_true",help="complete overlay for draft 8e0069e")
    args = ap.parse_args()
    v.integrity()
    build(args.output,v.files(),not args.full)


if __name__=="__main__":
    main()
