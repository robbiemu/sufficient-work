"""Make a local, new, offline review directory from the checked manifests.

No Git, network, worker or model operations. No overwrite or overlay. This is a
subset for the overnight replay, not a complete checkout or a source of weights.
"""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil

from replay import ROOT, PROJECT, hashes

EARLIER = PROJECT/"artifacts"/"tc-decision-sprint"
PREVIOUS = "4d9ad1b4a1c926d3d7971728112e97290d99ac9654527cdeefd24ab82b748c9b"


def entries():
    manifest = EARLIER/"SHA256SUMS"
    if sha256(manifest.read_bytes()).hexdigest() != PREVIOUS:
        raise ValueError("prior evidence revision changed")
    files = {}
    for index, base in ((ROOT/"SHA256SUMS", ROOT), (manifest, PROJECT),
                        (ROOT/"checks/base-files.sha256", PROJECT),
                        (ROOT/"checks/publication.sha256", PROJECT)):
        hashes(index, base, complete=base == ROOT)
        for line in index.read_text().splitlines():
            expected, name = line.split("  ", 1)
            p = base/name
            if p.resolve() != p or not p.is_relative_to(PROJECT) or p in files:
                raise ValueError("unexpected review file "+str(p))
            files[p] = expected
    for p in (ROOT/"SHA256SUMS", manifest):
        if p in files:
            raise ValueError("manifest overlap")
        files[p] = sha256(p.read_bytes()).hexdigest()
    return files


def copy_new(folder):
    files = entries()
    folder = folder.resolve()
    if folder.is_relative_to(PROJECT):
        raise ValueError("use a new directory outside the checkout")
    folder.mkdir(mode=0o700)
    for source, expected in sorted(files.items()):
        target = folder/source.relative_to(PROJECT)
        target.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        with source.open("rb") as src, target.open("xb") as dst:
            shutil.copyfileobj(src, dst)
        with target.open("rb") as saved:
            if sha256(saved.read()).hexdigest() != expected:
                raise ValueError("copy differs "+str(target))
    print("checked review subset", len(files), "files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    copy_new(parser.parse_args().destination)
