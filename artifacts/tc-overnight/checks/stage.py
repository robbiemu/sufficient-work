"""Check or reconstruct only the 64 archived worker scripts and input descriptors.

No network access, model loading or worker launch. Destination must not exist.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PINS = {
    "worker.json": "83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514",
    "worker-close.json": "aa1d585afe3e124e4f9cbabe73fa55a350e65797e771e4c92a2059f3a48ca562",
}


def sources():
    files = {}
    for name, pin in PINS.items():
        raw = (ROOT/"checks"/name).read_bytes()
        if sha256(raw).hexdigest() != pin:
            raise ValueError("metadata revision changed")
        for filename, meta in json.loads(raw)["scripts"].items():
            if filename in files or Path(filename).name != filename:
                raise ValueError("invalid staging entry")
            choices = [ROOT/part/filename for part in ("checks", "plans", "shared", "t")]
            matches = [p for p in choices if p.is_file() and not p.is_symlink()
                       and p.stat().st_size == meta["bytes"]
                       and sha256(p.read_bytes()).hexdigest() == meta["sha256"]]
            if len(matches) != 1:
                raise ValueError("ambiguous or missing "+filename)
            files[filename] = matches[0]
    if len(files) != 64:
        raise ValueError("incomplete script list")
    return files


def stage(dest):
    files = sources()
    if dest is not None:
        dest.mkdir(mode=0o700)
        for sub in ("data", "receipt", "scripts"):
            (dest/sub).mkdir(mode=0o700)
        for name, path in files.items():
            p = dest/"scripts"/name
            with p.open("xb") as f:
                f.write(path.read_bytes())
            if p.read_bytes() != path.read_bytes():
                raise ValueError("copy mismatch")
    print("worker files", len(files), "checked" if dest is None else "copied and checked")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--destination", type=Path)
    stage(ap.parse_args().destination)
