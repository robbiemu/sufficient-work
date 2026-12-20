"""Test all frozen six-row and matched-search masks on unseen file types."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import tarfile
import tempfile

import numpy as np
import tokenizers

from bench import data, digest
from extra_parents import chunks, PINS
from parents import fingerprint, normal
import seeded
from tables import check, examples

HERE = Path(__file__).resolve().parent
KEY = "h1-qwen4-shift-v1"
PREVIOUS = {
    "data": "3e9ec07ba3773999faa0b466cc2324d23fa33f9c3e2fb0af7c06c8ab49e7561f",
    "extra_data": "1a1a345c0d2288d0f520ad5aaa327472cde701f7acbcb6e7555a73344a97eb78",
}
FITS = {
    "walsh": "770d1bcb41c09d999867bc84eac24e981a2ad764b5cc75d3fde78e0deb852c4f",
    "paley": "dfc27f337e6303d454d435cd8ffaf08472a7268bb579d6ce4284e3301c71d09e",
    "mixed": "d752246be78664fc69a86641869e3ef3d15aacfe88057f1f6df304940eb3c2fc",
}
DOMAINS = ("manual", "python", "headers")


def material(root):
    groups = {k: {} for k in DOMAINS}
    for file in ("git.tar.xz", "python.tar.xz"):
        with tarfile.open(root / file, "r|xz") as src:
            for member in src:
                if not member.isfile():
                    continue
                path = PurePosixPath(member.name)
                section = path.parts[1:-1]
                if file == "git.tar.xz" and section == ("Documentation",) and path.suffix == ".adoc":
                    domain = "manual"

                elif file == "python.tar.xz" and section == ("Lib", "test") and path.match("test_*.py"):
                    domain = "python"
                elif file == "python.tar.xz" and section[:1] == ("Include",) and path.suffix == ".h":
                    domain = "headers"
                else:
                    continue
                groups[domain][member.name] = src.extractfile(member).read().decode("utf8", "replace")
    return groups


def build(root):
    for k, pin in PINS.items():
        if digest(root / k) != pin:
            raise ValueError(k)
    seen, names, spans = set(), set(), set()
    for directory, pin in PREVIOUS.items():
        path = root / directory / "parents.json"
        inputs = path.with_name("inputs.npy")
        meta = json.loads(path.read_text())
        if digest(path) != pin or digest(inputs) != meta["inputs_sha256"]:
            raise ValueError(directory)
        for r, w in zip(meta["parents"], np.load(inputs, allow_pickle=False), strict=True):
            seen.add(r["normalized"])
            names.add(r["parent"])
            spans.update(chunks(w))
    tok = tokenizers.Tokenizer.from_file(str(root / "tokenizer.json"))
    records, windows, rejected = [], [], {}
    for domain, group in material(root).items():
        skip = Counter()
        count = 0
        for name in sorted(group, key=lambda s: fingerprint(f"{KEY}/order/{s}")):
            text = group[name]
            normalized = fingerprint(normal(text))
            if name in names or normalized in seen:
                skip["duplicate"] += 1
                continue
            ids = tok.encode(text, add_special_tokens=False).ids
            if len(ids) < 64:
                skip["short"] += 1
                continue
            offset = int(fingerprint(f"{KEY}/window/{name}"), 16) % (len(ids) - 59)
            w = np.asarray(ids[offset : offset + 60], dtype="<i8")
            grams = chunks(w)
            if grams & spans:
                skip["span"] += 1
                continue

            names.add(name)
            seen.add(normalized)
            spans.update(grams)
            records.append(
                dict(
                    domain=domain,
                    parent=name,
                    normalized=normalized,
                    tokens=len(ids),
                    offset=offset,
                    split="test",
                    title_hash=None,
                    input_sha256=sha256(w).hexdigest(),
                )
            )
            windows.append(w)
            count += 1
            if count == 128:
                break
        rejected[domain] = skip
        print(domain, len(group), count, skip, flush=True)
        if count != 128:
            raise ValueError("insufficient eligible files for " + domain)
    folder = root / "shift_data"
    folder.mkdir()
    inputs = folder / "inputs.npy"
    np.save(inputs, np.stack(windows), allow_pickle=False)
    manifest = dict(
        key=KEY,
        code=digest(Path(__file__)),
        plan=digest(HERE / "shift.md"),
        previous=PREVIOUS,
        fits=FITS,
        inputs_sha256=digest(inputs),
        sources=PINS,
        tokenizers=tokenizers.__version__,
        parents=records,
        rejected=rejected,
    )
    (folder / "parents.json").write_text(json.dumps(manifest, sort_keys=True, indent=2) + "\n")
    print("Frozen inputs", digest(folder / "parents.json"))


def evaluate(root):
    path = root / "shift_data/parents.json"
    info = json.loads(path.read_text())
    meta = json.loads((root / "shift/capture.json").read_text())
    if (
        info["code"] != digest(Path(__file__))
        or info["plan"] != digest(HERE / "shift.md")
        or info["inputs_sha256"] != meta["inputs_sha256"]
    ):
        raise ValueError("changed inputs or plan")
    out = root / "shift_scores"
    out.mkdir(exist_ok=True)
    cal, w, _ = data(root / "capture")
    for name, pin in FITS.items():
        a = examples(cal[0])[name]
        fit = json.loads((root / "seeded" / f"{name}-fit.json").read_text())
        if (
            fit["sources"] != seeded.sources()
            or check(a) != fit["table"]
            or digest(root / "capture/capture.json") != fit["capture"]
        ):
            raise ValueError("calibration mismatch")

        dest = out / f"{name}-scores.jsonl.gz"
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            raw = Path(tmp) / "scores.gz"
            seeded.evaluate(a, w, fit["calibration"], raw, root / "shift", pin)
            # The pinned scorer uses positional labels for its three equal blocks.
            # Relabel the blocks without changing inputs, signs or numeric fields.
            with gzip.open(raw, "rt") as f, gzip.open(dest, "xt", compresslevel=6) as g:
                for old, new, row in zip(seeded.DOMAINS, DOMAINS, f, strict=True):
                    item = json.loads(row)
                    if item["domain"] != old:
                        raise ValueError("block order")
                    item.update(domain=new, parents=digest(path))
                    g.write(json.dumps(item, allow_nan=False, separators=(",", ":")) + "\n")
        print(name, digest(dest), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("mode", choices=("build", "score"))
    args = p.parse_args()
    for name, pin in FITS.items():
        if digest(args.root / "seeded" / f"{name}-fit.json") != pin:
            p.error("requires the original frozen fits")
    (build if args.mode == "build" else evaluate)(args.root)
