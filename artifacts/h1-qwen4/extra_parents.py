"""Freeze a second test-only split disjoint from all 480 pilot windows."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np
import tokenizers

from fetch import FILES, digest
from parents import documents, fingerprint, normal

KEY = "h1-qwen4-external-v1"
PILOT = "3e9ec07ba3773999faa0b466cc2324d23fa33f9c3e2fb0af7c06c8ab49e7561f"
PINS = {k: FILES[k][1] for k in ("news.csv", "python.tar.xz", "tokenizer.json")}
# https://www.kernel.org/pub/software/scm/git/git-2.49.0.tar.xz
PINS["git.tar.xz"] = "618190cf590b7e9f6c11f91f23b1d267cd98c3ab33b850416d8758f8b5a85628"


def chunks(window):
    return {window[i : i + 16].tobytes() for i in range(45)}


def order(row):
    return fingerprint(f"{KEY}/order/{row[0]}")


def git_sources(root):
    exclude = {
        "t",
        "vendor",
        "contrib",
        "compat",
        "third_party",
        "third-party",
        "xdiff",
        "sha1dc",
        "block-sha1",
        "sha256",
        "ewah",
        "ppc",
    }
    tiers = [[], [], []]
    with tarfile.open(root / "git.tar.xz", "r|xz") as archive:
        for f in archive:
            if not f.isfile() or not f.name.endswith(".c"):
                continue
            dirs = f.name.split("/")[1:-1]
            if exclude.intersection(dirs):
                continue
            tier = 0 if not dirs else 1 if dirs[0] == "builtin" else 2
            text = archive.extractfile(f).read().decode("utf-8", errors="replace")
            tiers[tier].append((f.name, text, None))
    for rows in tiers:
        yield from sorted(rows, key=order)


def documentation(root, library):
    yield from sorted(library, key=order)
    # If the pilot exhausted too many library files, use one further CPython docs tier.
    rows = []
    with tarfile.open(root / "python.tar.xz", "r|xz") as archive:
        for f in archive:
            if not f.isfile() or not f.name.endswith(".rst"):
                continue
            p = f.name.split("/")
            if len(p) == 4 and p[1] == "Doc" and p[2] in {"reference", "howto", "tutorial"}:
                text = archive.extractfile(f).read().decode("utf-8", errors="replace")
                rows.append((f.name, text, None))
    yield from sorted(rows, key=order)


def prepare(root, data, out):
    if data.resolve() == out.resolve():
        raise ValueError("use a separate output directory")
    for name, expected in PINS.items():
        if digest(root / name) != expected:
            raise ValueError(f"source does not match pinned digest: {name}")
    if digest(data / "parents.json") != PILOT:
        raise ValueError("expected the original pilot manifest")
    pilot = json.loads((data / "parents.json").read_text())
    if digest(data / "inputs.npy") != pilot["inputs_sha256"]:
        raise ValueError("expected the original pilot inputs")
    original = np.load(data / "inputs.npy", allow_pickle=False)
    names = {r["parent"] for r in pilot["parents"]}
    seen = {r["normalized"] for r in pilot["parents"]}
    titles = {r["title_hash"] for r in pilot["parents"] if r["title_hash"] is not None}
    spans = {chunk for window in original for chunk in chunks(window)}

    tok = tokenizers.Tokenizer.from_file(str(root / "tokenizer.json"))
    sources = documents(root)
    domains = {
        "news": sorted(sources["news"], key=order),
        "docs": documentation(root, sources["docs"]),
        "c": git_sources(root),
    }
    records, inputs, rejected = [], [], {}
    for domain, candidates in domains.items():
        first = len(records)
        skip = rejected[domain] = dict(duplicate=0, short=0, span=0)
        for name, text, title in candidates:
            key = fingerprint(normal(text))
            title_hash = fingerprint(title) if title is not None else None
            if name in names or key in seen or title_hash in titles:
                skip["duplicate"] += 1
                continue
            ids = tok.encode(text, add_special_tokens=False).ids
            if len(ids) < 64:
                skip["short"] += 1
                continue
            start = int(fingerprint(f"{KEY}/window/{name}"), 16) % (len(ids) - 59)
            window = np.asarray(ids[start : start + 60], dtype="<i8")
            parts = chunks(window)
            if parts & spans:
                skip["span"] += 1
                continue
            names.add(name)
            seen.add(key)
            spans.update(parts)
            if title_hash is not None:
                titles.add(title_hash)
            records.append(
                dict(
                    index=len(inputs),
                    parent=name,
                    domain=domain,
                    split="test",
                    offset=start,
                    tokens=len(ids),
                    normalized=key,
                    title_hash=title_hash,
                    input_sha256=hashlib.sha256(window.tobytes()).hexdigest(),
                )
            )
            inputs.append(window)
            if len(records) - first == 128:
                break
        else:
            raise ValueError(f"insufficient parents: {domain}, found {len(records) - first}")
        print(domain, "skipped before cutoff", skip)
    out.mkdir(exist_ok=True)
    path = out / "inputs.npy"
    np.save(path, np.stack(inputs), allow_pickle=False)
    manifest = dict(
        key=KEY,
        pilot_parents_sha256=PILOT,
        pilot_inputs_sha256=pilot["inputs_sha256"],
        inputs_sha256=digest(path),
        tokenizers=tokenizers.__version__,
        sources=PINS,
        rejected=rejected,
        parents=records,
    )
    (out / "parents.json").write_text(json.dumps(manifest, sort_keys=True, indent=2) + "\n")
    print(len(records), manifest["inputs_sha256"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "data", "out"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    prepare(args.root, args.data, args.out)
