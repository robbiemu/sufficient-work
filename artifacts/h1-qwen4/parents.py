"""Freeze fresh file and article windows without redistributing text or tokens."""

import argparse
import csv
import hashlib
import json
import tarfile
import unicodedata
from pathlib import Path

import numpy as np
import tokenizers

from fetch import FILES, digest


def fingerprint(value):
    return hashlib.sha256(value.encode()).hexdigest()


def normal(text):
    return " ".join(unicodedata.normalize("NFKC", text).casefold().split())


def documents(root):
    domains = {"news": [], "docs": [], "c": []}
    with (root / "news.csv").open(encoding="utf-8", newline="") as f:
        for i, (_, title, text) in enumerate(csv.reader(f)):
            domains["news"].append((f"ag-test/{i}", title + "\n" + text, normal(title)))
    with tarfile.open(root / "python.tar.xz", "r|xz") as archive:
        for f in archive:
            if not f.isfile():
                continue
            p = f.name.split("/")
            if len(p) == 4 and p[1:3] == ["Doc", "library"] and p[-1].endswith(".rst"):
                domain = "docs"
            elif (
                len(p) == 3
                and p[1] in {"Modules", "Objects", "Python"}
                and p[-1].endswith(".c")
                and "test" not in p[-1].lower()
            ):
                domain = "c"
            else:
                continue
            text = archive.extractfile(f).read().decode("utf-8", errors="replace")
            domains[domain].append((f.name, text, None))
    return domains


def prepare(root, out):
    files = {key: digest(root / key) for key in FILES}
    if any(f != FILES[k][1] for k, f in files.items()):
        raise ValueError("source does not match pinned digest")
    tok = tokenizers.Tokenizer.from_file(str(root / "tokenizer.json"))
    seen, titles, spans = set(), set(), set()
    domains, rejected = {}, {}
    for domain, docs in documents(root).items():
        rows, skip = [], {"short": 0, "duplicate": 0, "span": 0}
        for name, text, title in sorted(docs, key=lambda r: fingerprint("h1-qwen4-order-v1/" + r[0])):
            key = fingerprint(normal(text))
            if key in seen or title in titles:
                skip["duplicate"] += 1
                continue
            ids = tok.encode(text, add_special_tokens=False).ids
            if len(ids) < 64:
                skip["short"] += 1
                continue
            start = int(fingerprint("h1-qwen4-window-v1/" + name), 16) % (len(ids) - 59)
            window = np.asarray(ids[start : start + 60], dtype="<i8")
            chunks = {window[i : i + 16].tobytes() for i in range(45)}
            if chunks & spans:
                skip["span"] += 1
                continue
            seen.add(key)
            spans.update(chunks)
            if title is not None:
                titles.add(title)
            rec = dict(
                parent=name,
                domain=domain,
                offset=start,
                tokens=len(ids),
                normalized=key,
                title_hash=fingerprint(title) if title is not None else None,
                input_sha256=hashlib.sha256(window.tobytes()).hexdigest(),
            )
            rows.append((rec, window))
            if len(rows) == 160:
                break
        print(domain, "sources", len(docs), "chosen", len(rows), "skipped before cutoff", skip)
        if len(rows) != 160:
            raise ValueError(f"insufficient parents: {domain}")
        domains[domain], rejected[domain] = rows, skip
    records, inputs = [], []
    for split, indices in (("cal", slice(16)), ("test", slice(16, 160))):
        for rows in domains.values():
            for record, window in rows[indices]:
                records.append(dict(record, split=split))
                inputs.append(window)
    out.mkdir(exist_ok=True)
    path = out / "inputs.npy"
    np.save(path, np.stack(inputs), allow_pickle=False)
    data = dict(
        inputs_sha256=digest(path),
        tokenizers=tokenizers.__version__,
        sources=files,
        rejected=rejected,
        parents=records,
    )
    (out / "parents.json").write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")
    print(len(records), data["inputs_sha256"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    prepare(args.root, args.out)
