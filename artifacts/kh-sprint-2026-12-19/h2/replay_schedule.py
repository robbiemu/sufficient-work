"""Reconstruct both H2 samplers on pinned public text without loading model weights.

python -B replay_schedule.py DATA > schedule.json
DATA holds the two corpora from capture.json and the five Qwen tokenizer files.
Only the optional source replay needs PyArrow, tokenizers and Transformers.
"""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path, PurePosixPath
import platform
import random
import re
import struct
import tarfile
import tokenize

import pyarrow.parquet as pq
import pyarrow
import tokenizers
import transformers

HERE = Path(__file__).resolve().parent
CAPTURE = "f9321a49b32885bb2ffd0f3b551a7286c8d926a852e8027d6902ed70cb888da3"
# Qwen/Qwen2.5-0.5B, scripts/capture_hadamard_layers.py. Both samplers use
# the same tokenizer.json, which is already pinned in capture.json.
AUX = {
    "config.json": "479dcf0c5286339e41ad3992cd08ae88a467c4187587936248e2b7c96283484b",
    "merges.txt": "599bab54075088774b1733fde865d5bd747cbcc7a547c5bc12610e874e26f5e3",
    "tokenizer_config.json": "c91efca15ceff6e9ee9424db58a6f59cd41294e550a86cbd07e3c1fb500b34f9",
    "vocab.json": "ca10d7e9fb3ed18575dd1e277a2579c16d108e32f27439684afa0e10b1440910",
}
SEEDS = {"prose": 20261129, "code": 20261130}


def require(ok, item):
    if not ok:
        raise ValueError(item)


def hash_json(obj):
    return sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()


def articles(data):
    rows = pq.read_table(data / "wikitext-train.parquet", columns=["text"], use_threads=False)["text"].to_pylist()
    headings = [i for i in range(1, len(rows) - 1)
                if re.fullmatch(r" = [^=\n]+ = \n", rows[i]) and not rows[i-1].strip() and not rows[i+1].strip()]
    require(len(headings) == 600, "WikiText headings")
    for i, start in enumerate(headings):
        end = headings[i+1] if i+1 < len(headings) else len(rows)
        yield f"wikitext2/train/article-{i:03d}", [
            s for s in rows[start+1:end] if s.strip() and not s.lstrip().startswith("=")]


def library(data):
    keep = {}
    exclude = {"test", "tests", "idle_test", "site-packages", "__pycache__"}
    with tarfile.open(data / "Python-3.12.10.tar.xz", "r|xz") as archive:
        for member in archive:
            parts = PurePosixPath(member.name).parts
            if (member.isfile() and parts[:2] == ("Python-3.12.10", "Lib") and
                    member.name.endswith(".py") and exclude.isdisjoint(parts[2:-1])):
                raw = archive.extractfile(member).read()
                key = sha256(raw).digest()
                name = "/".join(parts[1:])
                if key not in keep or name < keep[key][0]:
                    keep[key] = name, raw
    require(len(keep) == 684, "distinct CPython sources")
    for name, raw in sorted(keep.values()):
        encoding, _ = tokenize.detect_encoding(io.BytesIO(raw).readline)
        yield f"cpython-3.12.10/{name}", [raw.decode(encoding)]


def pools(data):
    """Compare every encoded passage, including those too short to sample."""
    old = transformers.AutoTokenizer.from_pretrained(data, local_files_only=True, use_fast=True)
    new = tokenizers.Tokenizer.from_file(str(data / "tokenizer.json"))
    result = {}
    for domain, corpus in (("prose", articles), ("code", library)):
        selected = []
        for name, passages in corpus(data):
            if not passages:
                continue
            rows = old(passages, add_special_tokens=False)["input_ids"]
            current = new.encode_batch(passages, add_special_tokens=False)
            require(rows == [r.ids for r in current], name)
            total = sum(max(0, len(row) - 60) for row in rows)
            if not total:
                continue
            offset = random.Random("20261128:" + name).randrange(total)
            for row in rows:
                if offset + 61 <= len(row):
                    selected.append((domain, name, tuple(row[offset:offset+61])))
                    break
                offset -= max(0, len(row) - 60)
        selected.sort()
        random.Random(SEEDS[domain]).shuffle(selected)
        result[domain] = selected
    return result


def replay(data):
    capture = (HERE / "capture.json").read_bytes()
    require(sha256(capture).hexdigest() == CAPTURE, "capture")
    meta = json.loads(capture)
    for name, digest in (AUX | meta["data"]).items():
        require(sha256((data / name).read_bytes()).hexdigest() == digest, name)
    by_domain = pools(data)
    require({k: len(v) for k, v in by_domain.items()} == meta["pools"], "pool sizes")
    # Old split followed by two select_fresh calls and the expanded remainder.
    def both(start, stop):
        return [r for rows in by_domain.values() for r in rows[start:stop]]

    groups = {"cal": both(0, 24), "validation": both(24, 120), "test": both(120, 216)}
    used = {r[2] for group in groups.values() for r in group}
    for key in ("fixed", "additional", "expanded"):
        group = []
        for rows in by_domain.values():
            count = 0
            for row in rows[216:]:
                if row[2] in used:
                    continue
                used.add(row[2])
                group.append(row)
                count += 1
                if count == 96 and key != "expanded":
                    break
        groups[key] = group
    require(sum(map(len, groups.values())) == 1262 and len(used) == 1261, "old schedule")
    # Current capture gives calibration priority and deduplicates on 60 tokens.
    kept, omitted, parents = {}, [], []
    windows = sha256()
    for split, group in (("cal", both(0, 24)), ("test", both(24, None))):
        for domain, name, window in group:
            if window[:60] in kept:
                retained, old_window = kept[window[:60]]
                require(old_window == window and split == "test", "omission")
                omitted.append([name, retained])
                continue
            kept[window[:60]] = name, window
            raw = struct.pack("<61q", *window)
            windows.update(raw)
            parents.append([split, domain, name, sha256(raw[:480]).hexdigest()])
    require(parents == meta["parents"] and windows.hexdigest() == meta["windows_sha256"], "capture order")
    require(len(omitted) == 1, "one repeated window")
    return {
        "capture": CAPTURE, "windows_sha256": windows.hexdigest(), "omitted_and_kept": omitted[0],
        "ids_sha256": {k: hash_json([name for _, name, _ in rows]) for k, rows in groups.items()},
        "content_sha256": {k: hash_json([[r[1] for r in rows], [r[0] for r in rows], [r[2] for r in rows]])
                           for k, rows in groups.items()},
        "versions": {"python": platform.python_version(), "pyarrow": pyarrow.__version__,
                     "tokenizers": tokenizers.__version__, "transformers": transformers.__version__},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    print(json.dumps(replay(parser.parse_args().data), indent=2, sort_keys=True))
