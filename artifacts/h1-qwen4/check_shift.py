"""Replay the final file-type panel, including its three frozen calibration logs.

python check_shift.py ROOT shiftaudit.json

Use the pinned original windows as the exclusion set. Rebuild the additional
windows from the archives and replay every new prefix and coded product.
"""

import argparse
import gzip
import hashlib
import json
import re
import sys
import tarfile
from collections import Counter
from pathlib import Path

import check_prefix as cp
import check_banks as cb
import check_seeded as cs
import numpy as np
import tokenizers
import torch

from check_banks import D, digest, require

HERE = Path(__file__).resolve().parent
KEY = "h1-qwen4-shift-v1"
PLAN = "20d6a6f397a21f81c54b91f34748283e3d743330dace729273b5a5131ac5ab0e"
FITS = {
    "walsh": "770d1bcb41c09d999867bc84eac24e981a2ad764b5cc75d3fde78e0deb852c4f",
    "paley": "dfc27f337e6303d454d435cd8ffaf08472a7268bb579d6ce4284e3301c71d09e",
    "mixed": "d752246be78664fc69a86641869e3ef3d15aacfe88057f1f6df304940eb3c2fc",
}
PATTERNS = {
    "manual": r"git-2\.49\.0/Documentation/[^/]*\.adoc",
    "python": r"Python-3\.12\.10/Lib/test/test_[^/]*\.py",
    "headers": r"Python-3\.12\.10/Include/(?:[^/]+/)*[^/]*\.h",
}


def documents(root):
    files = {domain: {} for domain in PATTERNS}
    for name in ("git.tar.xz", "python.tar.xz"):
        with tarfile.open(root / name, "r|xz") as archive:
            for entry in archive:
                if entry.isfile():
                    for domain, pattern in PATTERNS.items():
                        if re.fullmatch(pattern, entry.name):
                            require(entry.name not in files[domain], "duplicate archive member")
                            raw = archive.extractfile(entry).read()
                            files[domain][entry.name] = raw.decode("utf-8", errors="replace")
    return files


def inputs(root, directory, manifest, count):
    path = root / directory / "inputs.npy"
    cp.check(path, manifest["inputs_sha256"])
    ids = np.load(path, allow_pickle=False)
    require(ids.shape == (count, 60) and ids.dtype == np.int64, path)
    require(len(manifest["parents"]) == count, "parent count")
    require(0 <= ids.min() and ids.max() < 248320 and not (ids == 248044).any(), "token IDs")
    return ids


def parents(root, receipts, helpers):
    shift = receipts["shift_data/parents.json"]
    extra = receipts["extra_data/parents.json"]
    previous = {k: cp.PINS[k + "/parents.json"] for k in ("data", "extra_data")}
    require(shift["previous"] == previous and shift["key"] == KEY, "prior panels or selection key")
    require(shift["plan"] == helpers["shift.md"] == PLAN and shift["fits"] == FITS, "frozen plan")
    require(shift["code"] == helpers["shift.py"], "selection code")
    require(shift["sources"] == extra["sources"], "source pins")
    require(shift["tokenizers"] == extra["tokenizers"] == tokenizers.__version__, "tokenizers")
    for source in ("git.tar.xz", "python.tar.xz", "tokenizer.json"):
        cp.check(root / source, extra["sources"][source])

    names, hashes, used = set(), set(), set()
    earlier = []
    for directory, count in (("data", 480), ("extra_data", 384)):
        meta = receipts[directory + "/parents.json"]
        old = inputs(root, directory, meta, count)
        earlier.append(old)
        for record, row in zip(meta["parents"], old, strict=True):
            require(hashlib.sha256(row.tobytes()).hexdigest() == record["input_sha256"], "prior row")
            spans = cp.spans(row, 16)
            require(used.isdisjoint(spans), "prior overlap")
            used.update(spans)
            names.add(record["parent"])
            hashes.add(record["normalized"])
    require(len(names) == len(hashes) == 864, "prior documents")

    fresh = inputs(root, "shift_data", shift, 384)
    tok = tokenizers.Tokenizer.from_file(str(root / "tokenizer.json"))
    require(tok.padding is None and tok.truncation is None, "tokenizer settings")
    rejected, available = {}, {}
    for j, (domain, files) in enumerate(documents(root).items()):
        available[domain] = len(files)
        skip = Counter()
        taken = 0
        for name in sorted(files, key=lambda path: cp.fingerprint(KEY + "/order/" + path)):
            doc = cp.normalized(files[name])
            if name in names or doc in hashes:
                skip["duplicate"] += 1
                continue
            ids = tok.encode(files[name], add_special_tokens=False).ids
            if len(ids) < 64:
                skip["short"] += 1
                continue
            seed = hashlib.sha256((KEY + "/window/" + name).encode()).digest()
            start = int.from_bytes(seed, "big") % (len(ids) - 60 + 1)
            row = np.asarray(ids[start : start + 60], dtype="<i8")
            spans = cp.spans(row, 16)
            if not used.isdisjoint(spans):
                skip["span"] += 1
                continue
            i = j * 128 + taken
            expected = dict(
                parent=name,
                domain=domain,
                split="test",
                normalized=doc,
                title_hash=None,
                tokens=len(ids),
                offset=start,
                input_sha256=hashlib.sha256(row.tobytes()).hexdigest(),
            )
            require(expected == shift["parents"][i] and np.array_equal(fresh[i], row), (domain, i))
            names.add(name)
            hashes.add(doc)
            used.update(spans)
            taken += 1
            if taken == 128:
                break
        require(taken == 128, (domain, "shortfall", taken))
        rejected[domain] = dict(skip)
    require(rejected == shift["rejected"], ("rejected", rejected))
    pilot, extra_ids = earlier
    return fresh, dict(
        candidates=available,
        rejected=rejected,
        distinct_parents=len(names),
        distinct_normalized_documents=len(hashes),
        distinct_16_token_spans=len(used),
        spans_examined=len(names) * 45,
        cross_window_16_token_overlaps=0,
        longest_shared_tokens=dict(
            calibration_to_shift=cp.longest_overlap(pilot[:48], fresh),
            test_to_shift=cp.longest_overlap(pilot[48:], fresh),
            extra_to_shift=cp.longest_overlap(extra_ids, fresh),
        ),
    )


def prefix(root, receipts, ids):
    base, meta = (receipts[k + "/capture.json"] for k in ("capture", "shift"))
    require(base["inputs_sha256"] == receipts["data/parents.json"]["inputs_sha256"], "pilot inputs")
    require(meta["inputs_sha256"] == receipts["shift_data/parents.json"]["inputs_sha256"], "inputs")
    for key in base.keys() - {"inputs_sha256", "outputs", "first_batch_recurrent_check"}:
        require(base[key] == meta[key], key)
    embeddings, weights = cp.load_weights(root, base)
    return cp.replay(root, "shift", ids, meta, embeddings, weights, sample=False)


def products(root, out):
    base, train, w = cs.capture(root / "capture", 480)
    shift, test, other = cs.capture(root / "shift", 384)
    require(base == out["receipts"]["capture/capture.json"], "calibration capture")
    require(shift == out["receipts"]["shift/capture.json"] and np.array_equal(w, other), "test capture")
    bank = cb.prepare(np.vstack((train[:48].reshape(-1, D), w)))
    out["calibration_limit"] = bank[2]
    tables = cb.arrays(train[0, 0])
    for name, frozen in FITS.items():
        path = root / "seeded" / (name + "-fit.json")
        cp.check(path, frozen)
        fit = json.loads(path.read_text())
        require((fit["name"], fit["capture"], fit["seeds"]) == (name, base, cs.SEEDS), "fit identity")
        require(all(fit["sources"][k] == v for k, v in cs.PINS.items()), "fit sources")
        machine = fit["machine"]
        require(len(machine["core"]) == 1 and {p["num_threads"] for p in machine["pools"]} == {1}, "CPU")
        h = cb.validate(tables[name], fit["table"])
        labels, cal = cs.calibration(h, bank, fit["calibration"])
        require(cal["brackets"] == [7, 8] and len(labels) == 21, "search coverage")
        archive = root / "shift_scores" / (name + "-scores.jsonl.gz")
        cells = {}
        with gzip.open(archive, "rt") as stream:
            for domain, rows in zip(PATTERNS, np.split(test, 3), strict=True):
                row = json.loads(next(stream))
                require(row["parents"] == out["receipts"]["shift_data/parents.json"], "scored parents")
                require((row["domain"], row["fit"], row["extra"]) == (domain, frozen, shift), "binding")
                cell = cs.evaluate(h, rows.reshape(-1, D), w, labels, row, bank[2])
                cells[domain] = dict(**cell, peak=row["peak"])
            require(not stream.read(1), "extra scores")
        passed = cal["matched"] and all(not c["failed"] and c["strict_gain"] for c in cells.values())
        out[name] = dict(fit=frozen, scores=digest(archive), calibration=cal, cells=cells, passed=passed)
        print("Verified", name, "transfer passed", passed, flush=True)
    out["prediction_passed"] = out["walsh"]["passed"] and out["paley"]["passed"]


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    require(sys.byteorder == "little", "byte order")
    root = args.root
    pins = {
        k: cp.PINS[k] for k in ("data/parents.json", "extra_data/parents.json", "capture/capture.json")
    }
    for key in ("shift_data/parents.json", "shift/capture.json"):
        pins[key] = digest(root / key)
    receipts = {}
    for key, sha in pins.items():
        cp.check(root / key, sha)
        receipts[key] = json.loads((root / key).read_text())
    files = ("check_prefix.py", "check_banks.py", "check_seeded.py", "shift.md", "shift.py")
    helpers = {k: digest(HERE / k) for k in files}
    ids, summary = parents(root, receipts, helpers)
    print("Verified windows", summary, flush=True)
    out = dict(
        checker=digest(Path(__file__)),
        helpers=helpers,
        receipts=pins,
        torch=torch.__version__,
        numpy=np.__version__,
        tokenizers=tokenizers.__version__,
        tolerance=cb.TOL,
        parents=summary,
        positions_zero_based=cp.POSITIONS,
        prefix=prefix(root, receipts, ids),
    )
    products(root, out)
    with args.output.open("x") as stream:
        json.dump(out, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
