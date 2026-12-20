"""Independent spot replay. Run with BANK FIT.json SCORES.json.gz on the capture host."""
import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

CAPTURE = "f9321a49b32885bb2ffd0f3b551a7286c8d926a852e8027d6902ed70cb888da3"
SEEDS = [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
SITES = {"mlp": [1, 3], "attention": [0, 2]}
PLAIN = "+" * 128
TOL = 1e-10
H = np.array([[(-1) ** (i & j).bit_count() for i in range(128)] for j in range(128)])
WALSH = H.astype(float)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def signs(mask):
    require(len(mask) == 128 and set(mask) <= set("+-"), "invalid signs")
    return np.array([1 if c == "+" else -1 for c in mask])


def draws(seed, n):
    # NumPy's bounded [0, 2) draw takes the high bit of each successive uint32.
    raw = np.random.PCG64(seed).random_raw(n * 64).astype("<u8").view("<u4")
    return [PLAIN] + ["".join("+-"[bit] for bit in row)
                      for row in (raw >> 31).reshape(n, 128)]


def grid(y):
    peak = np.abs(y).max(axis=1)
    step = peak * np.float32(0.9 / 7)
    step[(peak > 0) & (step == 0)] = np.finfo(np.float32).smallest_subnormal
    divisor = step.copy()
    divisor[step == 0] = 1
    with np.errstate(over="ignore"):
        inv = np.reciprocal(divisor)
    tiny = np.isinf(inv)
    inv[tiny] = 1
    codes = y * inv[:, None]
    codes[tiny] = y[tiny] / divisor[tiny, None]
    np.rint(codes, out=codes)
    codes.clip(-7, 7, out=codes)
    return codes.astype(float) * step[:, None]


def reconstruct(x, mask):
    s = signs(mask)
    y = (x.reshape(-1, 128).astype(float) * s) @ WALSH / math.sqrt(128)
    decoded = grid(y.astype(np.float32)) @ WALSH
    return (decoded * s / math.sqrt(128)).reshape(x.shape)


def project(x, path, outputs):
    # Each temporary mapping touches only its output tile.
    out = np.empty((len(x), outputs))
    for j in range(0, outputs, 128):
        tile = np.load(path, mmap_mode="r", allow_pickle=False)[j:j+128].astype(float)
        out[:, j:j+128] = x @ tile.T
    return out


def score(x, weight, outputs, masks):
    reference = project(x.astype(float), weight, outputs)
    yield np.sum(reference ** 2, axis=1)
    for mask in masks:
        actual = project(reconstruct(x, mask), weight, outputs)
        yield np.sum((actual - reference) ** 2, axis=1)


def relative(actual, expected):
    delta = np.abs(np.asarray(actual) - expected)
    error = float(np.max(delta / np.maximum(np.abs(expected), 1e-300)))
    require(error <= TOL, f"projection discrepancy {error}")
    return error


def check_fit(bank, groups):
    limit = math.ceil(2 * math.log(256 * groups))
    upper = max(bank["brackets"])
    dyadic = bank["pilots"][2]["mask"]
    selected = {PLAIN, dyadic}
    scores, audits = {}, {}
    runs = bank["pilots"] + bank["plain"]
    for n, trial in bank["trials"].items():
        search = [r for r in trial if r["arm"] == "search"]
        require([r["seed"] for r in search] == SEEDS and all(r["draws"] == int(n) for r in search),
                "search schedule")
        if int(n) in bank["brackets"]:
            selected.update(r["mask"] for r in trial)
        runs.extend(trial)
    for r in runs:
        candidates = ([dyadic] if r["arm"] == "dyadic" else [PLAIN] if r["arm"] == "plain"
                      else draws(r["seed"], r["draws"]))
        winner = int(np.argmin(r["scores"]))
        mask = candidates[winner]
        require(len(candidates) == len(r["scores"]) and winner == r["winner"]
                and mask == r["mask"], "slot or winner")
        require(r["group_count"] == groups and r["crest_limit"] == limit
                and audits.setdefault(mask, r["crest_pass"]) == r["crest_pass"], "crest metadata")
        for candidate, value in zip(candidates, r["scores"]):
            require(0 <= value < math.inf and scores.setdefault(candidate, value) == value,
                    "inconsistent repeated score")
    # Bound the cost of full calibration projections independently of the search budget.
    sample = [dyadic] + draws(SEEDS[0], min(upper, 6))
    summary = dict(runs=len(runs), distinct_candidates=len(scores), selected=len(selected),
                   calibration_seed=SEEDS[0], calibration_prefix=len(sample)-2, crest_limit=limit,
                   crest_checks=0, crest_violations=0, crest_failed_masks=sum(not audits[m] for m in selected))
    return sorted(selected), sample, [scores[m] for m in sample], audits, summary


def spots(rows):
    return rows[[0, len(rows)//2, -1]]


def crest(x, rows, masks, audits, summary):
    # Every finite binary32 number is an integral multiple of 2^-149.
    groups = x[spots(rows)].reshape(3, -1, 128)
    for index, group in enumerate(groups):
        v = group[[0, len(group)//2, -1][index]]
        values = np.array([int(float(t) * 2**149) for t in v], dtype=object)
        bound = summary["crest_limit"] * (values @ values)
        for mask in masks:
            peak = max(abs((values * signs(mask)) @ H))
            summary["crest_checks"] += 1
            if peak**2 > bound:
                summary["crest_violations"] += 1
                require(not audits[mask], "claimed crest pass contradicted by integer sample")


def archive(f, site, masks, count):
    result = np.empty((1 + len(masks), count))
    start = 0
    while start < count:
        r = json.loads(next(f))
        stop = start + len(r["reference"])
        require(r["site"] == site and r["first"] == start and start < stop <= count
                and set(r["sse"]) == set(masks), "score coverage")
        result[:, start:stop] = np.array([r["reference"]] + [r["sse"][m] for m in masks])
        start = stop
    require(np.isfinite(result).all() and result.min() >= 0, "invalid score")
    return result


def check_bank(root, meta, bank, sites, f):
    require(bank["sites"] == sites, "site order")
    groups = sum(math.prod(meta["arrays"][f"cal{i}"]["shape"]) for i in sites) // 128
    masks, sample, expected, audits, summary = check_fit(bank, groups)
    total = np.zeros(len(sample))
    summary["sites"] = {}
    for i in sites:
        weight = root / f"w{i}.npy"
        outputs = meta["arrays"][f"w{i}"]["shape"][0]
        x = np.load(root / f"cal{i}.npy", mmap_mode="r")
        for domain in ("prose", "code"):
            crest(x, rows(meta, "cal", domain), masks, audits, summary)
        for first in range(0, len(x), 48):
            total += np.array(list(score(x[first:first+48], weight, outputs, sample)))[1:].sum(axis=1)
        x = np.load(root / f"test{i}.npy", mmap_mode="r")
        saved = archive(f, i, masks, len(x))
        summary["sites"][i] = {}
        for domain in ("prose", "code"):
            ids = rows(meta, "test", domain)
            # Include the worst archived relative-error token of each selected mask.
            ref, sse = saved[0, ids], saved[1:, ids]
            with np.errstate(divide="ignore", invalid="ignore"):
                ratios = np.where(sse == 0, 0, sse / ref)
            idx = np.union1d(spots(ids), ids[ratios.argmax(axis=1)])
            actual = np.array(list(score(x[idx], weight, outputs, masks)))
            summary["sites"][i][domain] = dict(
                test_rows=idx.tolist(), mask_rows=len(idx)*len(masks),
                max_reference_relative=relative(actual[0], saved[0, idx]),
                max_sse_relative=relative(actual[1:], saved[1:, idx]))
    summary["max_calibration_relative"] = relative(total, expected)
    require(np.argmin(total[1:]) == np.argmin(expected[1:]), "recomputed prefix winner")
    summary["calibration_prefix_winner"] = int(np.argmin(total[1:]))
    return summary


def rows(meta, split, domain):
    labels = [d for s, d, *_ in meta["parents"] if s == split]
    return np.flatnonzero(np.repeat(labels, meta["rows_per_parent"]) == domain)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bank", "fit", "scores"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    manifest = args.bank / "capture.json"
    fit = json.loads(args.fit.read_text())
    require(digest(manifest) == fit["capture"] == CAPTURE and fit["seeds"] == SEEDS
            and fit["width"] == 128 and fit["alpha"] == 0.9, "capture or protocol mismatch")
    meta = json.loads(manifest.read_text())
    for name, info in meta["arrays"].items():
        path = args.bank / (name + ".npy")
        require(digest(path) == info["sha256"], f"changed array {name}")
    with gzip.open(args.scores, "rt") as f:
        results = {name: check_bank(args.bank, meta, fit["banks"][name], sites, f)
                   for name, sites in SITES.items()}
        require(not f.read(), "extra score records")
    print(json.dumps(dict(capture=CAPTURE, fit=digest(args.fit), scores=digest(args.scores),
                          checker=digest(Path(__file__)), numpy=np.__version__, relative_tolerance=TOL,
                          arrays_verified=len(meta["arrays"]), banks=results, passed=True), allow_nan=False))


if __name__ == "__main__":
    main()
