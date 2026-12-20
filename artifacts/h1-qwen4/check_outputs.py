"""Independently replay all Qwen4 calibration and held-out output scores on Spark.

python check_outputs.py CAPTURE_DIR PANEL_DIR outputs.json

Requires NumPy and the original capture.json, x.npy, w.npy, fit.json and
scores.jsonl.gz. A successful check means the archived scores reproduce.
The separate heldout_check.py tests the transfer gates.
"""

import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path

os.environ.update(
    OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", BLIS_NUM_THREADS="1"
)

import numpy as np

DOMAINS = ["news", "docs", "c"]
SEEDS = [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
PLAIN = "+" * 128
TOL = 1e-11
# Natural Walsh characters. Apply this dense inverse to the decoded vector.
INVERSE = np.array([[(-1) ** (i & j).bit_count() for i in range(128)] for j in range(128)])
INVERSE = INVERSE / math.sqrt(128)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def signs(mask):
    require(len(mask) == 128 and set(mask) <= {"+", "-"}, "invalid signs")
    return np.array([1 if c == "+" else -1 for c in mask])


def forward(groups):
    # Preserve the binary64 addition order before casting to the stored grid.
    # This also operates on Python integers for the separate crest check.
    x = groups.reshape((-1,) + (2,) * 7)
    for axis in range(7, 0, -1):
        a, b = np.moveaxis(x, axis, 0)
        x = np.stack((a + b, a - b), axis=axis)
    return x.reshape(-1, 128)


def reconstruct(x, mask):
    blocks = x.reshape(-1, 128)
    if mask != "identity":
        s = signs(mask)
        blocks = forward(blocks * s) / math.sqrt(128)
    y = blocks.astype(np.float32)
    step = abs(y).max(axis=1) * np.float32(0.90 / 7)
    # A nonzero group with an underflowed step, or a non-finite reciprocal,
    # would need the special grid path. Verify it is absent in this capture.
    inv = np.reciprocal(np.where(step == 0, np.float32(1), step))
    require(np.isfinite(inv).all() and not np.any(y[step == 0]), "unexpected tiny group")
    codes = np.rint(y * inv[:, None]).clip(-7, 7)
    decoded = codes.astype(np.float64) * step[:, None]
    if mask != "identity":
        decoded = (decoded @ INVERSE) * s
    return decoded.reshape(x.shape)


def project(rows, w, masks):
    x = rows.reshape(-1, 512).astype(np.float64)
    reference = x @ w.T
    errors = {}
    for m in sorted(masks):
        # Project twice and subtract in output space. No transformed residual.
        output = reconstruct(x, m) @ w.T
        errors[m] = np.sum(np.square(output - reference), axis=1)
    return np.sum(np.square(reference), axis=1), errors


def discrepancy(actual, archived):
    a = np.asarray(actual)
    b = np.asarray(archived)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), "bad scores")
    require((b > 0).all(), "expected strictly positive archived scores in this panel")
    error = float((abs(a - b) / b).max())
    require(error <= TOL, f"projection discrepancy {error}")
    return error


def calibration(x, w, bank):
    dyadic = bank["pilots"][2]["mask"]
    draws = {}
    for seed in SEEDS:
        raw = np.random.PCG64(seed).random_raw(24 * 64).astype("<u8").view("<u4")
        draws[seed] = [PLAIN] + [
            "".join("+-"[int(b)] for b in row) for row in (raw >> 31).reshape(24, 128)
        ]
    runs = bank["pilots"] + bank["plain"]
    selected = {"identity", PLAIN, dyadic, draws[SEEDS[0]][1]}
    for n, trial in bank["trials"].items():
        require([r["seed"] for r in trial if r["arm"] == "search"] == SEEDS, "seed coverage")
        runs.extend(trial)
        if int(n) in bank["brackets"]:
            selected.update(r["mask"] for r in trial)
    candidates = set()
    for r in runs:
        if r["arm"] == "search":
            expected = draws[r["seed"]][: r["draws"] + 1]
        else:
            expected = [{"dyadic": dyadic, "plain": PLAIN}[r["arm"]]]
        require(r["candidates"] == expected and len(r["scores"]) == len(expected), "candidate list")
        candidates.update(expected)
    _, errors = project(x, w, candidates)
    scores = {m: math.fsum(values) for m, values in errors.items()}
    worst = 0.0
    # All stored binary32 entries are exact multiples of 2**-149.
    ints = np.frompyfunc(int, 1, 1)(np.ldexp(x.reshape(-1, 128).astype(float), 149))
    energy = np.sum(ints * ints, axis=1)
    limit = math.ceil(2 * math.log(2 * ints.size))
    crest = {}
    for r in runs:
        actual = [scores[m] for m in r["candidates"]]
        worst = max(worst, discrepancy(actual, r["scores"]))
        j = actual.index(min(actual))
        m = r["candidates"][j]
        require(r["winner"] == j and r["mask"] == m, "calibration winner")
        if m not in crest:
            peak = abs(forward(ints * signs(m))).max(axis=1)
            crest[m] = bool(np.all(peak * peak <= limit * energy))
        require(r["group_count"] == len(ints) and r["crest_limit"] == limit, "crest threshold")
        require(crest[m] == r["crest_pass"], "crest result")
    return selected, dict(
        runs=len(runs),
        scores_checked=sum(len(r["scores"]) for r in runs),
        distinct_candidates=len(scores),
        search_winners_checked=sum(r["arm"] == "search" for r in runs),
        max_relative_sse_difference=worst,
        crest_groups_per_mask=len(ints),
        crest_limit=limit,
        distinct_winner_masks=len(crest),
        dyadic_crest_pass=crest[dyadic],
        failed_crest_masks=sum(not ok for ok in crest.values()),
    )


def evaluate(x, w, masks, archive, fit_hash):
    report = {}
    with gzip.open(archive, "rt") as stream:
        for i, domain in enumerate(DOMAINS):
            first = 48 + 144 * i
            energy, sse = project(x[first : first + 144], w, masks)
            worst_energy = worst_sse = 0.0
            for j in range(3):
                row = json.loads(next(stream))
                require(row["fit"] == fit_hash and row["domain"] == domain, "unbound scores")
                require(row["first_parent"] == first + 48 * j and set(row["sse"]) == masks, "coverage")
                part = slice(576 * j, 576 * (j + 1))
                worst_energy = max(worst_energy, discrepancy(energy[part], row["reference"]))
                for m in masks:
                    worst_sse = max(worst_sse, discrepancy(sse[m][part], row["sse"][m]))
            report[domain] = dict(
                energy_checked=len(energy),
                sse_checked=len(energy) * len(masks),
                max_relative_energy_difference=worst_energy,
                max_relative_sse_difference=worst_sse,
                reference_energy=math.fsum(energy),
                projected_sse={m: math.fsum(v) for m, v in sse.items()},
            )
        require(not stream.read(), "extra score blocks")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("capture", "panel", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    manifest = args.capture / "capture.json"
    frozen = args.panel / "fit.json"
    archive = args.panel / "scores.jsonl.gz"
    meta = json.loads(manifest.read_text())
    fit = json.loads(frozen.read_text())
    require(fit["capture"] == digest(manifest), "capture hash")
    require(fit["width"] == 128 and fit["alpha"] == 0.90 and fit["seeds"] == SEEDS, "grid or seeds")
    require(fit["domains"] == DOMAINS and meta["positions_zero_based"] == list(range(48, 60)), "layout")

    def load(name, shape):
        path = args.capture / name
        require(digest(path) == fit["arrays"][name] == meta["outputs"][name]["sha256"], name)
        a = np.load(path, allow_pickle=False)
        require(a.dtype == np.float32 and a.shape == shape and np.isfinite(a).all(), name)
        return a

    x = load("x.npy", (480, 12, 512))
    w = load("w.npy", (2048, 512))
    raw = w.view("<u4")
    tensor = meta["tensors"]["model.language_model.layers.0.mlp.shared_expert.down_proj.weight"]
    require(not np.any(raw & 65535) and tensor["dtype"] == "BF16", "BF16 widening")
    require(
        hashlib.sha256((raw >> 16).astype("<u2").tobytes()).hexdigest() == tensor["sha256"], "weight"
    )
    w = w.astype(np.float64)
    masks, checks = calibration(x[:48], w, fit["bank"])
    fit_hash = digest(frozen)
    report = dict(
        checker=digest(Path(__file__)),
        capture=fit["capture"],
        fit=fit_hash,
        scores=digest(archive),
        numpy=np.__version__,
        relative_tolerance=TOL,
        calibration=checks,
        evaluation=evaluate(x, w, masks, archive, fit_hash),
        scores_verified=True,
    )
    with args.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Verified all output scores", checks)


if __name__ == "__main__":
    main()
