"""Independently replay every archived INT4 layer score by subtracting full outputs.

Run only on a host with the original arrays and adequate memory. This is an
offline check, separate from selection, evaluation and the initial spot audit.
"""

import argparse
import gzip
import json
from pathlib import Path

from check_projection import (
    CAPTURE,
    PLAIN,
    SEEDS,
    SITES,
    TOL,
    digest,
    draws,
    np,
    reconstruct,
    require,
)


def all_candidates(bank):
    results = {}
    for row in bank["pilots"] + bank["plain"] + sum(bank["trials"].values(), []):
        if row["arm"] == "search":
            masks = draws(row["seed"], row["draws"])
        elif row["arm"] == "plain":
            masks = [PLAIN]
        else:
            masks = [row["mask"]]
        require(len(masks) == len(row["scores"]), "candidate count")
        for mask, sse in zip(masks, row["scores"]):
            require(results.setdefault(mask, sse) == sse, "inconsistent calibration SSE")
    require(len(results) == 2 + 3 * len(SEEDS), "incomplete candidate bank")
    return results


def errors(x, weight, masks):
    reference = x.astype(float) @ weight.T
    values = {}
    for mask in masks:
        simulated = reconstruct(x, mask) @ weight.T
        values[mask] = np.sum((simulated - reference) ** 2, axis=1)
    return np.sum(reference**2, axis=1), values


def delta(x, y):
    x, y = np.asarray(x), np.asarray(y)
    require(x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all(), "data shape")
    return np.abs(x - y) / np.maximum(np.abs(y), 1e-300)


def check_bank(root, stream, bank, sites):
    require(sites == bank["sites"] and bank["brackets"] == [2, 3], "frozen experiment")
    expected = all_candidates(bank)
    sums = dict.fromkeys(expected, 0.0)
    masks = sorted({r["mask"] for trial in bank["trials"].values() for r in trial} | {PLAIN})
    checks = {}
    for i in sites:
        weight = np.load(root / f"w{i}.npy", allow_pickle=False).astype(float)
        cal = np.load(root / f"cal{i}.npy", allow_pickle=False)
        _, scores = errors(cal, weight, sums)
        for s, v in scores.items():
            sums[s] += float(v.sum())
        test = np.load(root / f"test{i}.npy", allow_pickle=False, mmap_mode="r")
        worst = dict(relative=-1)
        energy, mismatches = 0.0, 0
        for first in range(0, len(test), 576):
            r = json.loads(next(stream))
            require(r["site"] == i and r["first"] == first and sorted(r["sse"]) == masks, "archive")
            ref, vals = errors(test[first : first + 576], weight, masks)
            energy = max(energy, float(delta(ref, r["reference"]).max()))
            for mask, real in vals.items():
                diff = delta(real, r["sse"][mask])
                mismatches += int((diff > TOL).sum())
                j = int(diff.argmax())
                if float(diff[j]) > worst["relative"]:
                    worst = dict(
                        relative=float(diff[j]),
                        token=j + first,
                        mask=mask,
                        direct=float(real[j]),
                        archived=r["sse"][mask][j],
                    )
        checks[i] = dict(
            calibration_vectors=len(cal) * len(sums),
            holdout_vectors=len(test) * len(masks),
            reference_vectors=len(test),
            max_reference_relative=energy,
            worst=worst,
            above_tolerance=mismatches,
        )
    cal_error = max(float(delta(v, expected[k])) for k, v in sums.items())
    winners = 0
    for n in bank["brackets"]:
        for row in bank["trials"][str(n)]:
            if row["arm"] == "search":
                candidate = min(draws(row["seed"], n), key=sums.get)
                winners += int(candidate == row["mask"])
    passed = (
        winners == 2 * len(SEEDS)
        and cal_error <= TOL
        and all(
            r["above_tolerance"] == 0 and r["max_reference_relative"] <= TOL
            for r in checks.values()
        )
    )
    return dict(
        sites=checks,
        candidates=len(sums),
        max_calibration_relative=cal_error,
        search_winners_matched=winners,
        passed=passed,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "fit", "scores"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    fit = json.loads(args.fit.read_text())
    manifest = args.root / "capture.json"
    require(CAPTURE == fit["capture"] == digest(manifest) and fit["seeds"] == SEEDS, "fit")
    for name, info in json.loads(manifest.read_text())["arrays"].items():
        require(digest(args.root / (name + ".npy")) == info["sha256"], name)
    with gzip.open(args.scores, "rb") as f:
        banks = {
            key: check_bank(args.root, f, fit["banks"][key], sites) for key, sites in SITES.items()
        }
        require(not f.read(1), "extra records")
    passed = all(b["passed"] for b in banks.values())
    here = Path(__file__)
    print(
        json.dumps(
            dict(
                capture=CAPTURE,
                fit=digest(args.fit),
                scores=digest(args.scores),
                checker=digest(here),
                projection=digest(here.with_name("check_projection.py")),
                numpy=np.__version__,
                tolerance=TOL,
                banks=banks,
                passed=passed,
            ),
            indent=2,
            allow_nan=False,
        )
    )
    require(passed, "full projection check failed")


if __name__ == "__main__":
    main()
