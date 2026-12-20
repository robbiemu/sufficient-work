"""Replay the seeded study on the two FP32 captures using NumPy and check_banks.py.

python check_seeded.py CAPTURE_DIR EXTRA_CAPTURE_DIR SEEDED_DIR seedaudit.json

The timing audit checks the recorded charges, trial order and crossover.
An internally consistent experiment can fail its transfer gates.
"""

import argparse
import gzip
import json
import math
from pathlib import Path
from statistics import median

import check_banks as cb
import numpy as np

from check_banks import D, PLAIN, TOL, digest, energy, require, signs

SEEDS = [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
DOMAINS = ("news", "docs", "c")
PINS = {
    "followup.md": "2d729b128169231337f9ad49712b1e28ad2b36b74a80002c8414c00304aeb6a8",
    "seeded.py": "fb81b3e243aa902bc292bf733281d028cc1f0b4766e2639fa36e0c32f3d68223",
    "extra_parents.py": "d2046c8dabc9fba0b201310fa588471736adb157525f496c40f5870ac2af3601",
}


def capture(root, n):
    path = root / "capture.json"
    meta = json.loads(path.read_text())
    require(meta["positions_zero_based"] == list(range(48, 60)), "scored positions")
    require(meta["checkpoint"] == "c93e56b88723044caa5fb44d752795e41f7a0cc8", "checkpoint")

    def read(name, shape):
        require(digest(root / name) == meta["outputs"][name]["sha256"], name)
        a = np.load(root / name, allow_pickle=False)
        require(a.dtype == np.float32 and a.shape == shape and np.isfinite(a).all(), name)
        return a.astype(float)

    return digest(path), read("x.npy", (n, 12, D)), read("w.npy", (2048, D))


def discrepancy(actual, archived):
    a, b = np.asarray(actual), np.asarray(archived)
    require(a.shape == b.shape and (b > 0).all(), "score shape or nonpositive score")
    delta = float(np.max(abs(a / b - 1)))
    require(delta <= TOL, f"relative score discrepancy {delta}")
    return delta


def project(h, x, w, mask, ref):
    # Apply signs to the inputs, code the two banks separately and form W X^T.
    s = signs(mask)
    a, b = (cb.encode(((v * s) @ h.T) / math.sqrt(D)) for v in (x, w))
    return energy((b @ a.T).T - ref)


def crest(h, x, mask):
    return abs((x * signs(mask)) @ h.T).max(axis=1) / np.sqrt(energy(x))


def select(h, r, p):
    active = [0, 96, 192, 288, 384, 480]
    history = []
    for j in range(5):
        rows = active if j < 4 else None
        s = cb.coordinates(h, r if rows is None else r[rows], p)
        peaks = abs(h @ (r * signs(s)).T).max(axis=0)
        bad = np.flatnonzero(peaks > p["limit"] - D).tolist()
        history.append(dict(active=rows, signs=s, peak=int(peaks.max()), failures=len(bad)))
        require(not set(active).intersection(bad), "protected calibration row")
        if not bad:
            return history
        active = active + bad[:6]
    raise ValueError("uncertified fallback")


def timing(log):
    pilots = log["pilots"]
    runs = pilots + log["plain"]
    expected = [("plain", None, 0), ("search", SEEDS[0], 2), ("seeded", None, 0)]
    require(len(pilots) == 3 and len(log["plain"]) == len(SEEDS), "control coverage")
    expected.extend([("plain", None, 0)] * len(SEEDS))
    medians = {}
    for key, batch in log["trials"].items():
        k = int(key)
        require(1 <= k <= 24 and len(batch) == 18, "budget or seed count")
        runs.extend(batch)
        for i, seed in enumerate(SEEDS):
            pair = [("seeded", None, 0), ("search", seed, k)]
            expected.extend(pair[::-1] if i % 2 else pair)
        medians[k] = {
            a: median(r["total_ns"] for r in batch if r["arm"] == a) for a in ("seeded", "search")
        }
    for r, row in zip(runs, expected, strict=True):
        require((r["arm"], r["seed"], r["draws"]) == row, "trial order")
        costs = [r[k + "_ns"] for k in ("prep", "selection", "scoring", "final_check")]
        require(min(costs) > 0 and sum(costs) == r["total_ns"], "cost accounting")
    elapsed = log["setup_ns"] + sum(r["total_ns"] for r in runs)
    require(log["setup_ns"] > 0 and elapsed <= log["experiment_ns"], "elapsed cost")

    # A pilot estimates the first draw count. Move one step at a time until
    # the sign of the median comparison changes or the search reaches a cap.
    pilot = pilots[1]
    net = pilots[2]["total_ns"] - pilot["prep_ns"] - pilot["final_check_ns"]
    first = min(24, max(1, round(3 * net / pilot["scoring_ns"]) - 1))
    above = [k for k, m in medians.items() if m["search"] >= m["seeded"]]
    matched = bool(above)
    upper = min(above) if matched else 24
    brackets = [upper - 1, upper] if matched and upper > 1 else [upper]
    path = range(first, brackets[0] - 1, -1) if first in above else range(first, upper + 1)
    require(list(medians) == list(path), "timing search path")
    require(all((k in above) == (k >= upper and matched) for k in path), "timing crossover")
    require((brackets, matched) == (log["brackets"], log["matched"]), "cost verdict")
    return runs, dict(
        brackets=brackets,
        matched=matched,
        median_ns=medians,
        plain_median_ns=median(r["total_ns"] for r in log["plain"]),
    )


def calibration(h, bank, log):
    xw, r, limit, p = bank
    x, w = xw[:576], xw[576:]
    ref = (w @ x.T).T
    history = select(h, r, p)
    runs, report = timing(log)
    draws = {}
    for seed in SEEDS:
        words = np.random.PCG64(seed).random_raw(24 * D // 2).astype("<u8").view("<u4")
        draws[seed] = [PLAIN] + ["".join("+-"[b] for b in row) for row in (words >> 31).reshape(-1, D)]
    labels = dict(plain=PLAIN, seeded=history[-1]["signs"], single=draws[SEEDS[0]][1])
    actual_peak = float(crest(h, xw, labels["seeded"]).max())
    require(actual_peak + TOL < limit, "seeded unrounded peak")
    scores, peaks = {}, {}
    worst = 0.0
    for run in runs:
        arm, seed, k = run["arm"], run["seed"], run["draws"]
        masks = draws[seed][: k + 1] if seed else [labels[arm]]
        for mask in masks:
            if mask not in scores:
                scores[mask] = math.fsum(project(h, x, w, mask, ref))
        values = [scores[m] for m in masks]
        worst = max(worst, discrepancy(values, run["scores"]))
        i = values.index(min(values))
        require(i == run["winner"] == int(np.argmin(run["scores"])), "calibration winner")
        s = masks[i]
        if s not in peaks:
            peaks[s] = int(abs(h @ (r * signs(s)).T).max())
        require(run["mask"] == s and run["peak"] == peaks[s], "winner mask or peak")
        require(run["passed"] == (peaks[s] + D <= p["limit"]), "certificate verdict")
        require(run["history"] == (history if arm == "seeded" else []), "seeded selection")
        if k in report["brackets"]:
            labels[f"{k}/{seed}"] = s
    report.update(
        runs=len(runs),
        scores_checked=sum(len(r["scores"]) for r in runs),
        unique_candidates=len(scores),
        max_relative_sse_difference=worst,
        winner_masks=len(peaks),
        failed_winner_masks=sum(v + D > p["limit"] for v in peaks.values()),
        seeded_attempts=len(history),
        seeded_peak=actual_peak,
    )
    return labels, report


def gates(e, errors, labels):
    def stats(s):
        a = errors[s]
        q = np.sort(a / e)[(99 * len(e) - 1) // 100]
        return math.fsum(a), q, a.reshape(-1, 12).sum(1)

    ours = errors[labels["seeded"]]
    total, q, parents = stats(labels["seeded"])
    severe = int(np.count_nonzero(100 * ours > 3 * e))
    failed = []
    if 200 * total > 3 * math.fsum(e):
        failed.append("aggregate")
    if 50 * q > 1:
        failed.append("p99")
    if 1000 * severe > len(e):
        failed.append("severe")
    for name, mask in labels.items():
        if name in ("seeded", "single"):
            continue
        t, p99, baseline = stats(mask)
        if 100 * total > 101 * t:
            failed.append(f"{name} aggregate")
        if 100 * q > 102 * p99:
            failed.append(f"{name} p99")
        if 20 * np.count_nonzero(10 * parents > 11 * baseline) > len(parents):
            failed.append(f"{name} parents")
    plain = math.fsum(errors[labels["plain"]])
    return dict(
        failed=failed,
        strict_gain=total < plain,
        sse_vs_plain=total / plain,
        nmse=total / math.fsum(e),
        p99=float(q),
        above_3pct=severe,
        maximum=float(max(ours / e)),
    )


def evaluate(h, x, w, labels, row, limit):
    require(row["labels"] == labels and set(row["sse"]) == set(labels.values()), "frozen masks")
    ref = (w @ x.T).T
    e = energy(ref)
    stored = {s: np.asarray(v) for s, v in row["sse"].items()}
    errors = {s: project(h, x, w, s, ref) for s in stored}
    result = gates(e, errors, labels)
    archived = gates(np.asarray(row["reference"]), stored, labels)
    for field in ("failed", "strict_gain", "above_3pct"):
        require(result[field] == archived[field], "gate disagreement")
    peaks = crest(h, x, labels["seeded"])
    missed = np.flatnonzero(peaks > limit).tolist()
    require(missed == row["above_limit"] and min(abs(peaks - limit)) > TOL, "fresh peak decisions")
    require(abs(max(peaks) - row["peak"]) <= TOL, "fresh maximum")
    return dict(
        **result,
        above_limit=len(missed),
        energy_checked=len(e),
        sse_checked=len(e) * len(errors),
        max_relative_energy_difference=discrepancy(e, row["reference"]),
        max_relative_sse_difference=max(discrepancy(errors[s], stored[s]) for s in stored),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("capture", "extra", "seeded", "output"):
        parser.add_argument(k, type=Path)
    args = parser.parse_args()
    base, train, w = capture(args.capture, 480)
    extra, test, w2 = capture(args.extra, 384)
    require(np.array_equal(w, w2), "inconsistent weights")
    bank = cb.prepare(np.vstack((train[:48].reshape(-1, D), w)))
    out = dict(
        checker=digest(Path(__file__)),
        check_banks=digest(Path(cb.__file__)),
        numpy=np.__version__,
        tolerance=TOL,
        capture=base,
        extra=extra,
    )
    tables = cb.arrays(train[0, 0])
    for name in ("walsh", "paley", "mixed"):
        path = args.seeded / f"{name}-fit.json"
        archive = args.seeded / f"{name}-scores.jsonl.gz"
        fit = json.loads(path.read_text())
        require((fit["capture"], fit["seeds"], fit["name"]) == (base, SEEDS, name), "fit identity")
        require(all(fit["sources"][k] == v for k, v in PINS.items()), "study revision")
        machine = fit["machine"]
        require(len(machine["core"]) == 1 and {v["num_threads"] for v in machine["pools"]} == {1}, "CPU")
        h = cb.validate(tables[name], fit["table"])
        labels, cal = calibration(h, bank, fit["calibration"])
        frozen, cells = digest(path), {}
        with gzip.open(archive, "rt") as stream:
            for domain, rows in zip(DOMAINS, np.split(test, 3)):
                row = json.loads(next(stream))
                require((row["domain"], row["fit"], row["extra"]) == (domain, frozen, extra), "binding")
                cells[domain] = evaluate(h, rows.reshape(-1, D), w, labels, row, bank[2])
            require(not stream.read(), "unexpected additional scores")
        passed = cal["matched"] and all(not v["failed"] and v["strict_gain"] for v in cells.values())
        out[name] = dict(fit=frozen, scores=digest(archive), calibration=cal, cells=cells, passed=passed)
        print("Verified", name, "transfer passed:", passed, flush=True)
    with args.output.open("x") as stream:
        json.dump(out, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
