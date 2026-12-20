"""Select before evaluating, with the six starting rows fixed in followup.md."""

import argparse
import gzip
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import numpy as np

from bench import DOMAINS, data, digest, encode, machine, pins
from heldout_check import SEEDS
from select_mask import LIB, Dense, Packed, coordinate, load_greedy, rounded, scale, sign_text
from tables import check, examples

HERE = Path(__file__).resolve().parent
NAMES = ("walsh", "paley", "mixed")
CAP = 24


def sources():
    return {
        **pins(),
        **{
            k: digest(HERE / k)
            for k in ["followup.md", "seeded.py", "heldout_check.py", "extra_parents.py"]
        },
    }


def score(h, bank, mask, n, ref):
    # Rotate both operands, code each row or weight vector as one INT4 group.
    mixed = (bank.astype(np.float64) @ (h.astype(np.float64) * mask).T) / math.sqrt(len(h))
    coded = encode(mixed)
    result = coded[:n] @ coded[n:].T
    return np.sum((result - ref) ** 2, axis=1)


def mask(s):
    if len(s) != 512 or set(s) - set("+-"):
        raise ValueError("bad signs")
    return np.array([1 if x == "+" else -1 for x in s], np.int8)


def choose(h, r, p, func):
    n, d = r.shape
    b = (n + d - 1) // d
    active = list(range(0, 576, 96))
    if n != 2624 or b != len(active):
        raise ValueError("unexpected joint bank")
    query = Packed(h, p.q)
    history = []
    for turn in range(5):
        full = turn == 4
        s = coordinate(func, h, r if full else r[active], p)
        peaks = np.abs(query(r * s)).max(axis=1)
        bad = np.flatnonzero(peaks + d > p.limit)
        history.append(
            dict(
                active=None if full else active.copy(),
                signs=sign_text(s),
                peak=int(peaks.max()),
                failures=len(bad),
            )
        )
        if not len(bad):
            return s, history
        if set(active).intersection(bad):
            raise ArithmeticError("protected row")
        active.extend(bad[:b].tolist())
    raise ArithmeticError("unverified fallback")


def calibrate(h, x, w, func):
    start = perf_counter_ns()
    n, d = x.shape
    ref = x.astype(np.float64) @ w.astype(np.float64).T
    setup = perf_counter_ns() - start

    def run(arm, seed=None, draws=0):
        t0 = perf_counter_ns()
        if h.shape != (d, d) or h.dtype != np.int8 or not np.all((h == 1) | (h == -1)):
            raise ValueError("bad table")
        bank = np.concatenate((x, w))
        p = scale(len(bank), d)
        r, _ = rounded(bank, p.q)
        t1 = perf_counter_ns()
        history = []
        if arm == "seeded":
            s, history = choose(h, r, p, func)
            choices = [s]
        else:
            choices = [np.ones(d, np.int8)]
            if draws:
                gen = np.random.default_rng(seed)
                choices.extend((1 - 2 * gen.integers(2, size=d)).astype(np.int8) for _ in range(draws))
        t2 = perf_counter_ns()
        scores = [float(score(h, bank, s, n, ref).sum()) for s in choices]
        if not all(math.isfinite(y) for y in scores):
            raise ArithmeticError("invalid calibration score")
        winner = scores.index(min(scores))
        s = choices[winner]
        t3 = perf_counter_ns()
        if arm == "seeded":
            peak = history[-1]["peak"]
        else:
            peak = int(np.abs(Dense(h, p.q)(r * s)).max())
        passed = peak + d <= p.limit
        end = perf_counter_ns()
        return dict(
            arm=arm,
            seed=seed,
            draws=draws,
            scores=scores,
            winner=winner,
            mask=sign_text(s),
            history=history,
            peak=peak,
            passed=passed,
            prep_ns=t1 - t0,
            selection_ns=t2 - t1,
            scoring_ns=t3 - t2,
            final_check_ns=end - t3,
            total_ns=end - t0,
        )

    pilots = [run("plain"), run("search", SEEDS[0], 2), run("seeded")]
    plain = [run("plain") for _ in SEEDS]
    trials = {}

    def above(k):
        if k not in trials:
            runs = []
            for i, seed in enumerate(SEEDS):
                if i % 2:
                    runs.extend([run("search", seed, k), run("seeded")])
                else:
                    runs.extend([run("seeded"), run("search", seed, k)])
            trials[k] = runs
        a, b = (
            median(r["total_ns"] for r in trials[k] if r["arm"] == name) for name in ("seeded", "search")
        )
        print(k, "draws, deterministic and search ms", round(a / 1e6, 2), round(b / 1e6, 2), flush=True)
        return b >= a

    # Pilot estimates the crossover only. Preserve every measured trial.
    delta = pilots[2]["total_ns"] - pilots[1]["prep_ns"] - pilots[1]["final_check_ns"]
    upper = min(CAP, max(1, round(delta * 3 / pilots[1]["scoring_ns"]) - 1))
    if above(upper):
        while upper > 1 and above(upper - 1):
            upper -= 1
    else:
        while upper < CAP and not above(upper):
            upper += 1
    matched = above(upper)
    brackets = [upper - 1, upper] if matched and upper > 1 else [upper]
    if any(
        r["history"] != pilots[2]["history"]
        for runs in trials.values()
        for r in runs
        if r["arm"] == "seeded"
    ):
        raise ArithmeticError("decision changed")
    return dict(
        setup_ns=setup,
        pilots=pilots,
        plain=plain,
        trials=trials,
        brackets=brackets,
        matched=matched,
        experiment_ns=perf_counter_ns() - start,
    )


def masks(fit):
    draws = np.random.default_rng(SEEDS[0]).integers(2, size=512)
    selected = {
        "single": sign_text(1 - 2 * draws),
        "seeded": fit["pilots"][2]["mask"],
        "plain": "+" * 512,
    }
    for n in fit["brackets"]:
        for run in fit["trials"][str(n)]:
            if run["arm"] == "search":
                selected[f"{n}/{run['seed']}"] = run["mask"]
    return selected


def evaluate(h, w, fit, path, extra, fit_hash):
    meta = json.loads((extra / "capture.json").read_text())
    for k in ("x.npy", "w.npy"):
        if digest(extra / k) != meta["outputs"][k]["sha256"]:
            raise ValueError(k)
    if not np.array_equal(w, np.load(extra / "w.npy", allow_pickle=False)):
        raise ValueError("weights changed")
    x = np.load(extra / "x.npy", allow_pickle=False)
    if x.shape != (384, 12, 512) or x.dtype != np.float32 or not np.isfinite(x).all():
        raise ValueError("evaluation input")
    frozen = masks(fit)
    signs = {k: mask(k) for k in sorted(set(frozen.values()))}
    with gzip.open(path, "xt", compresslevel=6) as f:
        for i, domain in enumerate(DOMAINS):
            part = x[i * 128 : (i + 1) * 128].reshape(-1, 512)
            bank = np.concatenate((part, w))
            ref = part.astype(float) @ w.astype(float).T
            vals = {s: score(h, bank, v, len(part), ref).tolist() for s, v in signs.items()}
            peaks = np.abs(part.astype(float) @ (h * signs[frozen["seeded"]]).astype(float).T).max(
                axis=1
            )
            norms = np.linalg.norm(part.astype(float), axis=1)
            excess = np.flatnonzero(peaks > math.sqrt(2 * math.log(4 * 512 * 2624)) * norms)
            row = dict(
                domain=domain,
                fit=fit_hash,
                extra=digest(extra / "capture.json"),
                labels=frozen,
                reference=np.sum(ref**2, axis=1).tolist(),
                sse=vals,
                above_limit=excess.tolist(),
                peak=float((peaks / np.where(norms == 0, 1, norms)).max()),
            )
            f.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "test"))
    parser.add_argument("capture", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("table", choices=NAMES)
    parser.add_argument("--extra", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    fit = args.out / (args.table + "-fit.json")
    scores = args.out / (args.table + "-scores.jsonl.gz")
    if scores.exists() or (args.mode == "fit" and (fit.exists() or args.extra is not None)):
        parser.error("fresh fits and evaluations only")
    cal, w, _ = data(args.capture)
    h = examples(cal[0])[args.table]
    stamp = dict(
        name=args.table,
        table=check(h),
        machine=machine(),
        sources=sources(),
        lib=digest(LIB),
        capture=digest(args.capture / "capture.json"),
        seeds=SEEDS,
    )
    if args.mode == "fit":
        result = calibrate(h, cal, w, load_greedy())
        with fit.open("x") as f:
            json.dump(dict(**stamp, calibration=result), f, allow_nan=False, separators=(",", ":"))
            f.write("\n")
        print("Frozen", args.table, digest(fit), flush=True)
    else:
        if not args.extra or not all((args.out / (t + "-fit.json")).exists() for t in NAMES):
            parser.error("freeze all three fits before scoring")
        log = json.loads(fit.read_text())
        if any(v != log[k] for k, v in stamp.items()):
            raise ValueError("fit inputs, environment or code changed")
        evaluate(h, w, log["calibration"], scores, args.extra, digest(fit))
        print("Scored", args.table, digest(scores), flush=True)


if __name__ == "__main__":
    main()
