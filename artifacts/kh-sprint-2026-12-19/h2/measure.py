"""Fit two joint masks and freeze the comparison before the separate evaluation."""
import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter_ns

import numpy as np

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_matched_clip import ALPHA, SEEDS, WIDTH
from replay_hadamard_practical import prepared_groups, score_mask
from replay_hadamard_signs import dyadic_signs

BANKS = {"mlp": (1, 3), "attention": (0, 2)}


def digest(path):
    with path.open("rb") as f:
        return sha256_stream(f)


def sha256_stream(f):
    h = sha256()
    for x in iter(lambda: f.read(2**20), b""):
        h.update(x)
    return h.hexdigest()


def pins():
    sources = [HERE / "measure.py", HERE / "plan.md"]
    sources += [SCRIPTS / f"replay_hadamard_{name}.py"
                for name in ("layers", "signs", "matched_clip", "practical")]
    return {p.name: digest(p) for p in sources}


def array(root, meta, name):
    path = root / (name + ".npy")
    expected = meta["arrays"][name]
    if digest(path) != expected["sha256"]:
        raise ValueError(f"array changed: {name}")
    out = np.load(path, mmap_mode="r", allow_pickle=False)
    if list(out.shape) != expected["shape"] or out.dtype != np.float32:
        raise ValueError("unexpected capture geometry")
    return out


def errors(x, w, signs):
    return score_mask(prepared_groups(x, signs), signs, ALPHA, w)[0]


def sign_string(signs):
    if signs.shape != (WIDTH,) or not (abs(signs) == 1).all():
        raise ValueError("invalid mask")
    return "".join("+" if v > 0 else "-" for v in signs)


def fit_bank(root, meta, sites):
    begin = perf_counter_ns()
    bank = [(array(root, meta, f"cal{i}"), array(root, meta, f"w{i}").astype(np.float64))
            for i in sites]
    installed = perf_counter_ns()

    def run(arm, seed=None, draws=0):
        start = perf_counter_ns()
        groups = np.concatenate([x.reshape(-1, WIDTH) for x, _ in bank])
        threshold = integer_threshold(len(groups), WIDTH)
        prepared = perf_counter_ns()
        if arm == "dyadic":
            temperature = np.sqrt(2 * np.log(2 * len(groups) * WIDTH))
            candidates = [dyadic_signs(groups, temperature)]
        else:
            candidates = [np.ones(WIDTH, dtype=np.int64)]
            if arm == "search":
                rng = np.random.default_rng(seed)
                candidates.extend(draw_signs(rng, WIDTH) for _ in range(draws))
        constructed = perf_counter_ns()
        scores = [sum(float(errors(x, w, s).sum()) for x, w in bank) for s in candidates]
        if not all(np.isfinite(scores)):
            raise ArithmeticError("nonfinite calibration SSE")
        winner = min(range(len(scores)), key=scores.__getitem__)
        signs = candidates[winner]
        scored = perf_counter_ns()
        passed = bool(audit_crest(groups, signs, threshold))
        end = perf_counter_ns()
        return dict(arm=arm, seed=seed, draws=draws, winner=winner, scores=scores,
                    mask=sign_string(signs), crest_pass=passed, crest_limit=threshold,
                    group_count=len(groups), prepare_ns=prepared-start, construct_ns=constructed-prepared,
                    score_ns=scored-constructed, verify_ns=end-scored, total_ns=end-start)

    pilots = [run("plain"), run("search", SEEDS[0], 2), run("dyadic")]
    # The pilot only picks the initial candidate count. Every timed random
    # search scores its own plain mask, draws all seeds anew and audits once.
    step = pilots[1]["score_ns"] / 3
    guess = max(1, round((pilots[2]["total_ns"] - pilots[1]["verify_ns"]) / step) - 1)
    trials = {}

    def above(draws):
        if draws not in trials:
            runs = []
            for j, seed in enumerate(SEEDS):
                if j % 2 == 0:
                    runs.extend((run("dyadic"), run("search", seed, draws)))
                else:
                    runs.extend((run("search", seed, draws), run("dyadic")))
            trials[draws] = runs
            print("draws", draws, "dyadic and search median ms",
                  [round(median(r["total_ns"] for r in runs if r["arm"] == a) / 1e6, 1)
                   for a in ("dyadic", "search")], flush=True)
        runs = trials[draws]
        return (median(r["total_ns"] for r in runs if r["arm"] == "search")
                > median(r["total_ns"] for r in runs if r["arm"] == "dyadic"))

    upper = guess
    if above(upper):
        while upper > 1 and above(upper - 1):
            upper -= 1
    else:
        while not above(upper):
            upper += 1
    brackets = [upper] if upper == 1 else [upper-1, upper]
    plain = [run("plain") for _ in SEEDS]
    if any(r["mask"] != pilots[2]["mask"] for runs in trials.values()
           for r in runs if r["arm"] == "dyadic"):
        raise ArithmeticError("dyadic mask changed across trials")
    return dict(sites=sites, setup_ns=installed-begin, experiment_ns=perf_counter_ns()-begin,
                pilots=pilots, plain=plain, trials=trials, brackets=brackets)


def masks(fit):
    return sorted({fit["plain"][0]["mask"]} |
                  {r["mask"] for n in fit["brackets"] for r in fit["trials"][str(n)]})


def evaluate(root, meta, fit, path):
    # The only path that opens holdout arrays requires a completed calibration file.
    with gzip.open(path, "xt", compresslevel=6) as f:
        for name, sites in BANKS.items():
            for i in sites:
                x = array(root, meta, f"test{i}")
                w = array(root, meta, f"w{i}").astype(np.float64)
                runs = masks(fit["banks"][name])
                print(name, i, len(x), "tokens,", len(runs), "distinct masks", flush=True)
                for first in range(0, len(x), 48 * meta["rows_per_parent"]):
                    part = x[first:first+48*meta["rows_per_parent"]]
                    reference = squared_norm(part @ w.T)
                    scores = {s: errors(part, w, np.array([1 if c == "+" else -1 for c in s])).tolist()
                              for s in runs}
                    row = dict(site=i, first=first, reference=reference.tolist(), sse=scores)
                    f.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "test"))
    parser.add_argument("root", type=Path)
    parser.add_argument("fit", type=Path)
    parser.add_argument("--scores", type=Path)
    args = parser.parse_args()
    if any(os.environ.get(k) != "1" for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")):
        parser.error("set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1")
    manifest = args.root / "capture.json"
    meta = json.loads(manifest.read_text())
    stamp = dict(capture=digest(manifest), sources=pins(), numpy=np.__version__,
                 python=platform.python_version(), width=WIDTH, alpha=ALPHA, seeds=list(SEEDS))
    if args.mode == "fit":
        if args.scores or args.fit.exists():
            parser.error("provide a fresh fit file only")
        banks = {}
        for name, sites in BANKS.items():
            print("Fitting", name, flush=True)
            banks[name] = fit_bank(args.root, meta, sites)
        with args.fit.open("x") as f:
            json.dump(dict(**stamp, banks=banks), f, allow_nan=False, indent=2)
        print("Frozen calibration", digest(args.fit))
    else:
        fit = json.loads(args.fit.read_text())
        if not args.scores or any(fit[k] != v for k, v in stamp.items()) or set(fit["banks"]) != set(BANKS):
            parser.error("need both frozen banks, the original sources, and --scores")
        print("Evaluating", digest(args.fit), flush=True)
        evaluate(args.root, meta, fit, args.scores)
        print("Scores", digest(args.scores))


if __name__ == "__main__":
    main()
