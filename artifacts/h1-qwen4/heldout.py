"""Fit or test one 128-sign mask for Qwen4's layer-zero shared down projection.

Adapted from kh-sprint-2026-12-19/h2/measure.py. Fit reads both files
for hashing but only uses the first 48 parents in the calibration scores.
"""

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

os.environ.update(
    OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1"
)

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_matched_clip import ALPHA, SEEDS, WIDTH
from replay_hadamard_practical import prepared_groups, quantized_groups, score_mask
from replay_hadamard_signs import dyadic_signs

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[1] / "scripts"
DOMAINS = ("news", "docs", "c")
CAP = 24


def digest(path):
    with path.open("rb") as f:
        return sha256(f.read()).hexdigest()


def pins():
    sources = [HERE / "heldout.py", HERE / "plan.md"]
    sources += [
        SCRIPTS / f"replay_hadamard_{name}.py"
        for name in ("layers", "signs", "matched_clip", "practical")
    ]
    return {p.name: digest(p) for p in sources}


def inputs(root):
    manifest = root / "capture.json"
    meta = json.loads(manifest.read_text())
    arrays = {}
    hashes = {}
    for name, shape in (("x.npy", (480, 12, 512)), ("w.npy", (2048, 512))):
        path = root / name
        hashes[name] = digest(path)
        if hashes[name] != meta["outputs"][name]["sha256"]:
            raise ValueError(f"array changed: {name}")
        a = np.load(path, mmap_mode="r", allow_pickle=False)
        if a.shape != shape or a.dtype != np.float32:
            raise ValueError(f"unexpected capture geometry: {name}")
        arrays[name] = a
    stamp = dict(
        capture=digest(manifest),
        arrays=hashes,
        sources=pins(),
        numpy=np.__version__,
        python=platform.python_version(),
        machine=platform.machine(),
        width=WIDTH,
        alpha=ALPHA,
        seeds=list(SEEDS),
        cap=CAP,
        domains=list(DOMAINS),
        cal_parents=16,
        test_parents=144,
        rows_per_parent=12,
    )
    return arrays["x.npy"], arrays["w.npy"].astype(np.float64), stamp


def identity_errors(x, w):
    groups = x.reshape(len(x), -1, WIDTH)
    peak = np.max(abs(groups), axis=-1, keepdims=True)
    decoded, _ = quantized_groups(groups, peak, ALPHA)
    return squared_norm((decoded.reshape(x.shape) - x) @ w.T)


def errors(x, w, signs):
    return score_mask(prepared_groups(x, signs), signs, ALPHA, w)[0]


def sign_string(signs):
    if signs.shape != (WIDTH,) or not (abs(signs) == 1).all():
        raise ValueError("invalid mask")
    return "".join("+" if v > 0 else "-" for v in signs)


def fit_bank(x, w):
    begin = perf_counter_ns()

    def run(arm, seed=None, draws=0):
        start = perf_counter_ns()
        groups = x.reshape(-1, WIDTH).copy()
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
        scores = [float(errors(x, w, s).sum()) for s in candidates]
        if not all(np.isfinite(scores)):
            raise ArithmeticError("nonfinite calibration SSE")
        winner = min(range(len(scores)), key=scores.__getitem__)
        signs = candidates[winner]
        scored = perf_counter_ns()
        passed = bool(audit_crest(groups, signs, threshold))
        end = perf_counter_ns()
        return dict(
            arm=arm,
            seed=seed,
            draws=draws,
            winner=winner,
            scores=scores,
            candidates=[sign_string(s) for s in candidates],
            mask=sign_string(signs),
            crest_pass=passed,
            crest_limit=threshold,
            group_count=len(groups),
            prepare_ns=prepared - start,
            construct_ns=constructed - prepared,
            score_ns=scored - constructed,
            verify_ns=end - scored,
            total_ns=end - start,
        )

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
            print(
                "draws",
                draws,
                "dyadic and search median ms",
                [
                    round(median(r["total_ns"] for r in runs if r["arm"] == a) / 1e6, 1)
                    for a in ("dyadic", "search")
                ],
                flush=True,
            )
        runs = trials[draws]
        return median(r["total_ns"] for r in runs if r["arm"] == "search") > median(
            r["total_ns"] for r in runs if r["arm"] == "dyadic"
        )

    upper = min(guess, CAP)
    if above(upper):
        while upper > 1 and above(upper - 1):
            upper -= 1
    else:
        while not above(upper) and upper < CAP:
            upper += 1
    matched = above(upper)
    brackets = [upper] if upper == 1 or not matched else [upper - 1, upper]
    if not matched:
        print("Insufficient budget: no upper bracket at cap", CAP, flush=True)
    plain = [run("plain") for _ in SEEDS]
    if any(
        r["mask"] != pilots[2]["mask"] for runs in trials.values() for r in runs if r["arm"] == "dyadic"
    ):
        raise ArithmeticError("dyadic mask changed across trials")
    return dict(
        matched=matched,
        experiment_ns=perf_counter_ns() - begin,
        pilots=pilots,
        plain=plain,
        trials=trials,
        brackets=brackets,
    )


def evaluate(x, w, fit, path, fit_hash):
    bank = fit["bank"]
    masks = {r["mask"] for n in bank["brackets"] for r in bank["trials"][str(n)]}
    masks.update([bank["plain"][0]["mask"], bank["pilots"][1]["candidates"][1]])
    signs = {s: np.array([1 if c == "+" else -1 for c in s]) for s in sorted(masks)}
    with gzip.open(path, "xt", compresslevel=6) as f:
        for i, domain in enumerate(DOMAINS):
            for first in range(48 + i * 144, 48 + (i + 1) * 144, 48):
                part = x[first : first + 48].reshape(-1, 512)
                reference = squared_norm(part @ w.T)
                scores = {s: errors(part, w, v).tolist() for s, v in signs.items()}
                scores["identity"] = identity_errors(part, w).tolist()
                row = dict(
                    fit=fit_hash,
                    domain=domain,
                    first_parent=first,
                    reference=reference.tolist(),
                    sse=scores,
                )
                f.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "test"))
    parser.add_argument("capture", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    frozen = args.output / "fit.json"
    scores = args.output / "scores.jsonl.gz"
    if scores.exists() or (args.mode == "fit" and frozen.exists()):
        parser.error("refusing to overwrite fit or evaluation")
    begin = perf_counter_ns()
    x, w, stamp = inputs(args.capture)
    setup_ns = perf_counter_ns() - begin
    if args.mode == "fit":
        bank = fit_bank(x[:48].reshape(-1, 512), w)
        with frozen.open("x") as f:
            json.dump(dict(**stamp, setup_ns=setup_ns, bank=bank), f, allow_nan=False, indent=2)
        print("Frozen calibration", digest(frozen))
    else:
        fit = json.loads(frozen.read_text())
        if any(fit[k] != v for k, v in stamp.items()):
            parser.error("capture, sources, environment or settings differ from frozen calibration")
        fit_hash = digest(frozen)
        print("Evaluating", fit_hash, flush=True)
        evaluate(x, w, fit, scores, fit_hash)
        print("Scores", digest(scores))


if __name__ == "__main__":
    main()
