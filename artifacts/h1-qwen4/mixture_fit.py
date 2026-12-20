"""Calibrate one shared Walsh mask on the weighted sum of routed experts.

The caller supplies the fixed routes and pins the CPU before calibration.
Keep the trial receipts and clipping arithmetic compatible with heldout.py.
"""

from statistics import median
from time import perf_counter_ns

from heldout import (
    ALPHA,
    CAP,
    SEEDS,
    WIDTH,
    audit_crest,
    draw_signs,
    dyadic_signs,
    integer_threshold,
    prepared_groups,
    quantized_groups,
    sign_string,
    squared_norm,
)
import numpy as np
from replay_hadamard_signs import walsh


CALIBRATION = (576, 8, 512)
WEIGHTS = (256, 2048, 512)


def residual(x, signs):
    """Return the binary64 activation residual in the original basis, as in score_mask."""
    if x.dtype != np.float32 or x.shape[-1:] != (512,):
        raise ValueError("expected binary32 expert inputs of width 512")
    if signs.dtype != np.int64 or signs.shape != (WIDTH,) or not (abs(signs) == 1).all():
        raise ValueError("expected a 128-entry int64 sign mask")
    if not x.size:
        return np.empty(x.shape, dtype=np.float64)
    full, groups, peak = prepared_groups(x.reshape(-1, 512), signs)
    decoded, _ = quantized_groups(groups, peak, ALPHA)
    original = walsh(decoded - full) * (signs / np.sqrt(WIDTH))
    return original.reshape(x.shape)


def _sse(x, weights, index, coef, signs):
    delta = residual(x, signs)
    routed = np.zeros((len(x), weights.shape[1]), dtype=np.float64)
    for expert in range(len(weights)):
        tokens, slots = np.nonzero(index == expert)
        if len(tokens):
            projected = delta[tokens, slots] @ weights[expert].astype(np.float64).T
            # Each token visits this expert at most once. Accumulate in expert order.
            routed[tokens] += projected * coef[tokens, slots, None]
    return float(squared_norm(routed).sum())


def fit(x, weights, index, coef):
    """Return all calibration receipts, including pilots and unbracketed trials."""
    begin = perf_counter_ns()
    for a, shape, dtype in (
        (x, CALIBRATION, np.float32),
        (weights, WEIGHTS, np.float32),
        (index, CALIBRATION[:2], np.int64),
        (coef, CALIBRATION[:2], np.float32),
    ):
        if a.shape != shape or a.dtype != dtype:
            raise ValueError(f"expected {shape} of type {dtype}")

    def run(arm, seed=None, draws=0):
        start = perf_counter_ns()
        if index.min() < 0 or index.max() >= len(weights) or (np.diff(np.sort(index)) == 0).any():
            raise ValueError("invalid or repeated expert within a token")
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
        scores = [_sse(x, weights, index, coef, s) for s in candidates]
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
    trials = {}
    for upper in range(1, CAP + 1):
        runs = []
        for j, seed in enumerate(SEEDS):
            if j % 2 == 0:
                runs.extend((run("dyadic"), run("search", seed, upper)))
            else:
                runs.extend((run("search", seed, upper), run("dyadic")))
        trials[upper] = runs
        dyadic, search = (
            median(r["total_ns"] for r in runs if r["arm"] == arm) for arm in ("dyadic", "search")
        )
        print(
            "draws",
            upper,
            "dyadic and search median ms",
            [round(t / 1e6, 1) for t in (dyadic, search)],
            flush=True,
        )
        matched = search > dyadic
        if matched:
            break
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
