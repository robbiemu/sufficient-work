"""Run from the checkout root. Require the pre-registered plan and a completed capture."""

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import sys
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import gmpy2
import numpy as np
from threadpoolctl import threadpool_info

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from replay_hadamard_practical import quantized_groups
from select_mask import LIB, load_greedy, select
from tables import check, examples

HERE = Path(__file__).resolve().parent
METHODS = ("packed", "dense", "greedy", "random", "random_dense")
DOMAINS = ("news", "docs", "c")
D = 512


def digest(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pins():
    files = [
        "plan.md",
        "bench.py",
        "tables.py",
        "select_mask.py",
        "greedy.cpp",
        "controls.py",
        "fallback.md",
        "greedy_ref.py",
        "capture.py",
        "fetch.py",
        "parents.py",
    ]
    src = {key: digest(HERE / key) for key in files}
    src["replay_hadamard_practical.py"] = digest(
        HERE.parents[1] / "scripts/replay_hadamard_practical.py"
    )
    return src


def machine():
    pools = [
        {k: v[k] for k in ("internal_api", "num_threads", "version", "architecture") if k in v}
        for v in threadpool_info()
    ]
    if not pools or any(p["num_threads"] != 1 for p in pools) or len(os.sched_getaffinity(0)) != 1:
        raise RuntimeError("run on one pinned CPU core with single-threaded BLAS")
    return dict(
        arch=platform.machine(),
        core=sorted(os.sched_getaffinity(0)),
        python=platform.python_version(),
        numpy=np.__version__,
        gmpy2=gmpy2.version(),
        gmp=gmpy2.mp_version(),
        pools=pools,
    )


def data(root):
    meta = json.loads((root / "capture.json").read_text())

    def read(name, shape):
        path = root / (name + ".npy")
        if digest(path) != meta["outputs"][path.name]["sha256"]:
            raise ArithmeticError("capture has changed")
        v = np.load(path, allow_pickle=False)
        if v.dtype != np.float32 or v.shape != shape or not np.isfinite(v).all():
            raise ValueError(name)
        return v

    x = read("x", (480, 12, D))
    return x[:48].reshape(-1, D), read("w", (2048, D)), dict(zip(DOMAINS, x[48:].reshape(3, 1728, D)))


def signs(row):
    return np.array([1 if v == "+" else -1 for v in row["attempts"][-1]["signs"]], np.int8)


def signature(run):
    return [{k: v for k, v in a.items() if k != "query_ns"} for a in run["attempts"]]


def benchmark(h, bank, func):
    first = {k: select(h, bank, func, k) for k in METHODS}
    trials = []
    for j in range(len(METHODS)):
        runs = []
        for k in METHODS[j:] + METHODS[:j]:
            run = select(h, bank, func, k)
            if signature(run) != signature(first[k]):
                raise ArithmeticError("a deterministic decision changed")
            runs.append(run)
        trials.append(runs)
        print("round", j, [(r["method"], round(1e-6 * r["total_ns"], 1)) for r in runs], flush=True)
    for a, b in (("packed", "dense"), ("random", "random_dense")):
        if signature(first[a]) != signature(first[b]):
            raise ArithmeticError("packed and dense disagree")
    return dict(
        first=first,
        trials=trials,
        median_ns={
            k: median(r["total_ns"] for rows in trials for r in rows if r["method"] == k)
            for k in METHODS
        },
    )


def crest(y, x):
    # Unscaled sums. Independent of rounded input and packed arithmetic.
    norm = np.sqrt(np.sum(x * x, axis=1))
    p = np.abs(y).max(axis=1)
    return p / np.where(norm == 0, 1, norm)


def encode(y):
    z = y.astype(np.float32)
    return quantized_groups(z, np.abs(z).max(axis=1, keepdims=True), 0.90)[0]


def error(y, ref):
    diff = np.sum((y - ref) ** 2, axis=1)
    energy = np.sum(ref**2, axis=1)
    if not np.all(energy > 0):
        raise ArithmeticError("undefined output criterion")
    token = diff / energy
    return dict(
        nmse=float(diff.sum() / energy.sum()),
        p99=float(np.sort(token)[math.ceil(0.99 * len(diff)) - 1]),
        maximum=float(token.max()),
    )


def product(h, x, w, s, ref):
    now = perf_counter_ns()
    # A (T,512) times (512,2048) product, weights stored transposed.
    transform = (h.astype(np.float64) * s).T
    a, b = x @ transform, w @ transform
    rotate = perf_counter_ns()
    ac, bc = crest(a, x), crest(b, w)
    a /= math.sqrt(D)
    b /= math.sqrt(D)
    exact = a @ b.T
    max_abs = float(np.max(np.abs(exact - ref)))
    rel = float(np.sqrt(np.sum((exact - ref) ** 2) / np.sum(ref**2)))
    if not (rel < 1e-11 and max_abs < 1e-10 * max(1, np.abs(ref).max())):
        raise ArithmeticError("full-precision product was not preserved")
    start = perf_counter_ns()
    ca, cb = encode(a), encode(b)
    rounded = perf_counter_ns()
    a4 = ca @ b.T
    a4w4 = ca @ cb.T
    finish = perf_counter_ns()
    return dict(
        rotate_unscaled_ns=rotate - now,
        encode_ns=rounded - start,
        two_products_ns=finish - rounded,
        peak_x=float(ac.max()),
        peak_w=float(bc.max()),
        max_abs=max_abs,
        rel_l2=rel,
        a4=error(a4, ref),
        a4w4=error(a4w4, ref),
    )


def assess(h, cal, w, fresh, func, name):
    begin = perf_counter_ns()
    info = check(h)
    checked = perf_counter_ns()
    bank = np.concatenate((cal, w))
    combined = perf_counter_ns()
    print(name, info["rank"], "starting", flush=True)
    timing = benchmark(h, bank, func)
    print(name, "median ms", {k: round(v / 1e6, 2) for k, v in timing["median_ns"].items()}, flush=True)
    frozen = signs(timing["first"]["packed"])
    limit = math.sqrt(2 * math.log(4 * len(bank) * D))
    rows = {}
    w64 = w.astype(np.float64)
    for label, x in {"cal": cal, "one": cal[:1], **fresh}.items():
        joined = np.concatenate((x, w))
        if label == "cal":
            select_run, random_run = (timing["first"][k] for k in ("packed", "random"))
        else:
            select_run = select(h, joined, func)
            random_run = select(h, joined, func, "random")
        references = {
            "selected": signs(select_run),
            "plain": np.ones(D, np.int8),
            "random": signs(random_run),
            "frozen": frozen,
        }
        if label == "cal":
            references["greedy"] = signs(timing["first"]["greedy"])
        x64 = x.astype(np.float64)
        ref = x64 @ w64.T
        scores = {k: product(h, x64, w64, s, ref) for k, s in references.items()}
        selected = scores["selected"]
        achieved = max(selected["peak_x"], selected["peak_w"])
        if achieved > math.sqrt(2 * math.log(4 * D * len(joined))):
            raise ArithmeticError("peak failure on unrounded inputs")
        ratios = crest(x64 @ (h * frozen).astype(np.float64).T, x64)
        missed = np.flatnonzero(ratios > limit)
        rows[label] = dict(
            selected=select_run,
            random=random_run,
            products=scores,
            above_cal_limit=missed.tolist(),
            cal_limit=limit,
        )
        print(
            name,
            label,
            "passes",
            len(select_run["attempts"]),
            "peak",
            round(achieved, 5),
            "frozen misses",
            len(missed),
            flush=True,
        )
    activations = {}
    for m in (1, 512, 576):
        run = select(h, cal[:m], func)
        x64 = cal[:m].astype(np.float64)
        ratios = crest(x64 @ (h * signs(run)).astype(np.float64).T, x64)
        if ratios.max() > math.sqrt(2 * math.log(4 * D * m)):
            raise ArithmeticError("peak failure on activations")
        activations[m] = dict(peak=float(ratios.max()), selected=run)
    return dict(
        info=info,
        validate_ns=checked - begin,
        join_ns=combined - checked,
        timing=timing,
        banks=rows,
        activations=activations,
        elapsed_ns=perf_counter_ns() - begin,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("name", choices=["walsh", "paley", "mixed", "aligned"])
    args = parser.parse_args()
    if args.out.exists():
        parser.error("use a fresh output path")
    env = machine()
    begin = perf_counter_ns()
    func = load_greedy()
    loaded = perf_counter_ns()
    cal, w, fresh = data(args.capture)
    prepared = perf_counter_ns()
    tables = examples(cal[0])
    generated = perf_counter_ns()
    result = assess(tables[args.name], cal, w, fresh, func, args.name)
    record = dict(
        name=args.name,
        machine=env,
        sources=pins(),
        lib=digest(LIB),
        capture=digest(args.capture / "capture.json"),
        load_lib_ns=loaded - begin,
        read_ns=prepared - loaded,
        generate_all_ns=generated - prepared,
        max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        **result,
    )
    with args.out.open("x") as f:
        json.dump(record, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print(digest(args.out))


if __name__ == "__main__":
    main()
