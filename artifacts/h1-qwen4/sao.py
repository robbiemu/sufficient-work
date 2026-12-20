"""Test the inputs of Sao et al., Section 9. Download the pinned public code only on request."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys
from time import perf_counter_ns

import numpy as np
import scipy

from bench import digest, machine
from fetch import fetch
from select_mask import sign_text
from tables import check, paley, walsh
from wide import bounded, score

HERE = Path(__file__).resolve().parent
REV = "da2aa53827d51f6341f6449f0464020d780dd8f8"
URL = "https://raw.githubusercontent.com/piyush314/gauge-floors/" + REV + "/experiments/"
FILES = {
    "__init__.py": "c55ce61edd1f994d6a9ba94b7c02d9518648d2c3eff800afb25ee5b679ae29ed",
    "common.py": "afb387b2e9e6b9b2824d92dcb96b594004de146f8516200b4cfea66a7aa34e7c",
    "nuclear.py": "46b8ab4c7812150e44994904e19f263f88b42f612cff0c27ea9f4a32a39af644",
    "results/nuclear_summary.json": "9b1c47e63cf28899c4cf433f889a8d8639506906ea331c0c328d3a4c157006be",
    "results/nuclear_trials.csv": "00eea259b3e94a90fc313a4dae1cd13f07eab6b125a37f69fd4c737077cebe81",
    "results/nuclear_dimension_scaling.csv": "0a124c2973c8538aba4fcd4c2a147d96b96e2d0dce9579e4f93af668a8d1b16c",
    "results/nuclear_flattening.csv": "6232ec05ab774eaff7d754da650ac46c1f463a64dcd38c9315a46ae90d20a7e0",
}
FAMILIES = ("spiky", "dense_diagonal", "general_gauge")
WIDTHS = (16, 32, 64, 128, 256, 1024)


def load(base, download):
    package = base / "experiments"
    for key, pin in FILES.items():
        dest = package / key
        if download and not dest.exists():
            dest.parent.mkdir(parents=True, exist_ok=True)
            fetch(URL + key, dest)
        if digest(dest) != pin:
            raise ValueError("pinned reference mismatch " + key)
    if download:
        print("Verified the upstream inputs and source", REV)
        return
    sys.path.insert(0, str(base.resolve()))
    from experiments import common, nuclear

    for mod in (common, nuclear):
        if Path(mod.__file__).resolve() != (package / Path(mod.__file__).name).resolve():
            raise ValueError("unexpected upstream module")
    if (nuclear.BASE_SEED, nuclear.TRIALS, nuclear.DIMENSION) != (20260723, 50, 64):
        raise ValueError("protocol")
    return nuclear


def alt_table(d):
    if d == 16:
        u = walsh(8)
        v = u[[1, 0, 2, 3, 4, 5, 6, 7]]
        return np.block([[u, v], [u, -v]])
    return np.kron(paley(31), walsh(d // 32))


def inputs(n, family, d, i):
    if family == "sweep":
        stream = f"nuclear:dimension-scaling:K={d}:trial={i}"
        rng = n.stable_rng(stream)
        spectrum = np.geomspace(1, 0.15, d)
        x = n._random_stiefel(rng, 3 * d // 2, d) * np.sqrt(spectrum)
        y = (n._random_stiefel(rng, 5 * d // 4, d) * np.sqrt(spectrum)).T
        return x, y, stream, float(spectrum.sum()), 0.0
    stream = "nuclear:flattening:instance" if family == "fixed" else f"nuclear:{family}:trial:{i}"
    a, b = n._base_factors(n.stable_rng(stream), "general_gauge" if family == "fixed" else family)
    x, y = n.transformed_factors(a, b, T=n.balance_transform(a, b))
    err = float(np.linalg.norm(x @ y - a @ b) / np.linalg.norm(a @ b))
    if err > 1e-10:
        raise ArithmeticError("balancing failed")
    return x, y, stream, n.nuclear_norm(x @ y), err


def published(root):
    def rows(s):
        with (root / "experiments" / "results" / f"nuclear_{s}.csv").open() as f:
            yield from csv.DictReader(f)

    scores = {}

    def save(key, r):
        if key in scores:
            raise ArithmeticError("duplicate reference")
        scores[key] = dict(
            objective=float(r["objective_floor_ratio"]), coherence=float(r["finite_set_coherence"])
        )

    for r in rows("trials"):
        if r["experiment"] == "family" and r["method"] == "balanced_deterministic":
            save((r["family"], 64, int(r["trial"])), r)
    for r in rows("flattening"):
        if r["method"] == "deterministic_hadamard":
            save(("fixed", 64, 0), r)
    for r in rows("dimension_scaling"):
        if r["method"] == "balanced_randomized_hadamard":
            save(("sweep", int(r["K"]), int(r["trial"])), r)
    if len(scores) != 199:
        raise ArithmeticError("missing reference")
    return scores


def released(n, x, y, family, stream):
    if family == "sweep":
        k = x.shape[1]
        seed = n.stable_rng(stream + ":method:balanced_randomized_hadamard")
        w = n.randomized_hadamard_rotation(seed, k)
    else:
        w, _ = n.deterministic_hadamard_rotation(x, y)
    return np.sign(w[:, 0]).astype(np.int8)


def trial(n, key, pub, tables):
    family, d, i = key
    start = perf_counter_ns()
    x, y, stream, nuclear, err = inputs(n, *key)
    bank = np.vstack((x, y.T))
    ref = x @ y
    loaded = perf_counter_ns()
    limit = float(2 * np.log(4 * bank.size))

    def evaluate(a, s):
        u, v, c = score(a, bank, len(x), s)
        rel = float(np.linalg.norm(u @ v - ref) / np.linalg.norm(ref))
        metrics = n.leading_metrics(u, v, output_nuclear=nuclear)
        if rel > 1e-10 or metrics["objective_floor_ratio"] < 1 - 1e-9:
            raise ArithmeticError("rotation invariant")
        return dict(coherence=c, objective=metrics["objective_floor_ratio"], error=rel)

    method = released(n, x, y, family, stream)
    baseline = evaluate(tables["walsh"], method)
    comparison = max(abs(baseline[k] / v - 1) for k, v in pub.items())
    measured = {}
    for name, a in tables.items():
        s, run = bounded(a, bank)
        app = perf_counter_ns()
        vals = evaluate(a, s)
        if run["passed"] and vals["coherence"] > limit:
            raise ValueError("certificate disagreement")
        measured[name] = dict(run=run, **vals, apply_and_compare_ns=perf_counter_ns() - app)
    return dict(
        family=family,
        d=d,
        trial=i,
        stream=stream,
        shape=[len(x), d, y.shape[1]],
        bank=sha256(bank.tobytes()).hexdigest(),
        loaded_ns=loaded - start,
        balance_error=err,
        limit2=limit,
        published=pub,
        baseline=baseline,
        baseline_mask=sign_text(method),
        max_reference_relative_change=comparison,
        measured=measured,
    )


def timing(n):
    x, y, _, _, _ = inputs(n, "fixed", 64, 0)
    methods = ["public", "packed", "dense", "random"]

    def run(method, j):
        begin = perf_counter_ns()
        if method == "public":
            w, c = n.deterministic_hadamard_rotation(x, y)
            s = np.sign(w[:, 0]).astype(np.int8)
            co = c["coherence"]
            receipt = None
        else:
            h = np.sign(n.normalized_hadamard(64)).astype(np.int8)
            bank = np.vstack((x, y.T))
            if method == "random":
                s = (1 - 2 * np.random.default_rng(104729 + j).integers(2, size=64)).astype(np.int8)
                receipt = None
            else:
                s, receipt = bounded(h, bank, method)
            _, _, co = score(h, bank, len(x), s)
        passed = bool(co <= 2 * np.log(4 * 128 * 64) and (receipt is None or receipt["passed"]))
        return dict(
            method=method,
            total_ns=perf_counter_ns() - begin,
            mask=sign_text(s),
            coherence=co,
            passed=passed,
            selector=receipt,
        )

    warmup = [run(k, 0) for k in methods]
    rows = []
    for j in range(8):
        i = j % len(methods)
        rows.append([run(k, j + 1) for k in methods[i:] + methods[:i]])
    clocks = {
        k: median(r["total_ns"] for group in rows for r in group if r["method"] == k) for k in methods
    }
    return dict(warmup=warmup, rounds=rows, median_ns=clocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    n = load(args.upstream, args.download)
    if args.download:
        return

    if not args.output or args.output.exists():
        parser.error("choose a fresh receipt path")
    start = perf_counter_ns()
    pub = published(args.upstream)
    tables = {d: {"walsh": walsh(d), "other": alt_table(d)} for d in WIDTHS}
    info = {d: {k: check(a) for k, a in h.items()} for d, h in tables.items()}
    setup = perf_counter_ns()
    clock = timing(n)
    print("fixed warm median ms", {k: v / 1e6 for k, v in clock["median_ns"].items()}, flush=True)
    keys = [("fixed", 64, 0)]
    keys += [(family, 64, j) for family in FAMILIES for j in range(50)]
    keys += [("sweep", d, j) for d in WIDTHS for j in range(8)]
    trials = []
    for idx, key in enumerate(keys):
        row = trial(n, key, pub[key], tables[key[1]])
        trials.append(row)
        if idx % 25 == 0 or key[1] > 256:
            print(
                key,
                row["max_reference_relative_change"],
                "verified",
                [v["run"]["passed"] for v in row["measured"].values()],
                flush=True,
            )
    sources = [
        "sao.py",
        "wide.py",
        "benchmark.md",
        "select_mask.py",
        "bench.py",
        "tables.py",
        "fetch.py",
    ]
    result = dict(
        machine=machine(),
        scipy=scipy.__version__,
        revision=REV,
        pins=FILES,
        sources={k: digest(HERE / k) for k in sources},
        setup_ns=setup - start,
        elapsed_ns=perf_counter_ns() - start,
        tables=info,
        timing=clock,
        runs=trials,
    )
    with args.output.open("x") as f:
        json.dump(result, f, allow_nan=False, separators=(",", ":"))
        f.write("\n")
    print(digest(args.output), len(trials), flush=True)


if __name__ == "__main__":
    main()
