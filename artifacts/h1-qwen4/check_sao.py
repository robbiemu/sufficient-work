"""Replay the 199 selected Sao instances and check the fixed-instance timing receipt.

python check_sao.py upstream sao.json saoaudit.json

Use the same BLAS and numerical packages for byte-identical factors. Use
the released generators and public selector, without importing sao or wide.
Only recorded timing decisions and accounting are checked, with no retiming.
"""

import argparse
import csv
import json
import math
import sys
from hashlib import sha256
from pathlib import Path
from statistics import median

from check_banks import digest, require, signs
from check_wide import audit_bank, timing as check_times
import numpy as np
import scipy
from scipy.linalg import hadamard

HERE = Path(__file__).resolve().parent
REVISION = "da2aa53827d51f6341f6449f0464020d780dd8f8"
# Code hashes from the revision, output hashes from experiments/results/nuclear_manifest.json.
PINS = {
    "__init__.py": "c55ce61edd1f994d6a9ba94b7c02d9518648d2c3eff800afb25ee5b679ae29ed",
    "common.py": "afb387b2e9e6b9b2824d92dcb96b594004de146f8516200b4cfea66a7aa34e7c",
    "nuclear.py": "46b8ab4c7812150e44994904e19f263f88b42f612cff0c27ea9f4a32a39af644",
    "results/nuclear_summary.json": "9b1c47e63cf28899c4cf433f889a8d8639506906ea331c0c328d3a4c157006be",
    "results/nuclear_trials.csv": "00eea259b3e94a90fc313a4dae1cd13f07eab6b125a37f69fd4c737077cebe81",
    "results/nuclear_dimension_scaling.csv": (
        "0a124c2973c8538aba4fcd4c2a147d96b96e2d0dce9579e4f93af668a8d1b16c"
    ),
    "results/nuclear_flattening.csv": "6232ec05ab774eaff7d754da650ac46c1f463a64dcd38c9315a46ae90d20a7e0",
}
WIDTHS = (16, 32, 64, 128, 256, 1024)
SQUARE = ("spiky", "dense_diagonal", "general_gauge")
TABLES = ("walsh", "other")
METRICS = ("objective", "coherence")


def upstream(root, data):
    require(data["revision"] == REVISION and data["pins"] == PINS, "release")
    for file, pin in PINS.items():
        require(digest(root / "experiments" / file) == pin, file)
    files = ("sao.py", "wide.py", "benchmark.md", "select_mask.py", "bench.py", "tables.py", "fetch.py")
    require(data["sources"] == {k: digest(HERE / k) for k in files}, "measured sources")
    require(
        data["sources"]["sao.py"] == "2a61237abd3ff8d841ceddd97edb8d92d8b7483aec2d59871c17dafacf116553",
        "measured revision",
    )
    sys.path.insert(0, str(root))
    from experiments import common, nuclear

    sys.path.pop(0)
    for module in common, nuclear:
        file = Path(module.__file__).resolve()
        require(file == root / "experiments" / file.name, "imported generator")
    require(
        nuclear.BASE_SEED == 20260723
        and nuclear.DIMENSION == 64
        and nuclear.TRIALS == 50
        and nuclear.DIMENSION_SCALING_DIMENSIONS == WIDTHS
        and nuclear.DIMENSION_SCALING_TRIALS == 8,
        "upstream protocol",
    )
    return nuclear


def panel(root):
    def records(file, experiment, method):
        with (root / "experiments" / "results" / f"nuclear_{file}.csv").open() as source:
            for row in csv.DictReader(source):
                if (row["experiment"], row["method"]) == (experiment, method):
                    yield row

    rows = {}

    def add(key, r):
        require(key not in rows, "duplicate trial")
        rows[key] = dict(
            objective=float(r["objective_floor_ratio"]), coherence=float(r["finite_set_coherence"])
        )

    for r in records("flattening", "flattening", "deterministic_hadamard"):
        add(("fixed", 64, int(r["draw"])), r)
    for r in records("trials", "family", "balanced_deterministic"):
        require(r["bits_a"] == r["bits_b"] == "4", "equal bit depth")
        add((r["family"], int(r["K"]), int(r["trial"])), r)
    for r in records("dimension_scaling", "dimension_scaling", "balanced_randomized_hadamard"):
        d = int(r["K"])
        require((int(r["m"]), int(r["n"])) == (3 * d // 2, 5 * d // 4), "CSV dimensions")
        add(("sweep", d, int(r["trial"])), r)
    keys = [("fixed", 64, 0)] + [(f, 64, i) for f in SQUARE for i in range(50)]
    keys.extend(("sweep", d, i) for d in WIDTHS for i in range(8))
    require(len(rows) == 199 and set(keys) == rows.keys(), "published trial coverage")
    return rows, keys


def tables(info):
    require(set(info) == set(map(str, WIDTHS)), "table widths")
    result = {}
    p = np.ones((32, 32), np.int8)
    p[1:, 1:] = [[1 if pow(i - j, 15, 31) == 1 else -1 for j in range(31)] for i in range(31)]
    for d in WIDTHS:
        w = hadamard(d, dtype=np.int8)
        if d == 16:
            other = w.copy()
            other[[0, 1, 8, 9], 8:] = w[[1, 0, 9, 8], 8:]
        else:
            q = d // 32
            i = np.arange(d)
            other = p[np.ix_(i // q, i // q)] * w[np.ix_(i % q, i % q)]
        result[d] = dict(walsh=w, other=other)
        stamps = info[str(d)]
        require(stamps.keys() == result[d].keys(), "both supplied tables")
        for name, h in result[d].items():
            a = h.astype(float)
            require((abs(h) == 1).all() and np.array_equal(a.T @ a, d * np.eye(d)), "column Gram")
            bits = h != h[:1]
            bits ^= bits[:, :1].copy()
            rank = 0
            for col in bits.T:
                candidates = np.flatnonzero(col[rank:]) + rank
                if candidates.size:
                    j = candidates[0]
                    bits[[rank, j]] = bits[[j, rank]]
                    bits[np.flatnonzero(col[rank + 1 :]) + rank + 1] ^= bits[rank]
                    rank += 1
            require(
                stamps[name] == dict(sha256=sha256(h.tobytes()).hexdigest(), rank=rank), "table identity"
            )
        require(stamps["walsh"]["rank"] == d.bit_length() - 1 < stamps["other"]["rank"], "ranks")
    return result


def close(a, b, message):
    require(math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-14), (message, a, b))


def rng(label):
    key = sha256(f"20260723:{label}".encode()).digest()
    return np.random.Generator(np.random.PCG64(int.from_bytes(key[:8], "little")))


def factors(n, key, row):
    family, d, i = key
    spectrum = np.geomspace(1.0, 0.15, d)
    if family == "sweep":
        label = f"nuclear:dimension-scaling:K={d}:trial={i}"
        g = rng(label)
        left = n._random_stiefel(g, 3 * d // 2, d)
        right = n._random_stiefel(g, 5 * d // 4, d)
        x = left * np.sqrt(spectrum)[None, :]
        y = np.sqrt(spectrum)[:, None] * right.T
        w = n.randomized_hadamard_rotation(rng(label + ":method:balanced_randomized_hadamard"), d)
        balance = 0.0
    else:
        label = "nuclear:flattening:instance" if family == "fixed" else f"nuclear:{family}:trial:{i}"
        a, b = n._base_factors(rng(label), "general_gauge" if family == "fixed" else family)
        transform = n.balance_transform(a, b)
        x, y = a @ transform, np.linalg.solve(transform, b)
        balance = float(np.linalg.norm(x @ y - a @ b) / np.linalg.norm(a @ b))
        w, certificate = n.deterministic_hadamard_rotation(x, y)
        close(certificate["coherence"], row["baseline"]["coherence"], "public certificate")
        close(certificate["coherence_bound"], row["limit2"], "public bound")
    bank = np.ascontiguousarray(np.concatenate((x, y.T)))
    require(label == row["stream"] and row["shape"] == [len(x), d, y.shape[1]], "factor layout")
    require(bank.dtype == np.float64 and sha256(bank).hexdigest() == row["bank"], "factor bytes")
    require(np.isfinite(bank).all() and (abs(bank).max(axis=1) > 0).all(), "nonzero finite rows")
    require(d <= len(bank) and 3 * math.ceil(len(bank) / d) <= 16, "bounded selector regime")
    require(balance == row["balance_error"] and balance <= 1e-10, "balance product")
    gram = float(np.linalg.norm(x.T @ x - y @ y.T) / np.linalg.norm(spectrum))
    require(gram <= 1e-5, "Gram balance")
    product = x @ y
    # Verify all singular values, including the rectangular null dimensions.
    values = np.linalg.svd(product, compute_uv=False)
    require(
        np.allclose(values, np.pad(spectrum, (0, len(values) - d)), atol=1e-11, rtol=1e-11), "spectrum"
    )
    return bank, len(x), w, product, float(values.sum()), gram


def rotation(h, mask):
    d = len(h)
    require(len(mask) == d and set(mask) <= {"+", "-"}, "signs")
    return signs(mask)[:, None] * h.T / math.sqrt(d)


def metrics(bank, split, w, product, nuclear, rec):
    d = bank.shape[1]
    u, v = bank[:split] @ w, w.T @ bank[split:].T
    peak_sq = np.r_[np.max(abs(u), axis=1), np.max(abs(v), axis=0)] ** 2
    peak2 = float(d * np.max(peak_sq / np.einsum("ij,ij->i", bank, bank)))
    # Equal-bit noise constants cancel. Rebuild the range objective from both factors.
    ranges = [peak_sq[:split].sum(), peak_sq[split:].sum()]
    ratio = float(d * np.dot(ranges, [np.vdot(v, v), np.vdot(u, u)]) / (2 * nuclear**2))
    residual = float(np.linalg.norm(u @ v - product) / np.linalg.norm(product))
    require(ratio >= 1 - 1e-10 and 0 <= rec["error"] < 1e-10 and residual < 1e-10, "floor or product")
    close(peak2, rec["coherence"], "peak")
    close(ratio, rec["objective"], "objective")
    close(residual, rec["error"], "product")
    return peak2, ratio, residual


def timing(clock, bank, h, row):
    methods = ["public", "packed", "dense", "random"]
    times = {k: [] for k in methods}
    require(len(clock["rounds"]) == 8, "timing coverage")
    ref = row["measured"]["walsh"]["run"]
    total = 0
    for j, group in enumerate([clock["warmup"], *clock["rounds"]]):
        start = max(0, j - 1) % 4
        for name, rec in zip(methods[start:] + methods[:start], group, strict=True):
            elapsed, run = rec["total_ns"], rec["selector"]
            require(rec["method"] == name and elapsed > 0, "timing order")
            total += elapsed
            if name in ("packed", "dense"):
                check_times(run)
                require(run["method"] == name and run["total_ns"] < elapsed, "nested timer")
                for field in ("params", "attempts", "exact", "passed"):
                    require(run[field] == ref[field], "warm and panel decisions")
                mask = ref["attempts"][-1]["mask"]
            else:
                require(run is None, "unexpected integer certificate")
                mask = row["baseline_mask"]
                if name == "random":
                    words = np.random.PCG64(104729 + j).random_raw(32).astype("<u8").view("<u4")
                    mask = "".join("+-"[v] for v in words >> 31)
            require(rec["mask"] == mask, "warm mask")
            z = bank @ rotation(h, mask)
            peak2 = float(64 * (np.max(abs(z), axis=1) ** 2 / np.sum(bank**2, axis=1)).max())
            close(peak2, rec["coherence"], "warm coherence")
            passed = peak2 <= row["limit2"] and (run is None or run["passed"])
            require(rec["passed"] is passed, "warm pass")
            if j:
                times[name].append(elapsed)
    medians = {name: median(v) for name, v in times.items()}
    require(clock["median_ns"] == medians, "timing medians")
    return medians, total


def summary(rows):
    report = {}
    for row in rows:
        key = f"{row['family']}-{row['d']}"
        report.setdefault(key, []).append(row)
    for key, group in report.items():
        result = dict(n=len(group), limit2=group[0]["limit2"])
        for name in ("published", "baseline", *TABLES):
            vals = [r[name] if name in r else r["measured"][name] for r in group]
            result[name] = dict(
                median_objective=median(v["objective"] for v in vals),
                median_peak2=median(v["coherence"] for v in vals),
                max_peak2=max(v["coherence"] for v in vals),
            )
        report[key] = result
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.receipt.read_bytes())
    root = args.upstream.resolve()
    n = upstream(root, data)
    published, keys = panel(root)
    supplied = tables(data["tables"])
    machine = data["machine"]
    require(len(machine["core"]) == 1 and machine["pools"], "CPU")
    require(all(p["num_threads"] == 1 for p in machine["pools"]), "threads")
    require(np.__version__ == machine["numpy"] and scipy.__version__ == data["scipy"], "packages")

    costs = [data["setup_ns"]]
    passed = dict.fromkeys(TABLES, 0)
    drift = {k: {} for k in METRICS}
    repairs, misses = {}, {}
    max_gram = max_error = 0.0
    for key, row in zip(keys, data["runs"], strict=True):
        require(key == (row["family"], row["d"], row["trial"]), "receipt coverage")
        require(row["published"] == published[key], "CSV values")
        require(set(row["measured"]) == set(TABLES), "missing table")
        bank, split, w, product, nuclear, gram = factors(n, key, row)
        label = row["stream"]
        max_gram = max(max_gram, gram)
        costs.append(row["loaded_ns"])
        hs = supplied[row["d"]]
        require(np.array_equal(w, rotation(hs["walsh"], row["baseline_mask"])), "released rotation")
        peak2, _, residual = metrics(bank, split, w, product, nuclear, row["baseline"])
        max_error = max(max_error, residual)
        close(2 * math.log(4 * bank.size), row["limit2"], "threshold")
        if peak2 > row["limit2"]:
            require(row["family"] == "sweep", "deterministic baseline failed")
            misses[label] = peak2
        for k in METRICS:
            drift[k][label] = abs(row["baseline"][k] / published[key][k] - 1)
        delta = max(drift[k][label] for k in METRICS)
        require(delta == row["max_reference_relative_change"] and delta <= 5e-10, "CSV drift")
        for name, h in hs.items():
            rec = row["measured"][name]
            run = rec["run"]
            require(run["method"] == "packed", "panel selection")
            costs.extend((run["total_ns"], rec["apply_and_compare_ns"]))
            audit = audit_bank(h, bank, run)
            close(audit["limit2"], row["limit2"], "exact threshold")
            mask = run["attempts"][-1]["mask"]
            peak2, _, residual = metrics(bank, split, rotation(h, mask), product, nuclear, rec)
            close(audit["peak2"], peak2, "exact original peak")
            max_error = max(max_error, residual)
            passed[name] += int(audit["passed"])
            if len(audit["attempts"]) > 1:
                repairs[f"{label}/{name}"] = audit
        if key[0] == "fixed":
            medians, total = timing(data["timing"], bank, hs["walsh"], row)
            costs.append(total)
        if key[2] == 0 or key[1] == 1024:
            print(label, "checked", flush=True)

    require(min(costs) > 0 and sum(costs) <= data["elapsed_ns"], "timing accounting")
    report = dict(
        receipt=digest(args.receipt),
        sources={k: digest(HERE / k) for k in ("check_sao.py", "check_wide.py", "check_banks.py")},
        revision=REVISION,
        numpy=np.__version__,
        scipy=scipy.__version__,
        instances=len(keys),
        passed=passed,
        repairs=repairs,
        baseline_above_limit=misses,
        median_ns=medians,
        max_csv_relative_change={
            k: dict(stream=max(v, key=v.get), change=max(v.values())) for k, v in drift.items()
        },
        max_relative_gram_difference=max_gram,
        max_relative_product_error=max_error,
        groups=summary(data["runs"]),
    )
    with args.output.open("x") as out:
        json.dump(report, out, allow_nan=False, indent=2)
        out.write("\n")
    print(digest(args.output), passed, flush=True)


if __name__ == "__main__":
    main()
