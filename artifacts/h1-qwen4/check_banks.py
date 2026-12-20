"""Independently check the four supplied-table runs on the captured FP32 rows.

python check_banks.py CAPTURE_DIR EVIDENCE_DIR bankcheck.json

Only NumPy is required. Timing checks cover recorded decisions, ordering,
accounting and medians. The checker does not measure selection speed.
"""

import argparse
import hashlib
import json
import math
import os
from decimal import Decimal, localcontext
from pathlib import Path
from statistics import median

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")

import numpy as np

D = 512
METHODS = ["packed", "dense", "greedy", "random", "random_dense"]
PLAIN = "+" * D
TOL = 1e-11


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def arrays(first):
    i = np.arange(D)
    parity = np.array([(-1) ** j.bit_count() for j in range(D)], dtype=np.int8)
    walsh = parity[np.bitwise_and.outer(i, i)]
    p = np.ones((128, 128), np.int8)
    p[1:, 1:] = [[1 if pow(i - j, 63, 127) == 1 else -1 for j in range(127)] for i in range(127)]
    paley = p[np.ix_(i // 4, i // 4)] * walsh[np.ix_(i % 4, i % 4)]
    rng = np.random.Generator(np.random.PCG64(26095641))

    def permute(a):
        n = len(a)
        b = a[np.ix_(rng.permutation(n), rng.permutation(n))]
        b[:, rng.integers(2, size=n, dtype=np.int8) == 1] *= -1
        return b

    def double(a, b):
        a, b = permute(a), permute(b)
        return np.c_[np.r_[a, a], np.r_[b, -b]]

    mixed = permute(double(double(p, walsh[:128, :128]), double(p, p)))
    aligned = mixed.copy()
    aligned[:, (mixed[0] < 0) != (first < 0)] *= -1
    return dict(walsh=walsh, paley=paley, mixed=mixed, aligned=aligned)


def validate(h, info):
    require(hashlib.sha256(h.tobytes()).hexdigest() == info["sha256"], "table bytes")
    a = h.astype(float)
    require((abs(h) == 1).all() and np.array_equal(a.T @ a, D * np.eye(D)), "column Gram")
    bits = h != h[:1]
    bits = bits != bits[:, :1]
    rank = 0
    for col in bits.T:
        pivots = np.flatnonzero(col[rank:])
        if len(pivots):
            j = rank + pivots[0]
            bits[[rank, j]] = bits[[j, rank]]
            bits[np.flatnonzero(col[rank + 1 :]) + rank + 1] ^= bits[rank]
            rank += 1
    require(rank == info["rank"], "dephased binary rank")
    return a


def prepare(x):
    with localcontext() as ctx:
        ctx.prec = 60
        lam = (2 * Decimal(4 * x.size).ln()).sqrt()
        q = math.ceil(32 * D * (1 + lam))
        limit, beta = int(q * lam), int(4096 * lam)
        for y in (32 * D * (1 + lam), q * lam, 4096 * lam):
            require(abs(y - round(y)) > Decimal("1e-40"), "ambiguous integer threshold")
    # All binary32 values scale to exact integers in binary64. Check every
    # magnitude by integer square root after exact division of squared values.
    r = np.zeros(x.shape, dtype=np.int64)
    for i, row in enumerate(np.ldexp(x, 149)):
        v = list(map(int, row.tolist()))
        e = sum(z * z for z in v)
        if e:
            r[i] = [(-1 if z < 0 else 1) * math.isqrt((q * z) ** 2 // e) for z in v]
    require((r * r).sum(1).max() <= q**2 and D * q < 2**53, "integer dot bound")
    return x, r, float(lam), dict(m=len(x), d=D, q=q, limit=limit, beta=beta)


def coordinates(h, r, params):
    # Compute coefficients with Python integers. The sum of weights stays
    # below 2*m*d*(8192+d), so scores and updates fit signed 64-bit arithmetic.
    base = 8192
    denom = 4096 * params["q"]
    values, inverse = np.unique(r, return_inverse=True)
    coeff = []
    for z in values.tolist():
        num = abs(z) * params["beta"]
        k = 3 * base * num * denom // (3 * denom**2 + num**2)
        coeff.append(-k if z < 0 else k)
    coeff = np.array(coeff, dtype=np.int64)[inverse].reshape(r.shape)
    plus = np.full(r.shape, base, np.int64)
    minus = plus.copy()
    out = []
    for col, k in zip(h.astype(np.int64).T, coeff.T):
        delta = np.outer(k, col)
        neg = ((plus - minus) * delta).sum() > 0
        out.append("-" if neg else "+")
        if neg:
            delta *= -1
        plus = (plus * (base + delta) + base - 1) >> 13
        minus = (minus * (base - delta) + base - 1) >> 13
    return "".join(out)


def signs(mask):
    return np.where(np.frombuffer(mask.encode(), "u1") == ord("+"), 1, -1)


def attempts(h, r, params, method):
    expected, active = [], []
    if method == "random":
        words = np.random.PCG64(104729).random_raw(D // 2).astype("<u8").view("<u4")
        kind, mask = "single", "".join("+-"[v] for v in words >> 31)
    elif method == "greedy":
        kind, mask = "full", coordinates(h, r, params)
    else:
        kind, mask = "plain", PLAIN
    while True:
        # Every partial sum is an integer of magnitude at most D*q.
        peaks = abs(h @ (r * signs(mask)).T).max(axis=0)
        bad = np.flatnonzero(peaks + D > params["limit"]).tolist()
        require(not set(active).intersection(bad), "protected row failed")
        expected.append(
            dict(kind=kind, signs=mask, active=active, peak=int(peaks.max()), failures=len(bad))
        )
        if not bad or method == "random":
            return expected
        require(method == "packed" and len(expected) <= 3, "full pass failed or fallback needed")
        active = active + bad[: math.ceil(len(r) / D)]
        kind, mask = "repair", coordinates(h, r[active], params)


def verify_run(run, method, params, expected):
    ref = expected[{"dense": "packed", "random_dense": "random"}.get(method, method)]
    fields = dict(**params, method=method, fallback=False, passed=ref[-1]["failures"] == 0)
    require(all(run[k] == v for k, v in fields.items()), "scale or verdict")
    actual = [{k: v for k, v in row.items() if k != "query_ns"} for row in run["attempts"]]
    require(actual == ref, f"{method} mask, protected rows, integer peak or failure count")
    costs = [run["prepare_ns"], run["setup_ns"], *(a["query_ns"] for a in run["attempts"])]
    require(min(costs) > 0 and sum(costs) <= run["total_ns"], "timing accounting")


def timing(data, params, expected):
    t = data["timing"]
    require(len(t["trials"]) == len(METHODS) and set(t["first"]) == set(METHODS), "trial coverage")
    for k in METHODS:
        verify_run(t["first"][k], k, params, expected)
    totals = {k: [] for k in METHODS}
    for i, rows in enumerate(t["trials"]):
        for k, run in zip(METHODS[i:] + METHODS[:i], rows, strict=True):
            verify_run(run, k, params, expected)
            totals[k].append(run["total_ns"])
    med = {k: median(v) for k, v in totals.items()}
    require(med == t["median_ns"], "warm medians")
    return med


def encode(y):
    fp = y.astype("f4")
    step = abs(fp).max(1) * np.float32(0.90 / 7)
    require((step > 0).all() and np.isfinite(1 / step).all(), "unexpected tiny or zero group")
    symbols = np.rint(fp * np.reciprocal(step[:, None])).clip(-7, 7)
    return symbols.astype(float) * step[:, None]


def energy(a):
    return np.einsum("ij,ij->i", a, a)


def product(h, x, w, mask, ref):
    s = signs(mask)
    a, b = (x * s) @ h.T, (w * s) @ h.T
    cx = abs(a).max(1) / np.sqrt(energy(x))
    cw = abs(b).max(1) / np.sqrt(energy(w))
    a, b = a / math.sqrt(D), b / math.sqrt(D)
    e = energy(ref)
    require((e > 0).all(), "undefined output error")
    diff = a @ b.T - ref
    rel = math.sqrt(energy(diff).sum() / e.sum())
    maximum = float(abs(diff).max())
    ca = encode(a)
    scores = [cx.max(), cw.max()]
    for weights in (b, encode(b)):
        err = energy(ca @ weights.T - ref)
        ratios = np.sort(err / e)
        scores.extend((math.fsum(err) / math.fsum(e), ratios[(99 * len(e) - 1) // 100], ratios[-1]))
    return scores, cx, rel, maximum


def products(h, x, w, masks, row, cal_limit, report):
    ref = x @ w.T
    cache = {}
    require(set(masks) == set(row["products"]), "product coverage")
    for k, mask in masks.items():
        if mask not in cache:
            cache[mask] = product(h, x, w, mask, ref)
        values, cx, rel, maximum = cache[mask]
        p = row["products"][k]
        require(max(rel, p["rel_l2"]) < TOL, "uncoded product relative error")
        require(max(maximum, p["max_abs"]) < 1e-10 * max(1, abs(ref).max()), "uncoded product max")
        target = [p["peak_x"], p["peak_w"]]
        for code in ("a4", "a4w4"):
            target.extend(p[code][field] for field in ("nmse", "p99", "maximum"))
        delta = float(np.max(abs(np.array(values) / target - 1)))
        require(delta <= TOL, f"{k} peak or coded product error")
        report["max_relative_difference"] = max(report["max_relative_difference"], delta)
        report["max_uncoded_rel_l2"] = max(report["max_uncoded_rel_l2"], rel)
        if k == "frozen":
            missed = np.flatnonzero(cx > cal_limit).tolist()
            require(abs(row["cal_limit"] - cal_limit) < TOL, "frozen threshold")
            require(missed == row["above_cal_limit"] and min(abs(cx - cal_limit)) > TOL, "frozen rows")
    report["product_records"] += len(masks)
    return float(max(cache[masks["selected"]][0][:2])), len(missed)


def audit(h, data, banks, w):
    h = validate(h, data["info"])
    report = dict(product_records=0, max_relative_difference=0.0, max_uncoded_rel_l2=0.0, checks={})
    require(set(data["banks"]) == {"cal", "one", "news", "docs", "c"}, "joint coverage")
    require(set(data["activations"]) == {"1", "512", "576"}, "activation coverage")
    for name, (x, r, lam, params) in banks.items():
        joint = name in data["banks"]
        row = data["banks" if joint else "activations"][name]
        methods = ["packed"] + (["random"] if joint else []) + (["greedy"] if name == "cal" else [])
        expected = {k: attempts(h, r, params, k) for k in methods}
        verify_run(row["selected"], "packed", params, expected)
        chosen = expected["packed"][-1]["signs"]
        check = dict(
            integer_peaks_checked=sum(map(len, expected.values())), repairs=len(expected["packed"]) - 1
        )
        if joint:
            verify_run(row["random"], "random", params, expected)
            masks = dict(selected=chosen, plain=PLAIN, random=expected["random"][-1]["signs"])
            if name == "cal":
                report["warm_median_ns"] = timing(data, params, expected)
                frozen, cal_limit = chosen, lam
                masks["greedy"] = expected["greedy"][-1]["signs"]
            masks["frozen"] = frozen
            peak, missed = products(h, x[: -len(w)], w, masks, row, cal_limit, report)
            check["frozen_misses"] = missed
        else:
            peak = float((abs((x * signs(chosen)) @ h.T).max(1) / np.sqrt(energy(x))).max())
            require(abs(peak - row["peak"]) < TOL, "activation crest")
        require(peak + TOL < lam, "uncertified original rows")
        check["selected_peak"] = peak
        report["checks"][name] = check
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("capture", "evidence", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    path = args.capture / "capture.json"
    meta = json.loads(path.read_text())
    require(meta["positions_zero_based"] == list(range(48, 60)), "token positions")

    def read(name, shape):
        path = args.capture / name
        require(digest(path) == meta["outputs"][name]["sha256"], name)
        raw = np.load(path, allow_pickle=False)
        require(raw.dtype == np.float32 and raw.shape == shape and np.isfinite(raw).all(), name)
        v = raw.astype(float)
        require(np.array_equal(raw.view("u4"), v.astype("f4").view("u4")), "binary32 widening")
        return v

    x = read("x.npy", (480, 12, D)).reshape(-1, D)
    w = read("w.npy", (2048, D))
    groups = dict(cal=x[:576], one=x[:1], news=x[576:2304], docs=x[2304:4032], c=x[4032:])
    banks = {k: prepare(np.vstack((a, w))) for k, a in groups.items()}
    banks.update({str(n): prepare(x[:n]) for n in (1, 512, 576)})
    out = dict(checker=digest(Path(__file__)), capture=digest(path), numpy=np.__version__, tolerance=TOL)
    for name, h in arrays(x[0]).items():
        path = args.evidence / (name + ".json")
        data = json.loads(path.read_text())
        require(data["capture"] == out["capture"] and data["name"] == name, "capture or table")
        out[name] = dict(evidence=digest(path), **audit(h, data, banks, w))
        print("Verified", name, flush=True)
    with args.output.open("x") as stream:
        json.dump(out, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
