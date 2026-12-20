"""Replay all four width-2048 banks on one CPU with the saved prefix.

python check_wide.py ROOT wideaudit.json

audit_bank also checks individual runs of wide.bounded on other binary64 banks.
It requires only NumPy and check_banks. The replay never calls the selector.
"""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
import math
import os
from pathlib import Path

os.environ.update(
    OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", BLIS_NUM_THREADS="1"
)

import numpy as np

from check_banks import TOL, arrays, digest, require, signs

HERE = Path(__file__).resolve().parent
SOURCES = (
    "wide_qwen.py benchmark.md wide.py bench.py tables.py select_mask.py routed.py fetch.py fp8_weights.py"
)


def bounds(m, d, params):
    # Decimal.ln rounds correctly. Enclose it between adjacent decimal values,
    # then verify the reported floors and ceiling by exact rational comparisons.
    with localcontext() as ctx:
        ctx.prec = 70
        t = Decimal(4 * m * d).ln()
        lo, hi = 2 * Fraction(t.next_minus()), 2 * Fraction(t.next_plus())
    q, limit, beta = (params[k] for k in ("q", "limit", "beta"))
    require(32 * d < q <= 2**20 and d * q < 2**31, "scale or packed width")
    for k, n in ((q - 32 * d - 1, 32 * d), (limit, q), (beta, 4096)):
        require(0 <= k and Fraction(k, n) ** 2 < lo < hi < Fraction(k + 1, n) ** 2, "threshold")
    require(beta > 0 and hi - Fraction(beta, 4096) ** 2 <= Fraction(1, 8), "beta slack")
    return lo, hi


def integers(row):
    # One dyadic scale makes all entries integers. A shift of at most 452
    # bits is exact and safe even for the allowed extremes 2^(-400), 2^400.
    exponents = np.frexp(row)[1]
    shift = 53 - int(exponents.min(where=row != 0, initial=401))
    return list(map(int, np.ldexp(row, shift).tolist()))


def prepare(x, params):
    m, d = x.shape
    require(1 <= d <= 2048 and 1 <= m <= 8193 and 3 * math.ceil(m / d) <= 16, "dimensions")
    require(x.dtype == np.float64 and np.isfinite(x).all(), "finite binary64")
    bits = x.view("u8") & ((1 << 63) - 1)
    require(
        np.all((bits == 0) | ((bits >= (623 << 52)) & (bits <= (1423 << 52)))), "exponent range"
    )
    del bits
    limits = bounds(m, d, params)
    q = params["q"]
    r = np.zeros((m, d), dtype=np.int64)
    for i, row in enumerate(x):
        v = integers(row)
        energy = sum(z * z for z in v)
        if energy:
            r[i] = [(-1 if z < 0 else 1) * math.isqrt((q * z) ** 2 // energy) for z in v]
    require((r * r).sum(1).max() <= q**2, "rounded energy")

    # Replay the fast-path test only to check its guard count and every
    # unguarded truncation against the independent integer result.
    norm = np.sqrt((x * x).sum(1, keepdims=True))
    y = (x * q) / np.where(norm == 0, 1, norm)
    guarded = ((y != 0) & (abs(y - np.rint(y)) <= 2**-18)).any(1)
    require(np.all(guarded | (np.trunc(y) == r).all(1)), "unguarded rounding error")
    return r, limits, int(guarded.sum())


def repair(h, r, params):
    # Compare the two possible pre-ceiling totals directly. With at most
    # 16 vectors, 2*m*d*(B+d)*2B < 2^48 bounds every sum and update.
    m, d = r.shape
    require(1 <= m <= 16, "repair size")
    base = 1 << (16 * d - 1).bit_length()
    coefficients = []
    for value in r.ravel().tolist():
        z = Fraction(value * params["beta"], 4096 * params["q"])
        coefficients.append(int(3 * base * z / (3 + z * z)))
    k = np.array(coefficients, dtype=np.int64).reshape(r.shape)
    w = np.full((2 * m, d), base, dtype=np.int64)
    mask = []
    for j, col in enumerate(np.vstack((k, -k)).T):
        inc = np.outer(col, h[:, j])
        pos, neg = w * (base + inc), w * (base - inc)
        take = pos.sum() <= neg.sum()
        mask.append("+" if take else "-")
        w = -(-(pos if take else neg) // base)
        require(w.sum() <= 2 * m * d * (base + j + 1), "weight bound")
    return "".join(mask)


def peaks(a, x, r, params, limits):
    # Every partial sum is an integer of magnitude at most d*Q < 2^31.
    d = len(a)
    z = r.astype(float) @ a.astype(float).T
    np.abs(z, out=z)
    row_max = z.max(1)
    peak = int(row_max.max())
    bad = np.flatnonzero(row_max + d > params["limit"]).tolist()

    # If U is the absolute original sum divided by the row norm, then
    # |Q*U - z| <= d. A maximizer must have z >= peak - 2d. A violation
    # must have z > limit - d. Recheck the union on the original dyadics.
    threshold = min(peak - 2 * d, params["limit"] - d + 1)
    lo, hi = limits
    best, where, missed, checked = Fraction(0), None, [], 0
    for i in np.flatnonzero(row_max >= threshold).tolist():
        v = integers(x[i])
        energy = sum(t * t for t in v)
        if not energy:
            continue
        failed = False
        for j in np.flatnonzero(z[i] >= threshold).tolist():
            dot = sum(t * s for t, s in zip(v, a[j].tolist()))
            ratio = Fraction(dot * dot, energy)
            checked += 1
            require(ratio < lo or ratio > hi, "ambiguous original peak")
            failed |= ratio > hi
            if ratio > best:
                best, where = ratio, [i, j]
        if failed:
            missed.append(i)
    require(set(missed) <= set(bad), "certificate contradiction")
    return dict(
        peak=peak, bad=bad, peak2=float(best), fraction=str(best), at=where, missed=missed, checked=checked
    )


def timing(run):
    require(0 < run["prep_ns"] and 0 < run["setup_ns"], "missing preparation or setup")
    require(run["prep_ns"] + run["setup_ns"] < run["total_ns"], "selection time accounting")


def replay(h, x, run, data, seed):
    r, limits, exact = data
    m, d = x.shape
    require(h.shape == (d, d) and h.dtype == np.int8 and np.all(abs(h) == 1), "table")
    method, params = run["method"], run["params"]
    require(method in ("packed", "dense", "draw") and run["exact"] == exact, "method or guard")
    timing(run)
    mask = "+" * d
    if method == "draw":
        words = np.random.PCG64(seed).random_raw((d + 1) // 2).astype("<u8").view("<u4")
        mask = "".join("+-"[v] for v in words[:d] >> 31)
    active, attempts, expected = [], [], []
    for i in range(4):
        if i:
            mask = repair(h, r[active], params)
        result = peaks(h * signs(mask).astype(np.int8), x, r, params, limits)
        attempts.append(result)
        bad = result["bad"]
        require(not set(active).intersection(bad), "protected row failed")
        expected.append(dict(active=active, mask=mask, peak=result["peak"], bad=bad))
        if not bad or method == "draw":
            break
        active = active + bad[: math.ceil(m / d)]
    require(run["attempts"] == expected and run["passed"] == (not bad), "decisions or verdict")
    return dict(
        peak2=attempts[-1]["peak2"], limit2=float(limits[0]), passed=not bad, exact=exact, attempts=attempts
    )


def audit_bank(h, x, run, seed=104729):
    """Check one sign table, unnormalized bank and full wide.bounded receipt."""
    return replay(h, x, run, prepare(x, run["params"]), seed)


def tables():
    source = arrays(np.ones(512))
    for name in ("walsh", "mixed"):
        h = np.kron(source[name], source["walsh"][:4, :4])
        a = h.astype(float)
        require(np.array_equal(a.T @ a, len(a) * np.eye(len(a))), "column Gram")
        bits = h != h[:1]
        bits ^= bits[:, :1].copy()
        rank = 0
        for col in bits.T:
            pivots = np.flatnonzero(col[rank:])
            if len(pivots):
                j = rank + pivots[0]
                bits[[rank, j]] = bits[[j, rank]]
                bits[np.flatnonzero(col[rank + 1 :]) + rank + 1] ^= bits[rank]
                rank += 1
        yield name, (h, dict(sha256=sha256(h.tobytes()).hexdigest(), rank=rank))


def product(x, h, row, result):
    require(math.isclose(result["peak2"], row["peak2"], rel_tol=TOL), "original peak")
    require(math.isclose(result["limit2"], row["limit2"], rel_tol=TOL), "original limit")
    # Keep the factors unscaled until after the product, and compute all
    # 8192 direct outputs with a different reduction from the timed scoring.
    mask = signs(row["packed"]["attempts"][-1]["mask"])
    z = (x * mask) @ h.astype(float).T
    got = (z[1:] @ z[0]) / len(h)
    ref = np.einsum("ij,j->i", x[1:], x[0])
    err = float(np.linalg.norm(got - ref) / np.linalg.norm(ref))
    require(0 <= err < TOL and 0 <= row["relative_l2"] < TOL, "product error")
    return err


def main():
    from check_routed import bf16, fp8, read, routing, torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.root
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    paths = [root / "capture/capture.json", root / "routed_tensors.json", root / "fp8/fp8.json"]
    inputs = {p.name: digest(p) for p in paths}
    sources = {k: digest(HERE / k) for k in SOURCES.split()}
    capture = read(paths[0])
    gate, pair, down = bf16(root, capture)
    del down
    hidden, routes, normalized = routing(root / "capture", capture, gate)
    ids = routes[0].tolist()
    require(normalized and len(set(ids)) == 8, "routing")
    matrix = fp8(root / "fp8")
    supplied = dict(tables())
    report = dict(
        checker=digest(Path(__file__)),
        check_routed=digest(HERE / "check_routed.py"),
        check_banks=digest(HERE / "check_banks.py"),
        torch=torch.__version__,
        numpy=np.__version__,
        inputs=inputs,
        ids=ids,
        tolerance=TOL,
        results={},
    )
    for kind in ("bf16", "fp8"):
        x = np.empty((8193, 2048), dtype=np.float64)
        x[0] = hidden[0].numpy()
        blocks = x[1:].reshape(8, 2, 512, 2048)
        for i, expert in enumerate(ids):
            if kind == "bf16":
                blocks[i] = pair[expert].float().numpy().reshape(2, 512, 2048)
            else:
                for j, proj in enumerate(("gate", "up")):
                    blocks[i, j] = matrix(expert, proj).numpy()
        bank = sha256(memoryview(x)).hexdigest()
        data = None
        for name, (h, info) in supplied.items():
            path = root / f"wide-{kind}-{name}.json"
            row = read(path)
            require(row["sources"] == sources and row["inputs"] == inputs, "source or input changed")
            require((row["kind"], row["name"], row["ids"]) == (kind, name, ids), "output ordering")
            require(row["bank"] == bank and row["shape"] == list(x.shape), "joint bank")
            require(row["table"] == info, "table identity or rank")
            machine = row["machine"]
            require(len(machine["core"]) == 1 and machine["pools"], "CPU")
            require(all(p["num_threads"] == 1 for p in machine["pools"]), "threads")
            costs = [row[k] for k in ("load_ns", "generate_check_ns", "transform_check_ns")]
            require(min(costs) > 0, "cost")
            run, control = row["packed"], row["dense"]
            require((run["method"], control["method"]) == ("packed", "dense"), "comparison")
            timing(control)
            for k in ("params", "exact", "attempts", "passed"):
                require(run[k] == control[k], "dense disagreement")
            if data is None:
                params = run["params"]
                data = prepare(x, params)
            require(params == run["params"], "scale changed")
            result = replay(h, x, run, data, None)
            err = product(x, h, row, result)
            result.update(receipt=digest(path), bank=bank, table=info, relative_l2=err)
            report["results"][path.name] = result
            print(path.name, result["passed"], result["peak2"], err, flush=True)
    with args.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
