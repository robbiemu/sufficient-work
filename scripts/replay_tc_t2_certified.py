#!/usr/bin/env python3
"""Strict decisions for one bias-free BF16-exact head. See drafts/tc-strict-product.md."""
import argparse
import ctypes as ct
from decimal import Decimal
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np

from audit_tc_t2_cutoff import audit
from exact_tc_t2_fallback import score_bounds
from exact_tc_t2_sparse_ties import sparse_tie

ROOT = Path(__file__).resolve().parents[1]
CHUNK = 64
MODES = ("library32", "library64", "bf16", "fp32", "fp64")
SLACK = 1 + 2.**-32


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_kernel(path):
    lib = ct.CDLL(str(path.resolve()))
    f32, f64 = [np.ctypeslib.ndpointer(dtype=t, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
                for t in (np.float32, np.float64)]
    lib.head.argtypes = [ct.c_int]*4 + [f32, f32, f64]
    lib.masses.argtypes = [ct.c_int, ct.c_int, f64]
    return lib


def validate(w, x, y):
    if w.ndim != 2 or x.ndim != 2 or w.shape[1] != x.shape[1] or not 1 <= len(w) <= 200000:
        raise ValueError("invalid head or feature shape")
    if x.shape[1] % 16 or not 16 <= x.shape[1] <= 1024 or not len(x):
        raise ValueError("width must be a multiple of 16 up to 1024")
    if y.shape != (len(x),) or y.dtype.kind not in "iu" or y.min() < 0 or y.max() >= len(w):
        raise ValueError("invalid labels")
    for data in (w, x):
        if data.dtype != np.float32 or not data.flags.c_contiguous:
            raise TypeError("need contiguous binary32 inputs")
        for i in range(0, len(data), 4096):
            block = data[i:i+4096]
            z = np.abs(block)
            if not np.isfinite(z).all() or (z > 4096).any() or ((z != 0) & (z < 2.**-32)).any():
                raise ValueError("outside the supported dyadic range")
            if data is w and (block.view(np.uint32) & 65535).any():
                raise ValueError("weight must be BF16-exact")


def bf16(x):
    bits = x.view(np.uint32)
    return ((bits + 0x7fff + ((bits >> 16) & 1)) & np.uint32(0xffff0000)).view(np.float32)


def norm(x):
    a = x.astype(np.float64, copy=False)
    return np.sqrt((a*a).sum(axis=1))


def max_norm(w):
    return max(norm(w[i:i+4096]).max() for i in range(0, len(w), 4096))


def logits(lib, mode, w, x, wmax):
    if mode.startswith("library"):
        return (x.astype(w.dtype, copy=False) @ w.T).astype(np.float64), None
    xp = bf16(x) if mode == "bf16" else x
    out = np.empty((len(x), len(w)))
    wide = mode == "fp64"
    if lib.head(wide, len(x), len(w), x.shape[1], w, xp, out):
        raise ArithmeticError("unsupported shape or rounding mode")
    depth = x.shape[1] // 16 + 17
    u = 2.**(-53 if wide else -24)
    packing = norm(x.astype(np.float64) - xp) if mode == "bf16" else 0.
    # Factor two dominates gamma_depth / (depth*u) and norm rounding.
    radius = wmax * (SLACK*packing + (2*depth*u) * norm(xp))
    return out, radius


def masses(lib, mode, w, x, y, wmax):
    z, radius = logits(lib, mode, w, x, wmax)
    if radius is None:
        np.exp(z-z.max(axis=1, keepdims=True), out=z)
        error = None
    else:
        if lib.masses(len(z), len(w), z):
            raise ArithmeticError("logit span exceeds polynomial domain")
        # e^r <= (1 - r/32)^-32. Larger radii force full repair.
        bad = radius >= 16
        factor = 1 / (1 - np.minimum(radius, 16)/32)
        for _ in range(5):
            factor *= factor
        error = np.where(bad, np.inf, SLACK*factor)
    total = z.sum(axis=1)
    z[np.arange(len(y)), y] = 0
    off = z.sum(axis=1)
    z /= total[:, None]
    return z, off/total, error


def features(x, v):
    prod = x.astype(np.float64)[:, None, :] * v[None, :, :]
    return prod.sum(axis=2), 2.**-41 * np.abs(prod).sum(axis=2)


def score(mx, mv, y, t, h, dh):
    p, px, fx = mx
    q, qv, fv = mv
    # Label slots are zero. Accumulate nonnegative factors before subtraction.
    pos = np.column_stack([(p*row).sum(axis=1) for row in q])
    pos += (y[:, None] == t) * px[:, None] * qv
    neg = p[:, t]*qv + q[:, y].T*px[:, None]
    raw = h*(pos-neg)
    if fx is None:
        return raw, None, None
    factor = fx[:, None] * fv
    invalid = ~np.isfinite(factor)
    factor[invalid] = 1
    factor *= factor
    down = lambda a: np.nextafter(a, -np.inf)
    up = lambda a: np.nextafter(a, np.inf)
    left = down(down(pos/factor) - up(neg*factor))
    right = up(up(pos*factor) - down(neg/factor))
    corners = [a*b for a in (down(h-dh), up(h+dh)) for b in (left, right)]
    lo, hi = down(np.minimum.reduce(corners)), up(np.maximum.reduce(corners))
    lo[invalid], hi[invalid] = -np.inf, np.inf
    return raw, lo, hi


def exact_pair(w, x, v, y, t, tau):
    # Avoid even constructing a symbolic score if a separate directed
    # enclosure already separates. Never decide on a rounded midpoint.
    if len(w) > 256:
        result = audit(w, None, x, v, y, t, Decimal.from_float(float(tau)))
        if result["decision"] != "undecided":
            return result["decision"] == "accept", "decimal"
    # The tuple represents the exact symbolic score. After tie exclusion,
    # even a lower bound equal to tau suffices for strict acceptance.
    a, b, h = exact_products(w, x, v)
    cut = F(float(tau))
    if sparse_tie(a, b, y, t, h, cut):
        return False, "rational"
    bits = 32
    while True:
        lo, hi = score_bounds(a, b, y, t, h, bits)
        if lo >= cut or hi <= cut:
            return lo >= cut, "rational"
        bits *= 2


def exact_products(w, x, v):
    def convert(z):
        return [F(float(i)) for i in z]
    def dot(a, b):
        return sum(i*j for i, j in zip(a, b, strict=True))
    xx, vv = convert(x), convert(v)
    return ([dot(convert(row), xx) for row in w],
            [dot(convert(row), vv) for row in w], dot(xx, vv))


def decide(raw, lo, hi, cuts, *, control=False):
    if not np.isfinite(cuts).all():
        raise ValueError("expected finite represented cutoffs")
    if control:  # unguarded library control only
        flags = raw[:, :, None] > cuts
        return flags, np.zeros_like(flags)
    if lo is None or hi is None:
        empty = np.zeros((*raw.shape, cuts.shape[-1]), dtype=bool)
        return empty, ~empty
    valid = (np.isfinite(lo) & np.isfinite(hi) & (lo <= hi))[:, :, None]
    accept = valid & (lo[:, :, None] > cuts)
    reject = valid & (hi[:, :, None] <= cuts)
    return accept, ~(accept | reject)


def execute(lib, mode, w, x, y, v, t, cuts):
    start = perf_counter()
    library = mode.startswith("library")
    wm = w.astype(np.float64) if mode == "library64" else w
    wmax = None if library else max_norm(w)
    ready = perf_counter()
    mv = masses(lib, mode if library else "fp64", wm, v, t, wmax)
    setup = perf_counter()
    scores, bounds, flags, masks = [], [], [], []
    head_time = score_time = 0.
    for i in range(0, len(x), CHUNK):
        xx, yy = x[i:i+CHUNK], y[i:i+CHUNK]
        tick = perf_counter()
        mx = masses(lib, mode, wm, xx, yy, wmax)
        split = perf_counter()
        raw, lo, hi = score(mx, mv, yy, t, *features(xx, v))
        chosen, repair = decide(raw, lo, hi, cuts, control=library)
        scores.append(raw)
        if not library:
            bounds.append((lo, hi))
        flags.append(chosen)
        masks.append(repair)
        del mx
        head_time += split-tick
        score_time += perf_counter()-split
    flags, pending = np.concatenate(flags), np.concatenate(masks)
    rows = np.flatnonzero(pending.any(axis=(1, 2)))
    screened = perf_counter()
    extra = dict(decimal=0, rational=0)
    # One full FP64 product per affected row, shared across all queries/cuts.
    for i in range(0, len(rows), CHUNK):
        idx = rows[i:i+CHUNK]
        if mode == "fp64":
            unresolved = pending[idx]
        else:
            mx = masses(lib, "fp64", w, x[idx], y[idx], wmax)
            update, still = decide(*score(mx, mv, y[idx], t, *features(x[idx], v)), cuts)
            del mx
            flags[idx] = np.where(pending[idx], update, flags[idx])
            unresolved = pending[idx] & still
        for a, j, k in np.argwhere(unresolved):
            row = idx[a]
            flags[row, j, k], key = exact_pair(w, x[row], v[j], int(y[row]), int(t[j]), cuts[j, k])
            extra[key] += 1
    end = perf_counter()
    timings = dict(prepare=ready-start, validation=setup-ready, head_and_masses=head_time,
                   score_and_guard=score_time, fallback=end-screened, total=end-start)
    return dict(flags=flags, raw=np.concatenate(scores), pending=pending, repairs=extra,
                bounds=None if library else tuple(map(np.concatenate, zip(*bounds))),
                ms={k: 1000*z for k, z in timings.items()})


def flags_hash(flags):
    return hashlib.sha256(flags.tobytes()).hexdigest()


def describe(run, cuts, answer):
    raw = run["raw"][:, :, None] > cuts
    pending = run["pending"]
    wrong = raw != answer
    return dict(flags_sha256=flags_hash(run["flags"]), pending_sha256=flags_hash(pending),
                raw_sha256=flags_hash(raw), accepted=run["flags"].sum(axis=0).tolist(),
                raw_false_accept=int((raw & wrong).sum()), raw_false_reject=int((~raw & wrong).sum()),
                raw_errors=np.argwhere(wrong).tolist(), final_errors=int((run["flags"] != answer).sum()),
                pending_pairs_by_cut=pending.sum(axis=(0, 1)).tolist(),
                pending_rows_by_cut=pending.any(axis=1).sum(axis=0).tolist(),
                pending_rows=int(pending.any(axis=(1, 2)).sum()), exact_repairs=run["repairs"])


def benchmark(lib, data, modes, repeats):
    w, x, y, v, t, cuts = data
    reference = execute(lib, "fp64", *data)
    answer = reference["flags"]
    records = {}
    witnesses = set()
    if len(cuts[0]) == 1 and len(x) > 169:
        witnesses.add((169, 2, 0))
    if len(x) == 1152:
        witnesses.update([(72, 1, 0), (1016, 0, 0), (1035, 0, 0)])
    for iteration in range(repeats+1):
        shift = iteration % len(modes)
        for mode in modes[shift:] + modes[:shift]:
            run = execute(lib, mode, *data)
            stats = describe(run, cuts, answer)
            if run["bounds"] is not None:
                lo, hi = run["bounds"]
                ref_lo, ref_hi = reference["bounds"]
                if stats["final_errors"] or (lo > ref_hi).any() or (hi < ref_lo).any():
                    raise AssertionError(("disjoint intervals or wrong flags", mode))
                if ((run["flags"] != (run["raw"][:, :, None] > cuts)) & ~run["pending"]).any():
                    raise AssertionError("unrepaired decision differs from raw")
            if iteration == 0:
                records[mode] = dict(audit=stats, samples_ms=[])
                witnesses.update(tuple(idx) for idx in stats["raw_errors"])
            else:
                if records[mode]["audit"] != stats:
                    raise AssertionError(("different decisions or fallback", mode))
                records[mode]["samples_ms"].append(run["ms"])
    for record in records.values():
        samples = record["samples_ms"]
        record["median_ms"] = {k: median(r[k] for r in samples) for k in samples[0]}
    lo, hi = reference["bounds"]
    examples = [dict(candidate=i, query_slot=j, cut_slot=k, decision=bool(answer[i, j, k]),
                     interval=[float(lo[i, j]), float(hi[i, j])]) for i, j, k in sorted(witnesses)]
    return dict(methods=records, flags_sha256=flags_hash(answer), witnesses=examples,
                reference_cut_counts=answer.sum(axis=0).tolist(),
                reference_uncertain=int(reference["pending"].sum()))


def trace_data(path, limit=None):
    public = path.name.startswith("head_public_")
    filename = "tc_spark_public_trace_manifest.json" if public else "tc_spark_trace_manifest.json"
    pin = json.loads((ROOT / "artifacts" / filename).read_text())["files"][path.name]
    if digest(path) != pin["sha256"]:
        raise ValueError("input hash mismatch")
    if public:
        ids = [0, 12, 24, 36]
        key = {"head_public_code.npz": "qwen_code", "head_public_prose.npz": "qwen_prose"}[path.name]
        with gzip.open(ROOT / "artifacts/tc_t_precision_spark.json.gz") as f:
            dense = json.load(f)["dense"][key]
        words = {tuple(r["thresholds"]) for r in dense if r.get("q") == 4 and r.get("offset") == 0
                 and r.get("cut") == ".90" and r["trace"] == path.name}
        if len(words) != 1:
            raise ValueError("missing or conflicting cuts")
        tau = np.array(words.pop(), dtype=np.float64)
        if not np.array_equal(tau.astype(np.float32), tau):
            raise ValueError("expected exactly represented FP32 cutoffs")
        cuts = np.column_stack((np.zeros(4), tau))
    else:
        ids = [0, 1, 2, 3]
        cuts = np.zeros((4, 1))
    with np.load(path, allow_pickle=False) as f:
        if "b" in f:
            raise ValueError("requires bias-free head")
        w, x, y = f["W"], f["candidate_h"][:limit], f["candidate_labels"][:limit]
        v, t = f["validation_h"][ids], f["validation_labels"][ids]
    start = perf_counter()
    validate(w, x, y)
    validate(w, v, t)
    meta = dict(common_validation_ms=1000*(perf_counter()-start), trace=path.name, input_sha256=pin["sha256"], classes=len(w), width=w.shape[1],
                candidates=len(y), query_ids=ids, thresholds=cuts.tolist(),
                cutoff_bits32=cuts.astype(np.float32).view(np.uint32).tolist())
    return (w, x, y, v, t, cuts), meta


def test(lib):
    rng = np.random.default_rng(5173)
    checks = 0
    for d in (16, 64, 896):
        w = bf16(rng.uniform(-.5, .5, (9, d)).astype(np.float32))
        x = rng.uniform(-2, 2, (5, d)).astype(np.float32)
        y, t = np.array([3, 1, 5, 0, 4]), np.array([3, 7])
        v = x[[1, 2]]
        validate(w, x, y)
        boxes = []
        for i, row in enumerate(x):
            for j, val in enumerate(v):
                a, b, h = exact_products(w, row, val)
                lo, hi = score_bounds(a, b, int(y[i]), int(t[j]), h, 144)
                boxes.append((i, j, lo, hi))
        for mode in MODES[2:]:
            wm = max_norm(w)
            mv = masses(lib, "fp64", w, v, t, wm)
            mx = masses(lib, mode, w, x, y, wm)
            raw, lo, hi = score(mx, mv, y, t, *features(x, v))
            for i, j, l, u in boxes:
                assert F(float(lo[i, j])) <= l <= u <= F(float(hi[i, j]))
                checks += 1
    # Transfer the old tie to a BF16-exact head, shifting the perturbation to x.
    w = np.eye(4, 16, dtype=np.float32)
    v = np.zeros((1, 16), np.float32)
    v[0, [1, 3, 4]] = [-1, -1, 1]
    x = np.zeros((3, 16), np.float32)
    x[:, 1] = [-1-2.**-10, -1, -1+2.**-10]
    x[:, 2] = -1
    x[:, 4] = x[:, 1]-1
    cuts = np.array([[np.nextafter(.25, 0.), .25, np.nextafter(.25, 1.)]])
    data = w, x, np.zeros(3, int), v, np.ones(1, int), cuts
    validate(w, x, data[2])
    expected = [[False]*3, [True, False, False], [True]*3]
    results = {}
    for mode in MODES[2:]:
        r = execute(lib, mode, *data)
        assert r["flags"][:, 0].tolist() == expected and r["repairs"]["rational"] >= 3
        results[mode] = describe(r, cuts, r["flags"])
    assert (bf16(x)[:, 1] == -1).all()
    assert results["bf16"]["raw_errors"]
    z = np.linspace(0., -256., 2049).reshape(1, -1)
    original = z.copy()
    assert not lib.masses(1, z.size, z)
    for a, b in zip(original[0], z[0], strict=True):
        e = Decimal.from_float(float(a)).exp()
        assert abs(Decimal.from_float(float(b))/e - 1) < Decimal(2)**-38
    assert lib.masses(1, 2, np.array([[0., -257.]]))
    zero = np.zeros((1, 1))
    assert decide(zero, None, None, zero)[1].item()
    for a, b in [(1, -1), (np.inf, np.inf), (-np.inf, -np.inf), (np.nan, 1)]:
        chosen, pending = decide(zero, np.array([[a]]), np.array([[b]]), zero)
        assert not chosen.item() and pending.item()
    try:
        decide(zero, zero, zero, np.array([[np.inf]]))
    except ValueError:
        pass
    else:
        raise AssertionError("infinite cutoff")
    # A wide negative tie used to exhaust the Decimal-only repair.
    w = np.zeros((512, 16), dtype=np.float32)
    x = np.eye(1, 16, dtype=np.float32)
    cuts = np.array([[-1/512 - 1e-13, -1/512, -1/512 + 1e-13]])
    for mode in MODES[2:]:
        wide = execute(lib, mode, w, x, np.array([0]), x, np.array([1]), cuts)
        assert wide["flags"].tolist() == [[[True, False, False]]]
        assert wide["repairs"] == {"decimal": 2, "rational": 1}
    return dict(self_test="passed", scores_enclosed=checks, exp_checks=z.size,
                wide_negative_tie=wide["flags"].tolist(), tie_neighbor_decisions=expected, tie_cases=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--trace", type=Path)
    inputs.add_argument("--self-test", action="store_true")
    parser.add_argument("--modes", nargs="+", choices=MODES, default=list(MODES))
    parser.add_argument("--limit", type=int)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    lib = load_kernel(args.lib)
    if args.self_test:
        result = test(lib)
    else:
        if args.repeats < 1 or (args.limit is not None and args.limit < 1):
            parser.error("positive repeats and candidate count required")
        data, meta = trace_data(args.trace, args.limit)
        result = dict(**meta, **benchmark(lib, data, args.modes, args.repeats), chunk=CHUNK,
                      modes=args.modes, warmups=1, repeats=args.repeats)
    result.update(script_sha256=digest(Path(__file__)), kernel_sha256=digest(Path(__file__).with_name(
        "tc_strict_dot.cpp")), binary_sha256=digest(args.lib), numpy=np.__version__, python=platform.python_version())
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
