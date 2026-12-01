#!/usr/bin/env python3
"""Joint unread-page experiments on the pinned six-head Qwen context ladder."""

import argparse
import gzip
import io
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
from pathlib import Path

import numpy as np
from kv_cert_intervals import (
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_joint_unread import (
    BASE,
    MIXED,
    PAGE,
    RANK,
    SCALE,
    WIDTH,
    geometry,
    mul,
    norm,
    proposal,
    read_policy,
    seal,
)
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refined_key_scan import TARGET, Values, weight_certificate

FIELDS = ("cohort", "workload", "prompt", "layer", "position", "group")
MASS_LEDGER = "kv_decoder_context_mass_floor_groups.jsonl.gz"
CODES = "kv_decoder_joint_calibration_16k.npz"
DICTIONARY_SHA = "1a524c863a9ae8a7dd7c783a7f8247652f60be727e9da80c656393ca3e6e8888"
MASS_SHA = "7bd90ae932dd7d421efa00db50da1384be1e6bfb508d9b3c6334a5ffc4648222"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


@cache
def source(artifacts, cohort):
    if cohort == "ladder":
        docs = json.loads((artifacts / "kv_decoder_context_ladder_manifest.json").read_text())["prompts"]
        return {r["id"]: r for r in docs}
    return cohort_manifest(artifacts, cohort)


@cache
def directions(artifacts):
    file = artifacts / CODES
    if digest(file) != DICTIONARY_SHA:
        raise ValueError("mixed coordinate calibration differs from its published digest")
    with np.load(file, allow_pickle=False) as data:
        dims = data["dims"]
        train = set(data["prompts"].tolist())
    if (
        dims.shape != (28, 2, RANK)
        or len(train) != 8
        or any(source(artifacts, "original")[p]["split"] != "calibration" for p in train)
    ):
        raise ValueError("invalid published training dictionary")
    return dims


def bounds_at(x, dense, cap_lo):
    return up(up(distance_upper(x, dense.output) / cap_lo) + dense.upper)


def suffix(x):
    """Page axis is the second dimension, with an extra zero for an empty suffix."""
    zero = np.zeros_like(x[:, :1])
    return np.concatenate((x[:, ::-1].cumsum(axis=1)[:, ::-1], zero), axis=1)


def prefix(x):
    return np.concatenate((np.zeros_like(x[:, :1]), x.cumsum(axis=1)), axis=1)


def exact_probe(q, k, v, header, mixed, dims, audited):
    n, heads = len(k) - 1, len(q)
    pages, tail = divmod(n, PAGE)
    if pages == 0:
        raise ValueError("the diagnostic ladder needs a sealed page")
    p = pages * PAGE
    caps = norm_bounds(v)
    cap = tuple(float(x.max()) for x in caps)
    cap_lo, cap_hi = cap
    true_scaled = q @ k.T / np.sqrt(float(WIDTH))
    iv = scores(q, k)
    pivot = iv[1].max(axis=1)
    low, high = shifted_weights(iv, pivot)
    dense = weight_certificate(low, high, Values(v, caps[1], np.zeros(len(v)), *cap))
    exact = dense_reference_bounds(q, k, v) if audited else None
    # Diagnostic true-score and true-value inputs below are never available
    # to the packed policy. Its separate online trace is recorded in replay().
    zraw = np.exp(true_scaled - pivot[:, None])
    zk = zraw[:, :p].reshape(heads, pages, PAGE)
    mass = zk.sum(axis=2)
    val = v[:p].reshape(pages, PAGE, WIDTH)
    numerator = (zk.transpose(1, 0, 2) @ val).transpose(1, 0, 2)
    local_mass, local_num = zraw[:, p:].sum(axis=1), zraw[:, p:] @ v[p:]
    total = mass.sum(axis=1) + local_mass
    vm = val.mean(axis=1)
    s = true_scaled[:, :p].reshape(heads, pages, PAGE)
    m = s.mean(axis=2)
    t = s - m[:, :, None]
    delta, variance = t.max(axis=2), (t * t).mean(axis=2)
    w = PAGE * np.exp(m - pivot[:, None])
    c_full = (t.transpose(1, 0, 2) @ (val - vm[:, None, :])).transpose(1, 0, 2) / PAGE
    encoded = np.ldexp(mixed["c"].astype(float), mixed["e"][:, None, None])
    proj = (q[:, dims] @ encoded).transpose(1, 0, 2) / np.sqrt(float(WIDTH))
    vid = np.maximum(0.0, mass - w)
    R = np.linalg.norm(val - vm[:, None, :], axis=2).max(axis=1)
    # Same whole-page true mass order for every offline point and error
    # comparison, after forcing the partial historical tail and the local row.
    priority = (
        positive_sum_bounds(low[:, :p].reshape(heads, pages, PAGE))[0] / positive_sum_bounds(high)[1][:, None]
    ).max(axis=0)
    order = np.argsort(-priority, kind="stable")
    ro, yo = prefix(mass[:, order]) + local_mass[:, None], prefix(numerator[:, order]) + local_num[:, None, :]
    names = {
        "retained": (np.zeros_like(w), np.zeros_like(numerator)),
        "centers": (w, w[:, :, None] * vm),
        "mixed8": (w, w[:, :, None] * (vm + proj)),
        "full_mixed": (w, w[:, :, None] * (vm + c_full)),
        "true_mass_centers": (mass, mass[:, :, None] * vm),
        "true_mass_mixed8": (mass, mass[:, :, None] * vm + w[:, :, None] * proj),
        "true_mass_full_mixed": (mass, mass[:, :, None] * vm + w[:, :, None] * c_full),
    }
    points = {}

    def record(name, count, output, upper, zero_error=None):
        upper = bounds_at(output, dense, cap_lo) if upper is None else upper
        if not np.all(upper <= TARGET):
            raise ArithmeticError(f"offline prefix {name} did not pass a dense enclosure")
        direct = reference_error_bounds(output, exact)[1] if exact is not None else None
        if direct is not None and not np.all(direct <= upper):
            raise ArithmeticError("exact BF16 reference rejected an oracle prefix")
        return dict(
            opened=int(count),
            raw_share=(tail + int(count) * PAGE) / n,
            dense_certified_upper=upper.tolist(),
            zero_page_upper=zero_error,
            exact_dot_upper=None if direct is None else direct.tolist(),
        )

    for name, (zm, ym) in names.items():
        den = ro + suffix(zm[:, order])
        numer = yo + suffix(ym[:, order])
        valid = np.all(den > 0.0, axis=0)
        candidate = np.divide(numer, den[:, :, None], out=np.zeros_like(numer), where=den[:, :, None] > 0.0)
        upper = bounds_at(candidate.transpose(1, 0, 2), dense, cap_lo).T
        passed = np.flatnonzero(np.all(upper <= TARGET, axis=0) & valid)
        if not len(passed):
            raise ArithmeticError("full opened oracle did not reproduce dense")
        first = passed[0]
        points[name] = record(name, first, candidate[:, first], upper[:, first], float(upper[:, 0].max()))
    fixed_mass, fixed_y = names["true_mass_full_mixed"]
    # A sharp scalar ladder for the same fixed mass and first-order numerator:
    # concentrate remainder mass on a worst possible row, allow the true
    # vector for each page individually, then let the page vectors cancel.
    exactpage = np.linalg.norm(numerator - fixed_y, axis=2)
    r_bennett = (
        w
        * variance
        * np.divide(np.expm1(delta) - delta, delta * delta, out=np.full_like(delta, 0.5), where=delta > 0.0)
    )
    radii = {
        "true_support_and_variance": np.minimum(r_bennett, w * np.expm1(delta)) * R,
        "true_remainder_mass": vid * R,
        "true_page_remainder_norms": exactpage,
    }
    fixed_candidates = (yo + suffix(fixed_y[:, order])) / (ro + suffix(fixed_mass[:, order]))[:, :, None]
    for name, charge in radii.items():
        rel = suffix(charge[:, order]) / (total[:, None] * cap_lo)
        f = int(np.flatnonzero(np.all(rel <= TARGET, axis=0))[0])
        # This is an explanatory binary64 threshold; independently enclose the
        # vector selected by it. Correct a near-boundary tie using raw pages.
        for count in range(f, pages + 1):
            direct = bounds_at(fixed_candidates[:, count], dense, cap_lo)
            if np.all(direct <= TARGET):
                break
        points[name] = record(name, count, fixed_candidates[:, count], direct)
        points[name]["largest_suffix_scalar_charge_at_choice"] = float(rel[:, count].max())
    g = geometry(q, header)
    opivot = np.maximum(iv[1][:, p:].max(axis=1), g[1].max(axis=1))
    em = proposal(q, header, None, None, g, opivot)
    # A pagewise necessary condition for this specific interval test. Its
    # affine mass lower bound, even if all other pages are read, is <= true
    # dense mass (Jensen). Its D(x) >= min(V_hi,page value radius) for any x.
    zr = exp_bounds(down(iv[0] - opivot[:, None]), up(iv[1] - opivot[:, None]))[1]
    zmax = positive_sum_bounds(zr)[1]
    allowed = mul(TARGET, cap_lo)
    excess = np.maximum(0.0, down(np.minimum(cap_hi, header["vrad"]) - allowed))
    bad = down(em.remainder * excess) > mul(allowed, zmax)[:, None]
    forced = bad.any(axis=0)
    stat = dict(
        rule_forced_pages=int(forced.sum()),
        rule_forced_share=(tail + PAGE * int(forced.sum())) / n,
        per_head_forced_pages=bad.sum(axis=1).tolist(),
        full_pages=pages,
        tail_rows=tail,
        median_ball_score_radius=float(np.median(mul(norm(q)[:, None] * SCALE, header["r"]))),
        median_packed_score_radius=float(np.median(g[2])),
        median_true_positive_score_radius=float(np.median(delta)),
        median_packed_score_sd_bound=float(np.median(g[3])),
        median_true_score_sd=float(np.median(np.sqrt(variance))),
        median_true_remainder_share=float(np.median(vid / mass)),
        exact_mass_remainder_share_per_head=(vid.sum(axis=1) / total).tolist(),
        median_true_local_remainder_norm_over_scalar=float(
            np.median(exactpage / np.maximum(vid * R, np.finfo(float).tiny))
        ),
    )
    return points, stat, exact, dense, cap_lo


def case(row):
    return tuple(str(row[x]) for x in FIELDS)


def replay(task):
    stream, rows, audits, args = task
    cohort, work, prompt, layer, group = stream
    root = "ladder" if rows[0]["context"] != 16384 else cohort
    store = args.ladder if root == "ladder" else args.original if root == "original" else args.follow_up
    folder = store / prompt
    local = json.loads((folder / "prompt.json").read_text())
    if local["id"] != prompt or local["workload"] != work or local["split"] != "evaluation":
        raise ValueError("invalid evaluation source")
    hashes = prompt_layer_hashes(folder, local, source(args.artifacts, root))
    fname = f"layer_{int(layer):02d}.npz"
    with verified_layer(folder / fname, hashes) as z:
        q, kw, vw, ps = (z[k] for k in ("q", "k", "v", "query_positions"))
    if (
        q.shape != (4, 12, WIDTH)
        or kw.shape != (local["length"], 2, WIDTH)
        or kw.shape != vw.shape
        or ps.tolist() != local["query_positions"]
        or any(x.dtype != np.uint16 for x in (q, kw, vw))
    ):
        raise ValueError("invalid captured BF16 matrices")
    group = int(group)
    dims = directions(args.artifacts)[int(layer), group]
    kw, vw = (np.ascontiguousarray(x[:, group]) for x in (kw, vw))
    mx = max(int(row["position"]) for row in rows)
    b, j = seal(kw[:mx], vw[:mx], dims)
    vs = expand_bf16(vw[: mx + 1])
    ks = expand_bf16(kw[: mx + 1])
    caps = norm_bounds(vs)
    out = []
    for row in rows:
        n = int(row["position"])
        query = expand_bf16(q[ps.tolist().index(n), 6 * group : 6 * (group + 1)])
        pp = n // PAGE
        base, mixed = np.frombuffer(b, BASE, count=pp), np.frombuffer(j, MIXED, count=pp)
        points, stats, exact, dense, cap_lo = exact_probe(
            query, ks[: n + 1], vs[: n + 1], base, mixed, dims, case(row) in audits
        )
        cap_bytes = np.array([a[: n + 1].max() for a in caps], dtype="<f8").tobytes()
        methods = {}
        for label, use in (("centers", False), ("mixed8", True)):
            x, upper, cost = read_policy(
                query, kw[: n + 1], vw[: n + 1], b, j if use else None, dims.astype("u1").tobytes(), cap_bytes
            )
            direct = reference_error_bounds(x, exact)[1] if exact is not None else None
            if direct is not None and np.any(direct > upper):
                raise ArithmeticError(f"directed audit failed for {case(row)}/{label}")
            # The independent enclosure is a separate upper bound. When it
            # is wider, the two may overlap. A disjoint interval is an error.
            dist = distance_upper(x, dense.output) / cap_lo
            if np.any(dist > dense.upper + upper + 1e-12):
                raise ArithmeticError("a dense check disagreed with the reported certificate")
            if cost["exact_retries"] == 0 and stats["rule_forced_pages"] > cost["opened_pages"]:
                raise ArithmeticError("packed any-order page bound contradicts measured reads")
            methods[label] = {
                **cost,
                "upper": upper.tolist(),
                "dense_distance": dist.tolist(),
                "exact_dot_upper": None if direct is None else direct.tolist(),
            }
        out.append(
            {
                **{key: row[key] for key in FIELDS},
                "context": row["context"],
                "source_layer_sha256": hashes[fname],
                "dense_historical_bytes": n * 4 * WIDTH,
                "physical": methods,
                "geometry": stats,
                "oracle": points,
                "prior_output_oracle_share": row["metrics"]["128_same_order_output_diagnostic"][
                    "output_share"
                ],
            }
        )
    return out


def rank(x, p=0.95):
    return float(sorted(x)[max(0, int(np.ceil(p * len(x))) - 1)])


def report(data):
    out = {}
    groups = defaultdict(list)
    for r in data:
        groups[(r["context"], r["workload"])].append(r)
    for (ctx, work), rr in sorted(groups.items()):
        methods = {}
        for method in rr[0]["physical"]:
            ss = [r["physical"][method] for r in rr]
            vals = {
                key: [s[key] / r["dense_historical_bytes"] for r, s in zip(rr, ss, strict=True)]
                for key in ("backing_bytes", "raw_payload_bytes", "cold64", "cold128")
            }
            methods[method] = {
                key: {"p50": rank(a, 0.5), "p95": rank(a), "min": min(a)} for key, a in vals.items()
            }
            methods[method].update(
                groups_skipping_full_pages=sum(
                    s["opened_pages"] < s["pages"] and not s["exact_retries"] for s in ss
                ),
                unopened_full_pages=sum(s["pages"] - s["opened_pages"] for s in ss if not s["exact_retries"]),
                below_dense=sum(v < 1.0 for v in vals["backing_bytes"]),
                exact_retries=sum(s["exact_retries"] for s in ss),
                largest_checked_error=max(
                    (max(s["exact_dot_upper"]) for s in ss if s["exact_dot_upper"] is not None), default=None
                ),
            )
        stages = {}
        for name in rr[0]["oracle"]:
            a = [r["oracle"][name] for r in rr]
            stages[name] = dict(
                p50=rank([s["raw_share"] for s in a], 0.5),
                p95=rank([s["raw_share"] for s in a]),
                zero_full_pages=sum(s["opened"] == 0 for s in a),
            )
        geo = {}
        for key in (
            "rule_forced_share",
            "median_ball_score_radius",
            "median_packed_score_radius",
            "median_true_positive_score_radius",
            "median_packed_score_sd_bound",
            "median_true_score_sd",
            "median_true_remainder_share",
            "median_true_local_remainder_norm_over_scalar",
        ):
            v = [r["geometry"][key] for r in rr]
            geo[key] = dict(min=min(v), p50=rank(v, 0.5), p95=rank(v))
        out[f"{ctx}/{work}"] = dict(
            groups=len(rr),
            prompts=len({r["prompt"] for r in rr}),
            audits=sum(r["physical"]["centers"]["exact_dot_upper"] is not None for r in rr),
            physical=methods,
            oracle=stages,
            geometry=geo,
            prior_output_oracle_p95=rank([r["prior_output_oracle_share"] for r in rr]),
            forced_full_groups=sum(r["geometry"]["rule_forced_share"] == 1 for r in rr),
            forced_total_pages=sum(r["geometry"]["rule_forced_pages"] for r in rr),
            total_full_pages=sum(r["geometry"]["full_pages"] for r in rr),
        )
    return out


def run(args):
    path = args.artifacts / MASS_LEDGER
    if digest(path) != MASS_SHA:
        raise ValueError("the comparison panel differs from the frozen mass ladder")
    with gzip.open(path, "rt") as f:
        rows = [json.loads(line) for line in f]
    if len(rows) != 672 or len({case(row) for row in rows}) != 672:
        raise ValueError("expected the complete fixed comparison panel")
    if args.limit:
        rows = sorted(rows, key=lambda row: sha256(repr(case(row)).encode()).digest())[: args.limit]
    per_prompt = defaultdict(list)
    streams = defaultdict(list)
    for r in rows:
        key = case(r)
        per_prompt[key[:3]].append(key)
        streams[(key[0], key[1], key[2], key[3], key[5])].append(r)
    audits = (
        {min(rs, key=lambda k: sha256(str(k).encode()).digest()) for rs in per_prompt.values()}
        if args.audit
        else set()
    )
    tasks = [(s, rs, audits & {case(r) for r in rs}, args) for s, rs in sorted(streams.items())]
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        for batch in workers.map(replay, tasks):
            records.extend(batch)
            if len(records) % 32 == 0:
                print(f"{len(records)} / {len(rows)} groups", flush=True)
    if len(records) != len(rows) or {case(r) for r in records} != {case(r) for r in rows}:
        raise ArithmeticError("replay result identity mismatch")
    records.sort(key=case)
    with args.output.open("wb") as out, gzip.GzipFile(fileobj=out, filename="", mode="wb", mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf8") as f:
            for row in records:
                f.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
    summary = dict(
        groups=len(records),
        directions_sha256=DICTIONARY_SHA,
        mass_ledger_sha256=MASS_SHA,
        groups_sha256=digest(args.output),
        page_rows=PAGE,
        base_bytes_per_page=BASE.itemsize,
        extra_mixed_bytes_per_page=MIXED.itemsize,
        coordinate_dictionary_bytes=RANK,
        norm_pair_bytes=16,
        block_state_bytes_per_page=8 * (6 * (WIDTH + 5) + WIDTH + 1),
        panels=report(records),
    )
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original", required=True, type=Path)
    p.add_argument("--follow-up", required=True, type=Path)
    p.add_argument("--ladder", required=True, type=Path)
    p.add_argument("--artifacts", default=Path(__file__).resolve().parents[1] / "artifacts", type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--summary", required=True, type=Path)
    p.add_argument("--workers", default=2, type=int)
    p.add_argument("--limit", type=int)
    p.add_argument("--audit", action="store_true")
    run(p.parse_args())


if __name__ == "__main__":
    main()
