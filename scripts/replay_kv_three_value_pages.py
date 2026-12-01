#!/usr/bin/env python3
"""Compare mean-only, 66-byte E8 and raw page choices under a shared six-head certificate."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from functools import cache
import gzip
from hashlib import sha256
import io
import itertools
import json
from math import ceil
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from analyze_kv_lattice_frontier import identity, read_groups
from kv_cert_intervals import down, norm_bounds, positive_sum_bounds, scores, up
from kv_cert_reference import dense_reference_bounds
from kv_e8_neighborhood import refit_scale
from kv_e8_short import ShortCodec
from kv_tail_page_gate import GateReads, Running, exact_slice
from kv_trace_provenance import cohort_manifest
from probe_kv_page_value_streaming import scale_bounds
from replay_kv_coded_value_scan import NUMERIC_BUDGET
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_e8_neighborhood import read_trace
from replay_kv_page_lookahead import (
    ARTIFACTS,
    BUDGET,
    BUFFER,
    CHOICES,
    HEADS,
    HEADER_BYTES,
    NORM_BYTES,
    PAGE,
    RAW_ROW_BYTES,
    SHORT_BYTES,
    STATE,
    TILE,
    WIDTH,
    cold_block_extra,
    dense_fallback,
    line_bytes,
    pack_headers,
    read_choices,
    stage_page,
)
from replay_kv_page_value_residuals import IDENTITY, ResidualPages, box_radius, page_contributions, seal
from replay_kv_refined_key_scan import TARGET, Values, weight_certificate
from replay_kv_tail_page_gate import FRONT, MIXED, OLD, certificate, decode_keys, digest, stats, verify_price


EXTRA = np.dtype([("words", "<u2", WIDTH), ("charge", "<f8", HEADS)])
PRICES = np.array([0, SHORT_BYTES, RAW_ROW_BYTES])
NAMES = ("mean", "e8", "raw")


@dataclass
class ChoiceReads(GateReads):
    mean_pages: int = 0
    mean_bits: int = 0
    mean_header_bytes: int = 0


@cache
def options(n):
    return np.array(list(itertools.product(range(3), repeat=n)), dtype=np.int8)


def window_choice(prior, mean, e8, mass):
    acts = options(len(mean))
    error = np.broadcast_to(prior, (len(acts), HEADS)).copy()
    for i in range(len(mean)):
        error = np.where(acts[:, i, None] == 0, up(error + mean[i]), error)
        error = np.where(acts[:, i, None] == 1, up(error + e8[i]), error)
    peak = up(error / mass).max(axis=1)
    valid = peak <= BUDGET
    if not np.any(valid):
        raise ArithmeticError("no affordable chronological choice after pivot rounding")
    best = np.lexsort((np.arange(len(acts)), peak, PRICES[acts].sum(axis=1), ~valid))[0]
    return acts[best], error[best]


def mean_numerator(gate, p, words):
    """Exact BF16 page mean times the page mass interval; zero row payloads."""
    a, b = scale_bounds(p["pivot"], gate.state["pivot"])
    lo = np.maximum(0.0, down(positive_sum_bounds(p["lo"])[0] * a))
    hi = up(positive_sum_bounds(p["hi"])[1] * b)
    x = expand_bf16(words)
    left = down(np.where(x < 0.0, hi[:, None], lo[:, None]) * x)
    right = up(np.where(x < 0.0, lo[:, None], hi[:, None]) * x)
    gate.state["num_lo"] = down(gate.state["num_lo"] + left)
    gate.state["num_hi"] = up(gate.state["num_hi"] + right)


def stream(query, n, cap, read_key, header, read_value, reads):
    sealed = n // PAGE
    buf, extra = np.empty(4, dtype=BUFFER), np.empty(4, dtype=EXTRA)
    gate = Running(n, cap[0], read_value, reads)
    exact_slice(buf[0], query, sealed * PAGE, n + 1, read_key, reads)
    gate.add_masses(buf[:1])
    gate.value(buf[0], sealed * PAGE, n + 1, False)
    gate.boundary()
    for first in range(0, sealed, 4):
        count = min(4, sealed - first)
        for i in range(count):
            page = first + i
            p = buf[i]
            stage_page(p, query, page, n, cap[0], False, read_key, lambda j: header("e8", j), reads)
            words, radius, sigma = header("mean", page)
            reads.headers += HEADER_BYTES
            reads.mean_header_bytes += HEADER_BYTES
            extra[i]["words"] = words
            raw_header = ResidualPages(
                expand_bf16(words)[None, :], np.array([radius]), np.array([sigma]), np.array([sigma])
            )
            extra[i]["charge"] = up(page_contributions(p["lo"], p["hi"], raw_header, cap[0])[:, 0] * p["mass_lo"])
        active = buf[:count]
        gate.add_masses(active)
        factor = scale_bounds(active["pivot"], gate.state["pivot"])[1]
        act, gate.state["error"] = window_choice(
            gate.state["error"], up(extra["charge"][:count] * factor), gate.charges(active), gate.denominator()
        )
        for i, p in enumerate(active):
            page = first + i
            if act[i] == 0:
                mean_numerator(gate, p, extra[i]["words"])
                reads.mean_pages += 1
                reads.mean_bits |= 1 << page
            else:
                gate.release(p, page, act[i] == 1)
        gate.verify_gate()
        gate.boundary()
    return gate.result()


def residual(act, mean, e8):
    return positive_sum_bounds(np.where(act == 0, mean, np.where(act == 1, e8, 0.0)))[1]


def global_choice(mean, e8):
    """A fractional proposal, then an outward-checked integral assignment."""
    n = mean.shape[1]
    if n == 0:
        return np.empty(0, dtype=np.uint8), True
    identity_rows = np.eye(n)
    g = np.c_[mean, e8]
    objective = -np.repeat([RAW_ROW_BYTES, RAW_ROW_BYTES - SHORT_BYTES], n)
    opt = linprog(
        objective,
        A_ub=np.vstack([g, np.c_[identity_rows, identity_rows]]),
        b_ub=np.r_[np.full(HEADS, BUDGET - 1e-8), np.ones(n)],
        bounds=(0.0, 1.0),
        method="highs",
    )
    act = np.full(n, 2, dtype=np.uint8)
    if opt.success:
        act[opt.x[n:] > 1.0 - 1e-9] = 1
        act[opt.x[:n] > 1.0 - 1e-9] = 0
    while np.any(residual(act, mean, e8) > BUDGET):
        charges = np.where(act == 0, mean, np.where(act == 1, e8, 0.0))
        act[np.argmax(charges.max(axis=0))] = 2
    for i in np.flatnonzero(act == 2):
        for proposed in (0, 1):
            act[i] = proposed
            if np.all(residual(act, mean, e8) <= BUDGET):
                break
            act[i] = 2
    return act, bool(opt.success)


def global_run(query, n, cap, keys, raw, headers, codec, choice, payload, reads):
    score = scores(query, keys[: n + 1])
    lo, hi = shifted_weights(score, score[1].max(axis=1))
    pages = {name: h.prefix(n) for name, h in headers.items()}
    reads.headers += 2 * (n // PAGE) * HEADER_BYTES
    reads.mean_header_bytes += (n // PAGE) * HEADER_BYTES
    c = {name: page_contributions(lo, hi, h, cap[0]) for name, h in pages.items()}
    act, success = global_choice(c["mean"], c["e8"])
    res = residual(act, c["mean"], c["e8"])
    grid = np.arange((n // PAGE) * PAGE).reshape(-1, PAGE)
    represented = np.empty((n + 1, WIDTH))
    radius = np.zeros(n + 1)
    for i in np.flatnonzero(act == 0):
        represented[grid[i]] = pages["mean"].mean[i]
        reads.mean_pages += 1
        reads.mean_bits |= 1 << int(i)
    if np.any(act == 1):
        short_rows = grid[act == 1]
        data = payload[short_rows.ravel()]
        reads.short += data.nbytes
        mid = pages["e8"].mean[act == 1, None, :]
        corrected = codec.decode(data, choice).reshape(*short_rows.shape, WIDTH) + mid
        represented[short_rows] = corrected
        radius[short_rows] = norm_bounds(
            np.where(mid == 0.0, 0.0, box_radius(corrected, down(corrected), up(corrected)))
        )[1]
    raw_rows = np.r_[grid[act == 2].ravel(), np.arange(grid.size, n)]
    reads.raw += raw[raw_rows].nbytes
    reads.raw_pages += int((act == 2).sum())
    reads.audited_raw_bits |= sum(1 << int(i) for i in np.flatnonzero(act == 2))
    represented[raw_rows] = expand_bf16(raw[raw_rows])
    represented[n] = expand_bf16(raw[n])
    base = weight_certificate(lo, hi, Values(represented, norm_bounds(represented)[1], radius, *cap))
    upper = up(base.upper + res)
    if (
        not np.all((res <= BUDGET) & (base.upper <= down(NUMERIC_BUDGET)) & (upper <= TARGET))
        or not np.isfinite(base.output).all()
    ):
        raise ArithmeticError("global ternary output failed the directed allowance")
    return (base.output, upper, base.upper, res), success


def pilot(artifacts):
    old = {identity(r) for r in map(json.loads, (artifacts / OLD).read_text().splitlines())}
    fr, mixed = read_groups(artifacts / FRONT), read_groups(artifacts / MIXED)
    near = {k for k, r in fr.items() if r["uncovered_48"] == "1"}
    strata = defaultdict(list)
    for k, r in fr.items():
        if k in old or k in near or r["uncovered_44"] != "1":
            continue
        tier = "46" if r["uncovered_46"] == "1" else "44"
        strata[(k[0], k[1], tier)].append(k)
    sample = set()
    for s, keys in sorted(strata.items()):
        keyhash = lambda k: sha256(("K1b2 three choices | " + "|".join(k)).encode()).digest()
        sample.update(sorted(keys, key=keyhash)[:4])
    if (len(old), len(near), len(sample)) != (48, 35, 32) or old & near:
        raise ValueError("frozen, near-miss or stratified pilot rule changed")
    by_stream = defaultdict(list)
    for k in sorted(old | near | sample):
        row = fr[k]
        by_stream[k[:4] + (k[5],)].append(
            (
                k,
                k in old,
                k in near,
                k in sample,
                {b: row["uncovered_" + b] == "1" for b in ("44", "46", "48")},
                mixed[k],
            )
        )
    return by_stream


def run(task):
    stream_id, rows, root, artifacts, lib = task
    cohort, work, pid, layer, group = stream_id
    g = int(group)
    meta = cohort_manifest(artifacts, cohort)
    if meta[pid]["split"] != "evaluation" or meta[pid]["workload"] != work:
        raise ValueError("wrong held-out identity")
    (v, positions, qs, k), source_hash = read_trace(root, meta[pid], int(layer), meta, attention=True)
    nmax = max(int(item[0][4]) for item in rows)
    words = np.ascontiguousarray(k[: nmax + 1, g])
    keys, packed_keys = decode_keys(words, nmax)
    raw = np.ascontiguousarray(v[: nmax + 1, g])
    values = expand_bf16(raw)
    src = values[: nmax // PAGE * PAGE]
    codec = ShortCodec(lib)
    choice = read_choices(artifacts / CHOICES)["e8"]
    prepared = codec.transform(src)
    payload = refit_scale(codec, prepared, codec.encode_prepared(prepared, choice), choice)
    pages = {"mean": seal(src, np.zeros_like(src)), "e8": seal(src, codec.decode(payload, choice))}
    header_words = {name: pack_headers(h) for name, h in pages.items()}
    out = []
    for key, frozen, near, stratified, miss, prices in rows:
        n = int(key[4])
        sealed = n // PAGE
        price, aligned = verify_price(packed_keys, n, prices)
        query = expand_bf16(qs[positions.tolist().index(n), 6 * g : 6 * (g + 1)])
        cap = tuple(float(x.max()) for x in norm_bounds(values[: n + 1]))
        reference = dense_reference_bounds(query, keys[: n + 1], values[: n + 1])
        row = {
            **dict(zip(IDENTITY, key, strict=True)),
            "frozen": frozen,
            "near": near,
            "stratified": stratified,
            "previously_uncovered": miss,
            "source_layer_sha256": source_hash,
            "dense_bytes": 512 * n,
            "mixed_key_bytes": price,
            "mixed_key_128_bytes": aligned,
            "scale_refit_payload_sha256": digest(payload[: sealed * PAGE]),
            "headers_sha256": {v: digest(h[:sealed]) for v, h in header_words.items()},
            "methods": {},
        }

        def read_k(a, b):
            if not 0 <= a < b <= n + 1 or b - a > PAGE:
                raise ValueError("invalid exact key extent")
            return expand_bf16(words[a:b]) if a >= sealed * PAGE else keys[a:b]

        def read_h(name, j):
            if not 0 <= j < sealed:
                raise ValueError("unsealed value header")
            h = header_words[name][j]
            return h["mean"], h["radius"], h["sigma"]

        def read_v(coded, a, b):
            if not 0 <= a < b <= n + 1 or b - a > TILE:
                raise ValueError("invalid value tile")
            if coded:
                p = payload[a:b]
                return codec.decode(p, choice), p.nbytes
            return expand_bf16(raw[a:b]), raw[a:b].nbytes

        for method in ("tail_window4", "global_lp_mask"):
            reads = ChoiceReads()
            success, retry = None, False
            try:
                if cap[1] == 0.0:
                    reads.key_passes = 0
                    result = (np.zeros((HEADS, WIDTH)), *(np.zeros(HEADS) for _ in range(3)))
                elif method == "tail_window4":
                    result = stream(query, n, cap, read_k, read_h, read_v, reads)
                else:
                    result, success = global_run(query, n, cap, keys, raw, pages, codec, choice, payload, reads)
            except ArithmeticError:
                retry = True
                result = dense_fallback(query, n, cap[0], read_k, read_v, reads)
            proof = certificate(result, reference)
            if (
                reads.key_passes
                and not retry
                and (
                    reads.headers != sealed * 2 * HEADER_BYTES
                    or reads.raw != (reads.raw_pages * PAGE + n % PAGE) * RAW_ROW_BYTES
                    or reads.short != (sealed - reads.raw_pages - reads.mean_pages) * PAGE * SHORT_BYTES
                )
            ):
                raise ArithmeticError("three-tier choices disagree with physical payload reads")
            bill = price * reads.key_passes + NORM_BYTES + reads.headers + reads.raw + reads.short
            e8_headers = reads.headers - reads.mean_header_bytes
            columns = aligned * reads.key_passes + sum(
                line_bytes(b, 128)
                for b in (NORM_BYTES, e8_headers, reads.mean_header_bytes, reads.raw, reads.short)
            )
            full_short = ceil(reads.short / (PAGE * SHORT_BYTES)) * PAGE * SHORT_BYTES
            hc, sc = cold_block_extra(e8_headers, full_short, 4)
            hc += cold_block_extra(reads.mean_header_bytes, 0, 4)[0]
            state_spill = 2 * STATE.itemsize * reads.state_handoffs
            if retry:
                state_spill += 2 * STATE.itemsize * int(reads.commits > 0)
                state_spill += 2 * (ceil((n + 1) / PAGE) - 1) * (HEADS * 68 + STATE.itemsize)
            maskbytes = (sealed + 7) // 8
            row["methods"][method] = {
                **proof,
                "mean_pages": reads.mean_pages,
                "raw_pages": reads.raw_pages,
                "mean_mask_hex": reads.mean_bits.to_bytes(maskbytes, "little").hex(),
                "raw_mask_hex": reads.audited_raw_bits.to_bytes(maskbytes, "little").hex(),
                "key_passes": reads.key_passes,
                "mean_and_e8_header_bytes": reads.headers,
                "raw_bytes": reads.raw,
                "short_bytes": reads.short,
                "backing_bytes": bill,
                "aligned_bytes": columns,
                "cold_aligned_bytes": columns + hc + sc,
                "endpoint_spill_bytes": 2 * 2 * HEADS * 8 * n * (int(reads.key_passes > 0) + int(retry)),
                "commit_state_spill_bytes": state_spill if method == "tail_window4" else None,
                "global_proposal_succeeded": success,
                "fallback": retry,
            }
        out.append(row)
    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original", type=Path)
    cli.add_argument("follow_up", type=Path)
    cli.add_argument("library", type=Path)
    cli.add_argument("ledger", type=Path)
    cli.add_argument("summary", type=Path)
    cli.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    cli.add_argument("--workers", type=int, default=2)
    args = cli.parse_args()
    roots = {"original": args.original, "follow-up": args.follow_up}
    work = [(k, v, roots[k[0]], args.artifacts, args.library.resolve()) for k, v in pilot(args.artifacts).items()]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for f in as_completed([pool.submit(run, task) for task in work]):
            rows.extend(f.result())
            print(f"{len(rows)}/115 audited groups", flush=True)
    rows.sort(key=identity)
    if len(rows) != 115 or len({identity(r) for r in rows}) != len(rows):
        raise ValueError("incomplete three-choice pilot")
    with args.ledger.open("wb") as handle, gzip.GzipFile(filename="", fileobj=handle, mode="wb", mtime=0) as z:
        with io.TextIOWrapper(z, encoding="utf-8", newline="") as s:
            for r in rows:
                s.write(json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n")
    summary = {}
    for panel in ("frozen", "near", "stratified", "stratified_46", "stratified_44_only"):
        rs = [
            r
            for r in rows
            if (
                r["stratified"] and r["previously_uncovered"]["46"] == (panel == "stratified_46")
                if panel.startswith("stratified_")
                else r[panel]
            )
        ]
        dense = [r["dense_bytes"] for r in rs]
        summary[panel] = {"n": len(rs)}
        for method in ("tail_window4", "global_lp_mask"):
            ms = [r["methods"][method] for r in rs]
            summary[panel][method] = {
                f: stats([m[f] for m in ms], dense)
                for f in ("backing_bytes", "aligned_bytes", "cold_aligned_bytes")
            }
            summary[panel][method].update(
                mean_pages=sum(m["mean_pages"] for m in ms),
                raw_pages=sum(m["raw_pages"] for m in ms),
                max_upper=max(max(m["upper"]) for m in ms),
                max_directed=max(max(m["dense_directed_upper"]) for m in ms),
                fallbacks=sum(m["fallback"] for m in ms),
                at_44=sum(100 * m["backing_bytes"] <= 44 * d for m, d in zip(ms, dense, strict=True)),
                aligned_at_44=sum(100 * m["aligned_bytes"] <= 44 * d for m, d in zip(ms, dense, strict=True)),
                cold_at_44=sum(100 * m["cold_aligned_bytes"] <= 44 * d for m, d in zip(ms, dense, strict=True)),
                with_endpoint_spill=stats([m["backing_bytes"] + m["endpoint_spill_bytes"] for m in ms], dense),
            )
    summary.update(
        ledger_sha256=sha256(args.ledger.read_bytes()).hexdigest(),
        additional_buffer_bytes_per_page=EXTRA.itemsize,
        sources_sha256={
            f: sha256((args.artifacts / f).read_bytes()).hexdigest()
            for f in (
                OLD,
                FRONT,
                MIXED,
                CHOICES,
                "kv_decoder_trace_manifest_16k.json",
                "kv_decoder_trace_manifest_16k_follow_up.json",
            )
        },
    )
    args.summary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def self_check():
    mean = np.zeros((3, HEADS))
    e8 = np.zeros_like(mean)
    mean[:, 0] = (0.01, 0.2, 0.2)
    e8[:, 0] = (0.005, 0.01, 0.2)
    act, error = window_choice(np.zeros(HEADS), mean, e8, np.ones(HEADS))
    assert act.tolist() == [0, 1, 2] and max(error) < BUDGET
    act, ok = global_choice(mean.T, e8.T)
    assert ok and act.tolist() == [0, 1, 2]
    n = 5 * PAGE + 3
    q, keys = np.zeros((HEADS, WIDTH)), np.zeros((n + 1, WIDTH))
    values = np.zeros_like(keys)
    values[:, 0] = np.repeat([0.25, -0.5, 1.0, -0.125, 0.5, -1.0], PAGE)[: n + 1]
    cap = tuple(float(x.max()) for x in norm_bounds(values))
    h = pack_headers(seal(values[: 5 * PAGE], np.zeros_like(values[: 5 * PAGE])))

    def header(name, j):
        data = h[j]
        return data["mean"], data["radius"], data["sigma"]

    def data(coded, a, b):
        assert not coded and a >= 5 * PAGE
        return values[a:b], (b - a) * RAW_ROW_BYTES

    reads = ChoiceReads()
    out = stream(q, n, cap, lambda a, b: keys[a:b], header, data, reads)
    certificate(out, dense_reference_bounds(q, keys, values))
    assert reads.mean_pages == 5 and reads.raw == 3 * RAW_ROW_BYTES
    assert reads.short == 0 and reads.headers == 10 * HEADER_BYTES
    print("Three-tier choices and zero-payload mean numerators passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["self-check"]:
        self_check()
    else:
        main()
