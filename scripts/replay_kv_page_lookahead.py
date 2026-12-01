#!/usr/bin/env python3
"""Test bounded chronological page selection on the 48 pinned streaming groups."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
from itertools import chain
import json
from math import ceil
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    down, exp_bounds, iter_bf16_dots, norm_bounds, positive_sum_bounds, scores, shifted_dot_bounds, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_short import SHORT_BYTES, ShortCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from probe_kv_page_value_streaming import Accumulator, LAYERS, SAMPLE, read_choices, read_controls, scale_bounds
from replay_kv_coded_value_scan import VALUE_BUDGET
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_joint_summary import EPS, FLOOR
from replay_kv_lattice_finite_groups import key_roundtrip
from replay_kv_page_value_residuals import (
    HEADER_BYTES, IDENTITY, NORM_BYTES, PAGE, RAW_ROW_BYTES, WIDTH, ResidualPages, page_contributions, seal,
)
from replay_kv_refined_key_scan import line_bytes


HEADS, TILE = 6, 16
BUDGET = float(down(VALUE_BUDGET))
ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
CHOICES = "kv_decoder_e8_short_calibration_16k.json"
GLOBAL = "kv_decoder_page_value_residuals_groups_16k.jsonl.gz"
ONE = "kv_decoder_page_value_streaming_probe_16k.jsonl"

# Float data that must survive from one window to the next. The first
# window initializes pivot directly, so no -infinity is ever exponentiated.
STATE = np.dtype([("num_lo", "<f8", (HEADS, WIDTH)), ("num_hi", "<f8", (HEADS, WIDTH)),
                  ("mass_lo", "<f8", HEADS), ("mass_hi", "<f8", HEADS),
                  ("pivot", "<f8", HEADS), ("error", "<f8", HEADS)])
# Across staging and selection, each page retains two weight endpoints per
# row/head, its pivot, mass pair, pre-normalized residual and packed BF16 mean.
# After forming the window mass, the two mass fields hold the pivot factors.
BUFFER = np.dtype([("lo", "<f8", (HEADS, PAGE)), ("hi", "<f8", (HEADS, PAGE)),
                   ("pivot", "<f8", HEADS), ("mass_lo", "<f8", HEADS),
                   ("mass_hi", "<f8", HEADS), ("charge", "<f8", HEADS), ("mean", "<u2", WIDTH)])
WORK = np.dtype([("value_lo", "<f8", (TILE, WIDTH)), ("value_hi", "<f8", (TILE, WIDTH)),
                 ("part", "<f8", (TILE, WIDTH)), ("left", "<f8", (HEADS, WIDTH)),
                 ("right", "<f8", (HEADS, WIDTH)), ("temp", "<f8", (HEADS, WIDTH)),
                 ("negative", "?", (HEADS, WIDTH))])


def outward(x, upper):
    np.nextafter(x, np.inf if upper else -np.inf, out=x)


def scale_signed(left, right, lower, upper, work):
    for a, neg, pos, is_upper in ((left, upper, lower, False), (right, lower, upper, True)):
        np.less(a, 0., out=work["negative"])
        np.copyto(work["temp"], pos[:, None])
        np.copyto(work["temp"], neg[:, None], where=work["negative"])
        np.multiply(a, work["temp"], out=a)
        outward(a, is_upper)


def add_tile(state, lo, hi, rows, mean, factor, work):
    """Signed directed dot products using one decoded tile and fixed work arrays."""
    n = len(rows)
    if n > TILE or rows.shape != (n, WIDTH) or lo.shape != hi.shape or lo.shape != (HEADS, n):
        raise ValueError("invalid weight or value tile")
    if mean is None:
        left = right = rows
    else:
        left, right = work["value_lo"][:n], work["value_hi"][:n]
        np.add(rows, mean, out=left)
        np.copyto(right, left)
        outward(left, False)
        outward(right, True)
    height = max(float(right.max()), -float(left.min()))
    # Each of the two same-sign dots and their addition uses the same
    # absolute roundoff bound as the published streaming numerator.
    magnitude = up(n * up(hi.max(axis=1) * height))
    radius = up(up(16 * (n + 4) * EPS * magnitude) + FLOOR)[:, None]
    part, temp = work["part"][:n], work["temp"]
    for v, positive, negative, dest, is_upper in (
        (left, lo, hi, work["left"], False), (right, hi, lo, work["right"], True),
    ):
        np.maximum(v, 0., out=part)
        np.matmul(positive, part, out=dest)
        np.minimum(v, 0., out=part)
        np.matmul(negative, part, out=temp)
        np.add(dest, temp, out=dest)
        np.add(dest, radius if is_upper else -radius, out=dest)
        outward(dest, is_upper)
    scale_signed(work["left"], work["right"], *factor, work)
    for name, piece, high in (("num_lo", work["left"], False), ("num_hi", work["right"], True)):
        np.add(state[name], piece, out=state[name])
        outward(state[name], high)


@dataclass
class Reads:
    headers: int = 0
    raw: int = 0
    short: int = 0
    key_passes: int = 1
    raw_pages: int = 0
    commits: int = 0
    max_prefix: float = 0.
    peak_decoded: int = 0
    peak_value_input: int = 0
    # Audit output only. A serving call can discard decisions after each window.
    audited_raw_bits: int = 0


def choose_pages(prior, charges, mass):
    """Enumerate at most 16 masks. A set must satisfy the budget on all heads."""
    n = len(charges)
    best = None
    for coded in range(1 << n):
        error = prior.copy()
        for i in range(n):
            if coded & (1 << i):
                error = up(error + charges[i])
        normalized = up(error / mass)
        if np.any(normalized > BUDGET) or not np.isfinite(normalized).all():
            continue
        # First maximize coded pages. For equal counts preserve as much
        # slack as possible in the most heavily charged head.
        score = (-coded.bit_count(), float(normalized.max()), coded)
        if best is None or score < best[0]:
            best = (score, coded, error)
    if best is None:
        raise ArithmeticError("no admissible window mask after outward rescaling")
    return best[1], best[2]


def accumulate_page(state, p, start, stop, coded, read_value, reads, n, work):
    mean = expand_bf16(p["mean"]) if coded else None
    length = stop - start
    factor = p["mass_lo"], p["mass_hi"]
    for i in range(0, length, TILE):
        j = min(i + TILE, length)
        # The last visible pair is local. The historical raw tail precedes it.
        historical = max(0, min(start + j, n) - (start + i))
        rows, payload_bytes = read_value(coded, start + i, start + j)
        expected = (j - i) * (SHORT_BYTES if coded else RAW_ROW_BYTES)
        if payload_bytes != expected:
            raise ValueError("the value read size differs from its physical row format")
        if coded:
            reads.short += historical * SHORT_BYTES
        else:
            reads.raw += historical * RAW_ROW_BYTES
        reads.peak_decoded = max(reads.peak_decoded, rows.nbytes)
        reads.peak_value_input = max(reads.peak_value_input, payload_bytes)
        add_tile(state, p["lo"][:, i:j], p["hi"][:, i:j], rows, mean, factor, work)


def finish(state, cap_lo, reads):
    result = Accumulator(state["num_lo"], state["num_hi"], state["error"],
                         reads.raw_pages, reads.max_prefix)
    return result.result(state["mass_lo"], state["mass_hi"], cap_lo)


def stage_page(p, query, page, n, cap_lo, tail, read_key, read_header, reads):
    start, stop = page * PAGE, (n + 1 if tail else (page + 1) * PAGE)
    interval = scores(query, read_key(start, stop))
    pivot = interval[1].max(axis=1)
    lo, hi = shifted_weights(interval, pivot)
    lower, upper = positive_sum_bounds(lo)[0], positive_sum_bounds(hi)[1]
    if not np.all((lower > 0.) & np.isfinite(upper)):
        raise ArithmeticError("ordinary page score interval lost its lower mass")
    p["lo"][:, :stop - start], p["hi"][:, :stop - start] = lo, hi
    p["pivot"], p["mass_lo"], p["mass_hi"] = pivot, lower, upper
    if not tail:
        mean_words, radius, sigma = read_header(page)
        reads.headers += mean_words.nbytes + np.asarray([radius, sigma], dtype="<f8").nbytes
        p["mean"] = mean_words
        h = ResidualPages(expand_bf16(mean_words)[None, :], np.array([radius]), np.array([sigma]), np.array([sigma]))
        p["charge"] = up(page_contributions(lo, hi, h, cap_lo)[:, 0] * lower)


def stream(query, n, cap_lo, window, read_key, read_header, read_value, reads):
    if window not in (1, 2, 4) or not 0. < cap_lo < np.inf:
        raise ValueError("expected a published window width and a positive finite norm endpoint")
    buf, state, work = np.empty(window, dtype=BUFFER), np.zeros((), dtype=STATE), np.empty((), dtype=WORK)
    sealed = n // PAGE
    # The unsealed tail and local pair are always consumed as a separate
    # final raw window. This preserves the one-page control's information set.
    for first in chain(range(0, sealed, window), (sealed,)):
        tail = first == sealed
        count = 1 if tail else min(window, sealed - first)
        for offset in range(count):
            stage_page(buf[offset], query, first + offset, n, cap_lo, tail, read_key, read_header, reads)
        active = buf[:count]
        pivot = active["pivot"].max(axis=0)
        if reads.commits:
            pivot = np.maximum(state["pivot"], pivot)
            previous = scale_bounds(state["pivot"], pivot)
        else:
            previous = (np.ones(HEADS),) * 2
        state["pivot"] = pivot
        state["mass_lo"] = down(state["mass_lo"] * previous[0])
        state["mass_hi"] = up(state["mass_hi"] * previous[1])
        state["error"] = up(state["error"] * previous[1])
        scale_signed(state["num_lo"], state["num_hi"], *previous, work)
        for p in active:
            factor = scale_bounds(p["pivot"], pivot)
            state["mass_lo"] = np.maximum(0., down(state["mass_lo"] + down(p["mass_lo"] * factor[0])))
            state["mass_hi"] = up(state["mass_hi"] + up(p["mass_hi"] * factor[1]))
            p["mass_lo"], p["mass_hi"] = factor
            if not tail:
                p["charge"] = up(p["charge"] * factor[1])
        if not np.all((state["mass_lo"] > 0.) & np.isfinite(state["mass_hi"])):
            raise ArithmeticError("ordinary window mass interval is unusable")
        if tail:
            coded = 0
        else:
            coded, state["error"] = choose_pages(state["error"], active["charge"], state["mass_lo"])
            reads.raw_pages += count - coded.bit_count()
            reads.audited_raw_bits |= ((1 << count) - 1 - coded) << first
        reads.max_prefix = max(reads.max_prefix, float(up(state["error"] / state["mass_lo"]).max()))
        for offset, p in enumerate(active):
            page = first + offset
            start, stop = page * PAGE, (n + 1 if tail else (page + 1) * PAGE)
            accumulate_page(state, p, start, stop, bool(coded & (1 << offset)), read_value, reads, n, work)
        reads.commits += 1
    return finish(state, cap_lo, reads)


def dense_fallback(query, n, cap_lo, read_key, read_value, reads):
    """Two exact key passes and one raw value pass, with a single page of scratch."""
    # BF16 exact dots use units of 2^-266. Keep just six maximum integers
    # across pages in pass one. Pass two anchors every exponent to that maximum.
    starts = range(0, n + 1, PAGE)
    peak = None
    reads.key_passes += 2
    for a in starts:
        b = min(n + 1, a + PAGE)
        _, dot = next(iter_bf16_dots(query, read_key(a, b)))
        local = dot.max(axis=1)
        peak = local if peak is None else np.maximum(peak, local)
    state, work, p = np.zeros((), dtype=STATE), np.empty((), dtype=WORK), np.empty((), dtype=BUFFER)
    p["mass_lo"], p["mass_hi"] = np.ones(HEADS), np.ones(HEADS)
    reads.max_prefix = 0.
    for a in starts:
        b = min(n + 1, a + PAGE)
        _, dot = next(iter_bf16_dots(query, read_key(a, b)))
        lo, hi = exp_bounds(*shifted_dot_bounds(dot, peak, WIDTH))
        p["lo"][:, :b - a], p["hi"][:, :b - a] = lo, hi
        state["mass_lo"] = np.maximum(0., down(state["mass_lo"] + positive_sum_bounds(lo)[0]))
        state["mass_hi"] = up(state["mass_hi"] + positive_sum_bounds(hi)[1])
        accumulate_page(state, p, a, b, False, read_value, reads, n, work)
    if not np.all(state["mass_lo"] > 0.):
        raise ArithmeticError("an exact maximizing row must retain positive mass")
    return finish(state, cap_lo, reads)


def execute(query, n, cap_lo, width, read_key, read_header, read_value, *, cap_hi=None):
    if cap_hi == 0.:
        if cap_lo != 0.:
            raise ValueError("the zero norm upper endpoint must have a zero lower endpoint")
        zero = np.zeros(HEADS)
        return (np.zeros((HEADS, WIDTH)), zero, zero, zero), Reads(key_passes=0), False
    reads = Reads()
    try:
        out = stream(query, n, cap_lo, width, read_key, read_header, read_value, reads)
        return out, reads, False
    except ArithmeticError:
        # The ledger charges a full first key pass even if an early page
        # triggered recovery. Keep all primary header and payload reads.
        out = dense_fallback(query, n, cap_lo, read_key, read_value, reads)
        return out, reads, True


HEADER = np.dtype([("mean", "<u2", WIDTH), ("radius", "<f8"), ("sigma", "<f8")])


def pack_headers(pages):
    records = np.empty(len(pages.sigma), dtype=HEADER)
    records["mean"] = pages.mean.astype(np.float32).view(np.uint32) >> 16
    records["radius"], records["sigma"] = pages.mean_radius, pages.sigma
    if records.itemsize != HEADER_BYTES or not np.array_equal(expand_bf16(records["mean"]), pages.mean):
        raise ValueError("sealed header does not match the published byte format")
    return records


def traffic(n, reads, width, key, aligned, fallback):
    backing = key * reads.key_passes + reads.headers + reads.raw + reads.short + NORM_BYTES
    aligned_cost = (aligned * reads.key_passes + line_bytes(reads.headers, 128) + line_bytes(reads.raw, 128)
                    + line_bytes(reads.short, 128) + line_bytes(NORM_BYTES, 128))
    # A failed attempt may already have reloaded its last committed state
    # before detecting the failure. Charge every completed primary handoff.
    boundaries = reads.commits if fallback else max(0, reads.commits - 1)
    # Fixed-size numerical state written once and read once per boundary.
    # The final partial tail/local window also needs the preceding state.
    state_traffic = 2 * STATE.itemsize * boundaries
    if fallback:
        # Drop a failed primary state. The extra key-only pass carries six
        # bounded integer maxima. The raw-value pass carries a numerical state.
        boundaries = ceil((n + 1) / PAGE) - 1
        state_traffic += 2 * boundaries * (HEADS * 68 + STATE.itemsize)
    sealed = n // PAGE
    if reads.key_passes and not fallback and (reads.headers != sealed * HEADER_BYTES
                         or reads.raw != (reads.raw_pages * PAGE + n % PAGE) * RAW_ROW_BYTES
                         or reads.short != (sealed - reads.raw_pages) * PAGE * SHORT_BYTES
                         or reads.commits != ceil(sealed / width) + 1):
        raise ValueError("chronological payload, commit or header counters disagree")
    # If all staged endpoints are externalized, each historical endpoint
    # is written/read once. W controls residency, not the number of scores.
    # For a primary fallback bound, conservatively price the entire failed
    # pass and the exact second score/value pass. The max-only scan has none.
    score_passes = int(reads.key_passes > 0) + int(fallback)
    endpoint_traffic = 2 * HEADS * 2 * 8 * n * score_passes
    return {
        "header_bytes": reads.headers, "raw_value_bytes": reads.raw, "short_value_bytes": reads.short,
        "norm_bytes": NORM_BYTES, "key_bytes": key * reads.key_passes, "key_passes": reads.key_passes,
        "primary_raw_pages": reads.raw_pages, "raw_page_reads": reads.raw_pages + sealed * int(fallback),
        "primary_raw_pages_hex": reads.audited_raw_bits.to_bytes((sealed + 7) // 8, "little").hex(),
        "backing_bytes": backing, "aligned_backing_bytes": aligned_cost,
        "primary_window_commits": reads.commits, "state_spill_bytes": state_traffic,
        "endpoint_spill_bytes": endpoint_traffic,
        "full_staged_record_spill_bytes": 2 * BUFFER.itemsize * (sealed + 1) * score_passes,
        "endpoint_buffer_bytes": width * 2 * HEADS * PAGE * 8,
        "whole_buffer_bytes": width * BUFFER.itemsize, "state_bytes": STATE.itemsize,
        "signed_dot_workspace_bytes": WORK.itemsize, "peak_decoded_value_tile_bytes": reads.peak_decoded,
        "peak_value_input_tile_bytes": reads.peak_value_input,
    }


def cold_block_extra(header_bytes, short_bytes, width):
    """Extra 128-byte loads if a shared line is lost between windows or tiles."""
    pages, partial_header = divmod(header_bytes, HEADER_BYTES)
    coded, partial_value = divmod(short_bytes, PAGE * SHORT_BYTES)
    if partial_header or partial_value:
        raise ValueError("cold-block sensitivity requires complete headers and coded pages")
    def cold_lines(rows, block, stride):
        return sum(line_bytes((start * stride) % 128 + min(block, rows - start) * stride, 128)
                   for start in range(0, rows, block))
    header_extra = cold_lines(pages, width, HEADER_BYTES) - line_bytes(header_bytes, 128)
    value_extra = coded * (cold_lines(PAGE, TILE, SHORT_BYTES) - PAGE * SHORT_BYTES)
    return header_extra, value_extra


def group(query, words, raw, headers, packed, codec, choices, control, old, norm):
    n = int(control["position"])
    keys, key_bytes = key_roundtrip(words[:n + 1])
    if key_bytes != control["key_bytes"]:
        raise ValueError("packed exact key scan differs from the matched ledger")
    reference = dense_reference_bounds(query, keys, expand_bf16(raw[:n + 1]))

    def read_key(first, last):
        if not 0 < last - first <= PAGE:
            raise ValueError("key window exceeded the allowed page")
        return keys[first:last]

    result = {}
    for name, choice in choices.items():
        def read_header(j):
            r = headers[name][j]
            return r["mean"], r["radius"], r["sigma"]

        def read_value(coded, first, last):
            if not 0 < last - first <= TILE:
                raise ValueError("value access exceeded the tile")
            if coded:
                payload = packed[name][first:last]
                return codec.decode(payload, choice), payload.nbytes
            payload = raw[first:last]
            return expand_bf16(payload), payload.nbytes

        for width in (1, 2, 4):
            (output, bound, numeric, error), reads, fallback = execute(
                query, n, norm[0], width, read_key, read_header, read_value, cap_hi=norm[1])
            directed = reference_error_bounds(output, reference)[1]
            if not np.all((0. <= directed) & (directed <= bound)):
                raise ArithmeticError("streamed output exceeded its independently directed dense bound")
            cost = traffic(n, reads, width, key_bytes, control["padded_key_bytes"], fallback)
            if width == 1:
                recorded = old["methods"][f"{name}/prefix"]
                if (cost["backing_bytes"] != recorded["backing_bytes"]
                        or cost["aligned_backing_bytes"] != recorded["aligned_backing_bytes"]
                        or cost["primary_raw_pages"] != recorded["raw_pages"] or fallback):
                    raise ValueError("one-page choices or byte charges differ from the published control")
            result[f"{name}/{width}"] = {**cost, "fallback": fallback,
                                          "max_commit_residual_upper": reads.max_prefix,
                                          "residual_upper": error.tolist(), "numeric_upper": numeric.tolist(),
                                          "upper": bound.tolist(), "dense_directed_upper": directed.tolist(),
                                          "output_sha256": sha256(output.astype("<f8", copy=False).tobytes()).hexdigest()}
    fields = (*IDENTITY, "dense_bytes", "key_bytes", "padded_key_bytes", "retention_floor")
    return {**{k: control[k] for k in fields}, "global": old["global_spectral"], "methods": result}


def replay(args):
    choices = read_choices(args.artifacts / CHOICES)
    codec = ShortCodec(args.library.resolve())
    controls = read_controls(args.artifacts / GLOBAL)
    old = {}
    for line in (args.artifacts / ONE).read_text().splitlines():
        row = json.loads(line)
        key = tuple(row[f] for f in IDENTITY)
        if key in old:
            raise ValueError("duplicate published streaming group")
        old[key] = row
    if len(old) != 48 or not old.keys() <= controls.keys():
        raise ValueError("expected 48 matched streaming groups")
    visited = set()
    with args.output.open("w", encoding="utf-8") as out:
        for cohort, root in (("original", args.original), ("follow-up", args.follow_up)):
            manifest = cohort_manifest(args.artifacts, cohort)
            for workload, prompt in SAMPLE[cohort].items():
                folder = root / prompt
                meta = json.loads((folder / "prompt.json").read_text())
                if meta["id"] != prompt or meta["workload"] != workload or meta["split"] != "evaluation":
                    raise ValueError(f"wrong local prompt identity in {folder}")
                hashes = prompt_layer_hashes(folder, meta, manifest)
                for layer in LAYERS:
                    path = folder / f"layer_{layer:02d}.npz"
                    with verified_layer(path, hashes) as trace:
                        kw, vw, qw = (trace[k] for k in ("k", "v", "q"))
                        positions = trace["query_positions"].tolist()
                    if (positions != meta["query_positions"] or kw.shape != vw.shape or kw.shape[1:] != (2, WIDTH)
                            or qw.shape != (len(positions), 12, WIDTH) or kw.shape[0] <= max(positions)
                            or any(x.dtype != np.uint16 for x in (kw, vw, qw))):
                        raise ValueError(f"pinned trace fields differ at {path}")
                    for g in range(2):
                        words = np.ascontiguousarray(kw[:, g])
                        raw = np.ascontiguousarray(vw[:, g])
                        values = expand_bf16(raw[:max(positions) + 1])
                        # Append-time prefix norm data and sealed page metadata.
                        norms = tuple(np.maximum.accumulate(ep) for ep in norm_bounds(values))
                        sealed = values[:max(positions) // PAGE * PAGE]
                        packed, headers = {}, {}
                        for name, choice in choices.items():
                            packed[name] = codec.encode(sealed, choice)
                            headers[name] = pack_headers(seal(sealed, codec.decode(packed[name], choice)))
                        for slot in (0, len(positions) - 1):
                            n = positions[slot]
                            key = cohort, workload, prompt, str(layer), str(n), str(g)
                            query = expand_bf16(qw[slot, 6 * g:6 * (g + 1)])
                            row = group(query, words, raw, headers, packed, codec, choices,
                                        controls[key], old[key], tuple(float(ep[n]) for ep in norms))
                            row["source_layer_sha256"] = hashes[path.name]
                            out.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
                            out.flush()
                            visited.add(key)
                            print(f"{len(visited)}/48 {prompt} L{layer} G{g} N{n}", flush=True)
    if visited != old.keys():
        raise ValueError("replay did not cover the 48 pinned streaming identities")


def summarize(args):
    with args.input.open("rt", encoding="utf-8") as source:
        rows = [json.loads(line) for line in source]
    baseline = {tuple(r[k] for k in IDENTITY): r for r in
                map(json.loads, (args.artifacts / ONE).read_text().splitlines())}
    if len(rows) != len(baseline) or len(rows) != 48 or {tuple(r[k] for k in IDENTITY) for r in rows} != baseline.keys():
        raise ValueError("expected the matched 48 streaming rows")
    for r in rows:
        old = baseline[tuple(r[k] for k in IDENTITY)]
        n = int(r["position"])
        methods = {f"{codec}/{window}" for codec in ("e8", "scalar") for window in (1, 2, 4)}
        if (r["dense_bytes"] != 512 * n or old["global_spectral"] != r["global"]
                or set(r["methods"]) != methods):
            raise ValueError("mismatched historical denominator or global control")
        for name, m in r["methods"].items():
            codec, width = name.split("/")
            bits = int.from_bytes(bytes.fromhex(m["primary_raw_pages_hex"]), "little")
            if bits.bit_length() > n // PAGE or bits.bit_count() != m["primary_raw_pages"]:
                raise ValueError("chronological raw mask and elected page count differ")
            if width == "1" and old["methods"][f"{codec}/prefix"]["backing_bytes"] != m["backing_bytes"]:
                raise ValueError("published one-page control differs")
            num, err, actual = (np.asarray(m[k]) for k in ("numeric_upper", "residual_upper", "dense_directed_upper"))
            if (not np.array_equal(up(num + err), m["upper"]) or len(actual) != HEADS
                    or not np.all((0. <= actual) & (actual <= m["upper"])) or max(m["upper"]) >= .05
                    or m["backing_bytes"] != sum(m[k] for k in
                                                ("key_bytes", "header_bytes", "short_value_bytes", "raw_value_bytes", "norm_bytes"))):
                raise ValueError("incomplete six-head certificate or byte accounting")
    def panel(rs):
        panel = {}
        for name in rs[0]["methods"]:
            codec, width = name.split("/")
            methods = [r["methods"][name] for r in rs]
            global_cost = [r["global"][codec]["backing_bytes"] for r in rs]
            one = [r["methods"][f"{codec}/1"]["backing_bytes"] for r in rs]
            def stats(costs):
                shares = sorted(c / r["dense_bytes"] for c, r in zip(costs, rs, strict=True))
                return {"mean": sum(shares) / len(shares), "p95": shares[ceil(.95 * len(shares)) - 1],
                        "at_half": sum(100 * c <= 50 * r["dense_bytes"] for c, r in zip(costs, rs, strict=True)),
                        "at_48_percent": sum(100 * c <= 48 * r["dense_bytes"] for c, r in zip(costs, rs, strict=True))}
            bill = [m["backing_bytes"] for m in methods]
            panel[name] = {
                "groups": len(rs), "global": stats(global_cost), "resident_backing": stats(bill),
                "global_with_endpoint_spill": stats([cost + 2 * HEADS * 2 * 8 * int(r["position"])
                                                    for cost, r in zip(global_cost, rs, strict=True)]),
                "resident_aligned": stats([m["aligned_backing_bytes"] for m in methods]),
                "cold_window_headers_and_coded_tiles_aligned": stats([
                    m["aligned_backing_bytes"] + sum(cold_block_extra(m["header_bytes"], m["short_value_bytes"], int(width)))
                    for m in methods]),
                "with_commit_state_spill": stats([m["backing_bytes"] + m["state_spill_bytes"] for m in methods]),
                "with_endpoint_spill": stats([m["backing_bytes"] + m["endpoint_spill_bytes"] for m in methods]),
                "with_full_buffer_and_state_spill": stats([m["backing_bytes"] + m["full_staged_record_spill_bytes"]
                                                           + m["state_spill_bytes"] for m in methods]),
                "fewer_bytes_than_one": sum(b < x for b, x in zip(bill, one, strict=True)),
                "more_bytes_than_one": sum(b > x for b, x in zip(bill, one, strict=True)),
                "max_upper": max(max(m["upper"]) for m in methods),
                "max_directed_upper": max(max(m["dense_directed_upper"]) for m in methods),
                "max_numerical_upper": max(max(m["numeric_upper"]) for m in methods),
                "fallbacks": sum(m["fallback"] for m in methods),
            }
        return panel
    summary = {"groups": len(rows), "all": panel(rows),
               "high_floor": panel([r for r in rows if r["retention_floor"] > .8]),
               "workloads": {w: panel([r for r in rows if r["workload"] == w]) for w in ("pg19", "ruler")},
               "layout": {"state_bytes": STATE.itemsize, "per_page_buffer_bytes": BUFFER.itemsize,
                          "per_page_endpoints_bytes": HEADS * 2 * PAGE * 8, "value_tile_rows": TILE,
                          "signed_dot_workspace_bytes": WORK.itemsize, "header_bytes": HEADER.itemsize,
                          "peak_decoded_value_tile_bytes": max(m["peak_decoded_value_tile_bytes"]
                                                               for r in rows for m in r["methods"].values()),
                          "peak_value_input_tile_bytes": max(m["peak_value_input_tile_bytes"]
                                                             for r in rows for m in r["methods"].values())},
               "inputs_sha256": {f: sha256((args.artifacts / f).read_bytes()).hexdigest()
                                 for f in (GLOBAL, ONE, CHOICES, "kv_decoder_trace_manifest_16k.json",
                                           "kv_decoder_trace_manifest_16k_follow_up.json")},
               "ledger_sha256": sha256(args.input.read_bytes()).hexdigest()}
    args.summary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


def self_check():
    # Competing first and second heads make the best window choice differ
    # from admitting the first eligible page greedily.
    charge = np.zeros((3, HEADS))
    charge[:, :2] = [[.044, 0.], [.023, .022], [.02, .02]]
    mask, upper = choose_pages(np.zeros(HEADS), charge, np.ones(HEADS))
    assert mask == 6 and np.max(upper) < BUDGET
    assert cold_block_extra(128 * HEADER_BYTES, PAGE * SHORT_BYTES, 1) == (14336, 768)
    assert cold_block_extra(128 * HEADER_BYTES, PAGE * SHORT_BYTES, 4) == (2048, 768)
    n = 3 * PAGE + 3
    values = np.zeros((n + 1, WIDTH))
    values[:, 0] = np.resize([1., -.5, .25], n + 1)
    values[:, 1] = np.resize([-.25, -.125, .5, .75], n + 1)
    raw = (values.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
    keys, query = np.zeros_like(values), np.zeros((HEADS, WIDTH))
    norm = float(norm_bounds(values)[0].max())
    mean = np.zeros(WIDTH)
    mean[:2] = [.5, -.0625]
    mean_words = (mean.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
    for extreme in (False, True):
        if extreme:
            keys[:, 0], keys[::2, 1] = 2.**60, 80.
            query[:, :2] = [2.**60, 1.]
        dense = dense_reference_bounds(query, keys, values)
        for w in (1, 2, 4):
            reads_key, seen = [], []
            def k(a, b):
                reads_key.append(a)
                return keys[a:b]
            def h(page):
                return mean_words, 0., 0.
            def v(coded, a, b):
                seen.append((a, b, coded, len(reads_key)))
                value = expand_bf16(raw[a:b])
                return value - mean if coded else value, (b-a) * (SHORT_BYTES if coded else RAW_ROW_BYTES)
            (out, bound, *_), reads, fallback = execute(query, n, norm, w, k, h, v)
            assert np.all(reference_error_bounds(out, dense)[1] <= bound)
            bill = traffic(n, reads, w, 10000, 10240, fallback)
            if extreme:
                assert fallback and bill["key_passes"] == 3 and bill["raw_value_bytes"] == n * RAW_ROW_BYTES
                assert not bill["short_value_bytes"] and not bill["header_bytes"]
            else:
                assert not fallback and bill["key_passes"] == 1 and reads_key == [0, PAGE, 2 * PAGE, 3 * PAGE]
                for a, b, coded, opened in seen:
                    page = a // PAGE
                    assert b - a <= TILE and opened == (min(3, (page // w + 1) * w) if page < 3 else 4)
                    assert coded == (page < 3)
    # Two successful primary commits precede a bad common logit. They keep
    # their header and short payload charges when every raw row is reread.
    keys[:2 * PAGE] = 0.
    (out, bound, *_), reads, retry = execute(query, n, norm, 1, k, h, v)
    bill = traffic(n, reads, 1, 10000, 10240, retry)
    assert retry and bill["key_passes"] == 3 and bill["header_bytes"] == 2 * HEADER_BYTES
    assert bill["short_value_bytes"] == 2 * PAGE * SHORT_BYTES and bill["raw_value_bytes"] == n * RAW_ROW_BYTES
    assert np.all(reference_error_bounds(out, dense_reference_bounds(query, keys, values))[1] <= bound)
    tiny = np.zeros_like(values)
    tiny[::2, 0], tiny[1::2, 0] = 2.**-133, -2.**-133
    def tiny_value(coded, a, b):
        return tiny[a:b], (b - a) * (SHORT_BYTES if coded else RAW_ROW_BYTES)
    def zero_header(_):
        return np.zeros(WIDTH, dtype=np.uint16), 0., 0.
    zero_keys, zero_query = np.zeros_like(keys), np.zeros_like(query)
    (out, bound, *_), _, retry = execute(zero_query, n, float(norm_bounds(tiny)[0].max()), 4,
                                         lambda a, b: zero_keys[a:b], zero_header, tiny_value)
    assert not retry and np.all(reference_error_bounds(out, dense_reference_bounds(zero_query, zero_keys, tiny))[1] <= bound)
    def forbidden(*_):
        raise AssertionError("a certified zero norm must avoid key, header and value reads")
    (out, bound, *_), reads, retry = execute(query, n, 0., 4, forbidden, forbidden, forbidden, cap_hi=0.)
    bill = traffic(n, reads, 4, 10000, 10240, retry)
    assert not np.any(out) and not np.any(bound) and not retry
    assert bill["backing_bytes"] == NORM_BYTES and bill["state_spill_bytes"] == bill["endpoint_spill_bytes"] == 0
    print(json.dumps({"competing_heads": True, "prefix_only_keys": True, "bounded_value_tiles": True,
                      "zero_norm_only": True, "common_offset_exact_raw_fallback": True,
                      "partial_attempt_reads_charged": True, "signed_subnormal_tile": True,
                      "directed_widths": [1, 2, 4]}, indent=2))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(required=True)
    commands.add_parser("self-check").set_defaults(func=lambda _: self_check())
    run = commands.add_parser("replay")
    for name in ("original", "follow_up", "library", "output"):
        run.add_argument(name, type=Path)
    run.set_defaults(func=replay)
    report = commands.add_parser("summarize")
    report.add_argument("input", type=Path)
    report.add_argument("summary", type=Path)
    report.set_defaults(func=summarize)
    for sub in (run, report):
        sub.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = cli.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
