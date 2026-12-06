#!/usr/bin/env python3
"""Replay centered value summaries with exact or progressively packed key scores."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from math import ceil
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    box_scores, distance_upper, down, exp_bounds, norm_bounds,
    positive_sum_bounds, scores, sqrt_upper, sum_bounds, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import rounded_residual
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_progressive_key_mass import Cache, serialized_pages, unpack

WIDTH = PAGE = 128
HEADS = 6
TARGET = 0.05
MANIFEST = Path("artifacts/kv_decoder_fresh_continuation_manifest.json")
DICTIONARY = Path("artifacts/kv_decoder_exact_exponents_16k.json")
SUMMARY_BYTES = 2 * WIDTH + 16
PAGE_STATE_BYTES = HEADS * 4 * 16
GLOBAL_STATE_BYTES = HEADS * (4 + WIDTH) * 16
SCAN_BATCH = 16
EPS = np.finfo(np.float64).eps
FLOOR = 2.0**-500


def aligned(n):
    return (n + 127) // 128 * 128


def norm_upper(x):
    return norm_bounds(x)[1]


def mid(lo, hi):
    return np.clip(lo * 0.5 + hi * 0.5, lo, hi)


def radius(point, lo, hi):
    return np.maximum(0.0, np.maximum(up(point - lo), up(hi - point)))


def positive_total_upper(x, axis=-1):
    return positive_sum_bounds(x, axis=axis)[1]


def mul(a, b):
    """Upper product of nonnegative endpoints."""
    return np.where((np.asarray(a) == 0) | (np.asarray(b) == 0), 0.0, up(a * b))


def close_interval(lo, hi, pivot):
    return exp_bounds(down(lo - pivot[:, None]), up(hi - pivot[:, None]))


@dataclass
class ValueSummary:
    center: np.ndarray
    center_error: np.ndarray
    operator: np.ndarray


def seal_values(v):
    """BF16 center with an outward centroid error and a 64-bit operator cap."""
    rows = v.shape[1]
    center = round_bf16(v.mean(axis=1))
    lo, hi = sum_bounds(v, axis=1)
    err = radius(center, down(lo / rows), up(hi / rows))
    err = np.where(np.all(v == center[:, None, :], axis=1), 0.0, err)
    diff = v - center[:, None, :]
    adiff = np.where(diff == 0, 0.0, up(np.abs(diff)))
    frobenius = norm_upper(adiff.reshape(len(v), -1))
    peak = adiff.max(axis=(1, 2))
    # One BF16 subtraction per entry, then a width-128 dot in binary64.
    # Nonzero exact differences have magnitude >= 2^-133. Enclose the
    # computed Gram entry errors, including rounded differences and reduction.
    gram = diff @ diff.transpose(0, 2, 1)
    guard = up(mul(32 * (WIDTH + 8) * EPS, mul(peak, peak)) + FLOOR)
    abs_gram = up(np.abs(gram) + guard[:, None, None])
    row_sum = positive_total_upper(abs_gram).max(axis=1)
    gram_frobenius = norm_upper(abs_gram.reshape(len(v), -1))
    # Centering at the true mean is an orthogonal projection. The norm of
    # the stored-center matrix bounds its result. Both caps bound the top
    # eigenvalue of the Gram matrix.
    operator = np.minimum(frobenius, sqrt_upper(np.minimum(row_sum, gram_frobenius)))
    return ValueSummary(center, norm_upper(err), operator)


@dataclass
class Prefix:
    lower: np.ndarray
    upper: np.ndarray
    initial_bytes: np.ndarray
    exact_bytes: np.ndarray
    directory_bytes: int


def seal_key_prefix(key_words, dictionary):
    """Model the same split lossless exponent format as the key-only reader.

    Decoding the extrema represents precisely the key information visible
    after the initial stream. The charged backing includes the physical
    prefix, escaped-exponent words, suffix, raw records and directory.
    """
    pages = key_words.reshape(-1, PAGE, WIDTH)
    exponents = (pages >> 7) & 255
    escaped = (~np.isin(exponents, dictionary)).sum(axis=(1, 2))
    tags_and_escape = 1 + 3 * escaped
    is_raw = tags_and_escape + 24_576 >= 32_769
    peak = exponents.max(axis=1).astype(int)
    weights = (2 * peak[:, :, None] + np.arange(7)[None, None, :]).reshape(len(pages), -1)
    deferred = np.argsort(weights, axis=1, kind="stable")[:, :512] // 7
    deferred_count = np.stack([np.bincount(row, minlength=WIDTH) for row in deferred])
    mask = ((1 << deferred_count) - 1).astype(np.uint16)
    mask[is_raw] = 0
    first = expand_bf16(pages & (~mask[:, None, :]))
    last = expand_bf16(pages | mask[:, None, :])
    prefix = np.asarray([aligned(int(x)) for x in tags_and_escape]) + 16_384
    prefix[is_raw] = 32_896
    full = prefix + np.where(is_raw, 0, 8_192)
    return Prefix(np.minimum(first, last), np.maximum(first, last),
                  prefix, full, aligned(40 + 8 * len(pages)))


def center_weight_bound(lo, hi, mass_lower):
    """Enclose ||w - mean(w)|| with interval projection and second moments."""
    midpoint = mid(lo, hi)
    center = midpoint.mean(axis=-1, keepdims=True)
    by_projection = up(distance_upper(midpoint, center) + norm_upper(radius(midpoint, lo, hi)))
    upper_squared = positive_total_upper(np.maximum(0.0, up(hi * hi)))
    lower_mean_squared = np.maximum(0.0, down(down(mass_lower * mass_lower) / lo.shape[-1]))
    by_moment = sqrt_upper(np.maximum(0.0, up(upper_squared - lower_mean_squared)))
    return np.minimum(by_projection, by_moment)


def closed_terms(lo, hi, values):
    zlo = positive_sum_bounds(lo)[0]
    zhi = positive_total_upper(hi)
    z = mid(zlo, zhi)
    dr = radius(z, zlo, zhi)
    center = values.center[None, :, :]
    association = mul(center_weight_bound(lo, hi, zlo), values.operator)
    nr = up(mul(zhi, values.center_error) + association)
    nr = up(nr + mul(dr, norm_upper(center)))
    numerator = z[..., None] * center
    prod_error = norm_upper(radius(numerator, down(numerator), up(numerator)))
    nr = up(nr + prod_error)
    return np.stack((z, zlo, dr, nr), axis=2)


def closed_vectors(terms, centers):
    center = centers.reshape(1, terms.shape[1], terms.shape[2], WIDTH)
    return np.concatenate((terms, terms[..., :1] * center), axis=3)


def raw_terms(q, keys, values, pivot):
    pages, rows, width = keys.shape
    lo, hi = scores(q, keys.reshape(-1, width))
    lo, hi = close_interval(lo, hi, pivot)
    lo, hi = lo.reshape(len(q), pages, rows), hi.reshape(len(q), pages, rows)
    return opened_terms(lo, positive_total_upper(hi), values)


def opened_terms(weights, zhi, values):
    """The lower weights and upper page mass already suffice after opening V."""
    rows = weights.shape[-1]
    weights = weights.astype(np.float64, copy=False)
    z = weights.sum(axis=2)
    zlo = positive_sum_bounds(weights)[0]
    numerator = (weights.transpose(1, 0, 2) @ values).transpose(1, 0, 2)
    cap = norm_upper(values).max(axis=1)
    # Bound both the uncertainty from using lower weights and dot roundoff.
    # The relative guard bounds the ordinary binary64 sum and product error.
    # FLOOR also covers subnormal products with finite BF16 value words.
    err = up(mul(cap, up(up(zhi - zlo) + mul(32 * (rows + 8) * EPS, zhi))) + FLOOR)
    return np.concatenate((np.stack((z, zlo, radius(z, zlo, zhi), err), axis=2),
                           numerator), axis=2)


def lower_float32(weights):
    stored = weights.astype(np.float32)
    return np.where(stored > weights, np.nextafter(stored, np.float32(0.0)), stored)


def lower_bf16_words(weights):
    return (lower_float32(weights).view(np.uint32) >> 16).astype(np.uint16)


def summary_terms(lo, hi, value_summary, cells):
    expanded = closed_terms(lo, hi, value_summary)
    return expanded.reshape(len(lo), -1, cells, 4)


class State:
    def __init__(self, terms, scale_lower):
        self.scale_lower = scale_lower
        self.lower, self.upper = sum_bounds(terms, axis=1)

    def add(self, terms):
        lo, hi = sum_bounds(terms.reshape(len(terms), -1, 4 + WIDTH), axis=1)
        self.lower = down(self.lower + lo)
        self.upper = up(self.upper + hi)

    def replace(self, old, new):
        lo, hi = sum_bounds(old.reshape(len(old), -1, 4 + WIDTH), axis=1)
        raw_lo, raw_hi = sum_bounds(new, axis=1)
        self.lower = down(down(self.lower - hi) + raw_lo)
        self.upper = up(up(self.upper - lo) + raw_hi)

    def candidate(self):
        point = mid(self.lower, self.upper)
        mass, numerator = point[:, 0], point[:, 4:]
        denom = down(self.lower[:, 1] * self.scale_lower)
        if not np.all((mass > 0) & (denom > 0) & np.isfinite(denom)):
            return None, np.full(len(point), np.inf)
        output = round_bf16(numerator / mass[:, None])
        if not np.isfinite(output).all():
            return None, np.full(len(point), np.inf)
        tr = radius(mass, self.lower[:, 0], self.upper[:, 0])
        num_error = norm_upper(radius(numerator, self.lower[:, 4:], self.upper[:, 4:]))
        num_error = up(num_error + np.maximum(0, self.upper[:, 3]))
        mass_error = up(tr + np.maximum(0, self.upper[:, 2]))
        residual = rounded_residual(numerator, mass, output)
        bound = up(up(up(residual + num_error) + mul(mass_error, norm_upper(output))) / denom)
        return output, bound


def byte_ledger(key_prefix, key_exact, directory, opened, full, suffix, rows_per_cell, checks,
                tape_width, packed_values):
    cells = PAGE // rows_per_cell
    n = len(key_prefix)
    summary_reads = aligned(n * cells * SUMMARY_BYTES) + 16
    # Opening a raw page rereads its packed key prefix and revealed suffix.
    # State traffic is charged as if directed totals are spilled at the checks.
    key_reads = int(key_prefix.sum()) + suffix * 256
    if packed_values is None:
        value_reads = (int(opened.sum()) * PAGE + suffix) * 256
        dense_values = full * 256
    else:
        value_exact, _, value_directory = packed_values
        value_reads = int(value_exact[opened].sum()) + value_directory + suffix * 256
        dense_values = int(value_exact.sum()) + value_directory + suffix * 256
    state = (n * (PAGE_STATE_BYTES * cells + 25)
             + int(opened.sum()) * (PAGE_STATE_BYTES * cells + 5)
             + (1 + 2 * (checks + ceil(n / SCAN_BATCH))) * GLOBAL_STATE_BYTES)
    if tape_width:
        state += (n + int(opened.sum())) * (HEADS * PAGE * tape_width)
        state += (n + int(opened.sum())) * (HEADS * 8)  # upper mass per page
    else:
        key_reads += int(key_exact[opened].sum())
    return {
        "key": key_reads, "values": value_reads, "directory": directory,
        "value_summaries": summary_reads + int(opened.sum()) * aligned(cells * SUMMARY_BYTES),
        "state_selection": state,
        "dense_bf16_bytes": full * 512,
        "dense_matched_bytes": int(key_exact.sum()) + directory + suffix * 256 + dense_values,
    }


def replay(query, keys, values, value_summary, prefix, rows_per_cell, tail, sealed_scale_lower, *,
           mode, packed_values=None):
    key_pages = keys[:len(keys) - tail].reshape(-1, PAGE, WIDTH)
    n = len(key_pages)
    value_pages = values[:n * PAGE].reshape(-1, PAGE, WIDTH)
    tail_keys = keys[n * PAGE:]
    tail_values = values[n * PAGE:]
    tape_width = {
        "weight-tape": 4, "weight-tape-bf16": 2, "weight-tape-bf16-packed": 2,
        "weight-tape-bf16-packed-kv": 2,
    }.get(mode, 0)
    if mode == "full-keys" or tape_width:
        if "packed" in mode:
            initial_bytes = exact_bytes = prefix.exact_bytes
            directory = prefix.directory_bytes
        else:
            initial_bytes = exact_bytes = np.full(n, PAGE * WIDTH * 2)
            directory = 0
    else:
        initial_bytes, exact_bytes = prefix.initial_bytes, prefix.exact_bytes
        directory = prefix.directory_bytes

    _, suffix_hi = scores(query, tail_keys)
    scale_lower = max(sealed_scale_lower, norm_bounds(tail_values)[0].max())
    cells = PAGE // rows_per_cell
    closed = np.empty((len(query), n, cells, 4))
    if tape_width:
        floor_weights = lower_bf16_words if tape_width == 2 else lower_float32
        tape_dtype = np.uint16 if tape_width == 2 else np.float32
        weight_words = np.empty((len(query), n, PAGE), dtype=tape_dtype)
        raw_zhi = np.empty((len(query), n))
    for first_page in range(0, n, SCAN_BATCH):
        page_slice = slice(first_page, min(n, first_page + SCAN_BATCH))
        if mode == "full-keys" or tape_width:
            lo, hi = scores(query, key_pages[page_slice].reshape(-1, WIDTH))
        else:
            (lo, _), (_, hi) = box_scores(query, prefix.lower[page_slice].reshape(-1, WIDTH),
                                         prefix.upper[page_slice].reshape(-1, WIDTH))
        if first_page == 0:
            # A common pivot chosen using the first sealed page and exact tail
            # avoids an all-key pivot pass or a global FP64 score buffer.
            pivot = np.maximum(hi[:, :PAGE].max(axis=1), suffix_hi.max(axis=1))
            suffix = raw_terms(query, tail_keys[None], tail_values[None], pivot)
            state = State(suffix, scale_lower)
        wl, wh = close_interval(lo, hi, pivot)
        if tape_width:
            weight_words[:, page_slice] = floor_weights(wl).reshape(len(query), -1, PAGE)
            raw_zhi[:, page_slice] = positive_total_upper(wh.reshape(len(query), -1, PAGE))
        cell_slice = slice(page_slice.start * cells, page_slice.stop * cells)
        summaries = ValueSummary(value_summary.center[cell_slice], value_summary.center_error[cell_slice],
                                 value_summary.operator[cell_slice])
        lo = wl.reshape(len(query), -1, rows_per_cell)
        hi = wh.reshape(lo.shape)
        terms = summary_terms(lo, hi, summaries, cells)
        closed[:, page_slice] = terms
        state.add(closed_vectors(terms, summaries.center))
    if not (scale_lower > 0 and np.isfinite(closed).all()):
        raise ArithmeticError("unsupported numeric range for this replay")
    # Pin the shared order at the initial state, including the local suffix.
    # Ranking uses only maintained summary terms and does not affect validity.
    mass = closed[:, :, :, 0].sum(axis=(1, 2)) + suffix[:, 0, 0]
    priority = (closed[:, :, :, 3].sum(axis=2) / mass[:, None]).max(axis=0)
    order = np.lexsort((np.arange(n), -priority))
    checkpoints = sorted(set(ceil(i * n / 32) for i in range(33)))
    opened = np.zeros(n, dtype=bool)
    previous = 0
    for checks, count in enumerate(checkpoints, start=1):
        selected = order[previous:count]
        if len(selected):
            if tape_width:
                weights = weight_words[:, selected]
                if tape_width == 2:
                    weights = expand_bf16(weights)
                new = opened_terms(weights, raw_zhi[:, selected], value_pages[selected])
            else:
                new = raw_terms(query, key_pages[selected], value_pages[selected], pivot)
            centers = value_summary.center.reshape(n, cells, WIDTH)[selected]
            state.replace(closed_vectors(closed[:, selected], centers), new)
            opened[selected] = True
        output, bound = state.candidate()
        if np.all(bound <= down(TARGET)):
            ledger = byte_ledger(initial_bytes, exact_bytes, directory, opened, len(keys), tail,
                                 rows_per_cell, checks, tape_width, packed_values)
            total = sum(ledger[key] for key in ("key", "values", "directory", "value_summaries", "state_selection"))
            return output, bound, {
                "opened_pages": count, "sealed_pages": n, "checks": checks,
                "modeled_bytes": total, **ledger,
            }
        previous = count
    raise ArithmeticError("dense completion did not reach the requested tolerance")


def nearest_rank(values, fraction):
    ordered = sorted(values)
    return ordered[ceil(len(ordered) * fraction) - 1]


def summary(rows):
    result = []
    for workload in ("pg19", "ruler"):
        for split in ("screen", "heldout"):
            modes = sorted({(row["mode"], row["rows_per_cell"]) for row in rows})
            for mode, size in modes:
                subset = [
                    r for r in rows if (r["mode"], r["rows_per_cell"]) == (mode, size)
                    and (r["workload"], r["split"]) == (workload, split)
                ]
                if not subset:
                    continue
                result.append({
                    "workload": workload, "split": split, "mode": mode, "rows_per_cell": size,
                    "groups": len(subset),
                    "p95_dense_share": nearest_rank([r["modeled_bytes"] / r["dense_bf16_bytes"] for r in subset], .95),
                    "p95_matched_share": nearest_rank([r["modeled_bytes"] / r["dense_matched_bytes"] for r in subset], .95),
                    "p95_raw_page_share": nearest_rank([r["opened_pages"] / r["sealed_pages"] for r in subset], .95),
                })
    return result


def run(args):
    manifest = json.loads(MANIFEST.read_text())
    dictionary = json.loads(DICTIONARY.read_text())["exponent_dictionaries"]["4"]
    rows = []
    for prompt_index, prompt in enumerate(manifest["prompts"]):
        if args.screen_only and prompt_index >= 2:
            break
        for layer in manifest["layers"]:
            if args.layer is not None and layer != args.layer:
                continue
            filename = f"layer_{layer:02d}.npz"
            path = args.captures / prompt["id"] / filename
            if sha256(path.read_bytes()).hexdigest() != prompt["layer_file_sha256"][filename]:
                raise ValueError(f"trace hash mismatch for {path}")
            with np.load(path) as capture:
                if capture["query_positions"].tolist() != prompt["query_positions"]:
                    raise ValueError(f"query positions mismatch for {path}")
                sealed = prompt["prefill_length"] // PAGE * PAGE
                for group in range(2):
                    key_words = capture["k"][:, group]
                    keys = expand_bf16(key_words)
                    value_words = capture["v"][:, group]
                    values = expand_bf16(value_words)
                    prefix = seal_key_prefix(key_words[:sealed], dictionary)
                    if any("packed" in mode for mode in args.mode):
                        as_packed = Cache()
                        as_packed.append(key_words[:sealed])
                        if not np.array_equal(unpack(as_packed), key_words[:sealed]):
                            raise ArithmeticError("lossless key decode changed an input word")
                    packed_values = None
                    if "weight-tape-bf16-packed-kv" in args.mode:
                        as_packed = Cache(adaptive=False)
                        as_packed.append(value_words[:sealed])
                        if not np.array_equal(unpack(as_packed), value_words[:sealed]):
                            raise ArithmeticError("lossless value decode changed an input word")
                        packed_values = serialized_pages(as_packed)
                    sealed_scale_lower = norm_bounds(values[:sealed])[0].max()
                    summaries = {
                        size: seal_values(values[:sealed].reshape(-1, size, WIDTH)) for size in args.cell
                    }
                    for index, pos in enumerate(prompt["query_positions"]):
                        if not args.all_positions and index:
                            continue
                        causal_keys, causal_values = keys[:pos + 1], values[:pos + 1]
                        q = expand_bf16(capture["q"][index, group * HEADS:(group + 1) * HEADS])
                        logit = q @ causal_keys.T / np.sqrt(WIDTH)
                        w = np.exp(logit - logit.max(axis=1, keepdims=True))
                        dense = (w @ causal_values) / w.sum(axis=1, keepdims=True)
                        vnorm = np.linalg.norm(causal_values, axis=1).max()
                        reference = None
                        if args.audit and layer == args.audit_layer and group == prompt_index % 2 and index == 0:
                            reference = dense_reference_bounds(q, causal_keys, causal_values)
                        for mode in args.mode:
                            for size, value_summary in summaries.items():
                                output, bound, ledger = replay(
                                    q, causal_keys, causal_values, value_summary, prefix, size,
                                    pos + 1 - sealed, sealed_scale_lower, mode=mode,
                                    packed_values=packed_values if mode == "weight-tape-bf16-packed-kv" else None,
                                )
                                error = np.linalg.norm(output - dense, axis=1) / vnorm
                                if np.any(error > bound + 1e-11):
                                    raise ArithmeticError("dense diagnostic exceeds the issued bound")
                                exact = None
                                if reference is not None:
                                    _, audit = reference_error_bounds(output, reference)
                                    if np.any(audit > bound):
                                        raise ArithmeticError("independent dense enclosure exceeds the bound")
                                    exact = audit.tolist()
                                rows.append({
                                    "prompt": prompt["id"], "workload": prompt["id"].split("-")[0],
                                    "split": "screen" if prompt_index < 2 else "heldout",
                                    "layer": layer, "kv_group": group, "position": pos, "mode": mode,
                                    "rows_per_cell": size, "issued_error": bound.tolist(),
                                    "dense_diagnostic_error": error.tolist(), "directed_audit_error": exact, **ledger,
                                })
            print(prompt["id"], layer, len(rows), flush=True)
    data = {"schema": 1, "numpy": np.__version__, "groups": rows, "summary": summary(rows)}
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print(json.dumps(data["summary"], indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("output", type=Path)
    modes = ("full-keys", "key-prefix", "weight-tape", "weight-tape-bf16", "weight-tape-bf16-packed",
             "weight-tape-bf16-packed-kv")
    parser.add_argument("--mode", nargs="+", choices=modes, default=modes)
    parser.add_argument("--cell", nargs="+", type=int, choices=(128, 32, 8), default=[128])
    parser.add_argument("--layer", type=int)
    parser.add_argument("--screen-only", action="store_true")
    parser.add_argument("--all-positions", action="store_true")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--audit-layer", type=int, default=0)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
