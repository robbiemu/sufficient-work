#!/usr/bin/env python3
"""Test an optional spectral bound on key uncertainty with the existing resident page reader."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from dataclasses import replace
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from time import process_time
from unittest.mock import patch

import numpy as np
import replay_kv_boxed_value_pages as reader
from kv_boxed_value_pages import CompactMeans, boxed_certificate, plus_hi
from kv_cert_intervals import down, norm_bounds, positive_sum_bounds, sqrt_upper, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_guarded_e8_values import positive_product
from kv_mixed_rank_native import pack_keys
from replay_kv_compact_boxed_state import prepare, serving_format
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import read_input
from replay_kv_joint_summary import EPS, FLOOR, spectral_upper
from replay_kv_refined_key_scan import TARGET
from replay_kv_selective_lattice import IDENTITY, identity, stream_name

INPUTS = {
    "kv_decoder_boxed_value_pages_residual_16k.json": "0ee877df3a27d6e568960c051708cdf4fc410eea9ed0373e484246336f5021a5",
    "kv_decoder_boxed_value_pages_residual_groups_16k.jsonl.gz": "64aa2204bd9af3b28c11a05ecb9cc58315742795722b953ad2d3059b9ad8b089",
    "kv_decoder_boxed_value_pages_groups_16k.jsonl.gz": "a77f6b74b6002dac4e09b364fe8208373ada7c7397407d8e05693ebd3c6d816b",
}


def gram_enclosure(points, output, radius):
    """Return a symmetric weighted Gram approximation and a uniform entry allowance."""
    n = len(radius)
    if n == 0 or n > 2**20 or not np.all((radius >= 0.0) & (radius <= 2.0)):
        return None
    mass = positive_sum_bounds(radius)[1]
    if mass == 0.0:
        return np.zeros((len(output), len(output))), 0.0, 0.0
    with np.errstate(over="ignore", invalid="ignore"):
        difference = points - output
        peak = float(up(max(difference.max(), -difference.min())))
    if not np.isfinite(peak) or peak > 2.0**140:
        return None
    gram = difference.T @ (radius[:, None] * difference)
    gram = 0.5 * gram + 0.5 * gram.T
    # peak bounds rounded and exact component differences. A term's path
    # includes two subtractions, two multiplications, at most n additions
    # and symmetrization. The relative forward error times the absolute
    # sum is bounded by 64(n+8) eps (sum r) peak^2. For the limits above,
    # even 32(n+8)^2 underflow errors of 2^-1022 amplified by (1+peak)
    # total less than 2^-500.
    scale = positive_product(mass, positive_product(peak, peak))
    entry_error = up(positive_product(64.0 * (n + 8) * EPS, scale) + FLOOR)
    return gram, entry_error, mass


def spectral_key_error(points, output, radius):
    enclosed = gram_enclosure(points, output, radius)
    if enclosed is None:
        return np.inf
    gram, error, mass = enclosed
    if mass == 0.0:
        return 0.0
    try:
        # spectral_upper already returns the square root of its eigenvalue bound.
        root_lambda = spectral_upper(gram, error)
    except np.linalg.LinAlgError:
        return np.inf
    return positive_product(sqrt_upper(mass), root_lambda)


class NearThreshold:
    def __init__(self, fixed_split):
        self.fixed_split = fixed_split
        self.heads = 0
        self.improved = 0
        self.cpu = 0.0

    def __call__(self, lo, hi, values, header, opened):
        cert, detail = boxed_certificate(lo, hi, values, header, opened)
        if detail is None or not np.all(np.isfinite(cert.upper)) or cert.upper.max() > 0.08:
            return cert, detail
        numeric_ok = cert.numeric_upper <= down(1 / 200)
        if self.fixed_split:
            needs = (plus_hi(cert.key_upper, cert.numeric_upper) > down(3 / 200)) & (cert.value_upper <= down(7 / 200))
        else:
            needs = (cert.upper > TARGET) & (plus_hi(cert.value_upper, cert.numeric_upper) < TARGET)
        heads = np.flatnonzero(needs & numeric_ok)
        if not len(heads):
            return cert, detail
        start = process_time()
        key = cert.key_upper.copy()
        zlo = detail[2]
        for h in heads:
            raw = spectral_key_error(values.decoded, cert.output[h], cert.mass_radius[h])
            with np.errstate(over="ignore", divide="ignore"):
                bound = up(up(raw / zlo[h]) / values.cap_lo)
            self.heads += 1
            if bound < key[h]:
                key[h] = bound
                self.improved += 1
        upper = np.minimum(cert.upper, plus_hi(plus_hi(key, cert.numeric_upper), cert.value_upper))
        self.cpu += process_time() - start
        return replace(cert, key_upper=key, upper=upper), detail


def dyadic_fixture():
    rng = np.random.default_rng(73105)
    checks = entries = 0
    for magnitude in (1.0, 2.0**40):
        pts = np.zeros((6, 128))
        pts[:, :5] = rng.integers(-15, 16, size=(6, 5)) / 8
        pts[:, 0] += magnitude
        center = np.zeros(128)
        center[:5] = (2.0**-15, -0.75, 0.125, 2.0**-22, -0.5)
        radius = np.array([0, 1, 9, 3, 5, 7], dtype=float) / 16
        gram, slack, _ = gram_enclosure(pts, center, radius)
        upper = Fraction.from_float(float(spectral_key_error(pts, center, radius)))
        frac = Fraction.from_float
        dr = [[frac(float(v)) - frac(float(x)) for v, x in zip(row[:5], center[:5])] for row in pts]
        r = [frac(float(v)) for v in radius]
        for j, k in product(range(5), repeat=2):
            exact = sum(z * y[j] * y[k] for z, y in zip(r, dr))
            assert abs(exact - frac(float(gram[j, k]))) <= frac(float(slack))
            entries += 1
        for signs in product((-1, 1), repeat=len(radius)):
            vec = [sum(s * z * y[j] for s, z, y in zip(signs, r, dr)) for j in range(5)]
            assert sum(y * y for y in vec) <= upper * upper
            checks += 1
    return dict(exact_weighted_gram_entries=entries, exact_box_corners=checks)


def selected(artifacts):
    for name, expected in INPUTS.items():
        if sha256((artifacts / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"changed selection archive {name}")
    summary, residual_file, primary_file = INPUTS
    misses = {tuple(k) for k in json.loads((artifacts / summary).read_bytes())["remaining_44_identities"]}
    def read_ledger(name):
        with gzip.open(artifacts / name, "rt") as stream:
            return {identity(g): g for g in map(json.loads, stream)}
    residual, prior = read_ledger(residual_file), read_ledger(primary_file)
    controls = {k for k, g in residual.items() if "regular" in g["panel"]}
    if len(misses) != 10 or len(controls) != 4 or misses & controls:
        raise ValueError("unexpected residual or regular control panel")
    streams = {}
    for k in sorted(misses | controls):
        row = {**dict(zip(IDENTITY, k)), "stratum": "remaining_44" if k in misses else "regular"}
        row["archived"] = {m: b["methods"][m] for m, b in (("split_joint", prior[k]), ("compact_fine_joint", residual[k]))}
        streams.setdefault(stream_name(row), []).append(row)
    return list(streams.values())


def replay(task):
    args, rows = task
    nmax = max(r["position"] for r in rows)
    key, words, queries, source = read_input(args, rows[0], nmax)
    raw = expand_bf16(words)
    cap_lo, cap_hi = norm_bounds(raw)
    fmt = serving_format(args)
    columns, headers = prepare(words[:nmax], fmt)
    compact = CompactMeans.from_headers(headers, fmt[1])
    packed = pack_keys(key[:nmax], mixed_library=args.mixed_library)
    results = []
    for row in rows:
        n = row["position"]
        q = queries[n]
        cap = cap_lo[:n+1].max(), cap_hi[:n+1].max()
        ref = dense_reference_bounds(q, expand_bf16(key[:n+1]), raw[:n+1])
        result = {k: row[k] for k in (*IDENTITY, "stratum")}
        result.update(source_sha256=source, dense_bytes=n*512, methods={})
        for name, use, fixed, fine in (("split_joint", headers, True, False), ("compact_fine_joint", compact, False, True)):
            parity = int.from_bytes(sha256(repr((identity(row), name)).encode()).digest()[:2], "big") % 2
            for optional in (bool(parity), not bool(parity)):
                wire = reader.Windows(columns, n, cap[1], *fmt)
                witness = NearThreshold(fixed)
                override = patch.object(reader, "boxed_certificate", witness) if optional else nullcontext()
                with override:
                    start = process_time()
                    cert, bill = reader.growing(q, key[n//128*128:n+1], raw[n], cap, packed, n, use, wire, fixed, fine)
                    seconds = process_time() - start
                checked = reference_error_bounds(cert.output, ref)[1]
                if not np.all(checked <= cert.upper):
                    raise ArithmeticError("directed dense error exceeds the issued certificate")
                if not optional:
                    archived = row["archived"][name]
                    for field in ("backing_bytes", "open_keys", "open_values", "certified_per_head"):
                        if archived[field] != bill[field]:
                            raise ArithmeticError(f"archive mismatch for {identity(row)}/{name}/{field}")
                result["methods"][("spectral_" if optional else "") + name] = dict(
                    backing_bytes=bill["backing_bytes"], key_bytes=bill["key_bytes"], value_bytes=bill["value_bytes"],
                    opened_keys=bill["open_keys"], opened_values=bill["open_values"], certified=cert.upper.tolist(),
                    dense_error=checked.tolist(), output_sha256=sha256(cert.output.astype("<f8").tobytes()).hexdigest(),
                    numerical=cert.numeric_upper.tolist(), spectral_heads=witness.heads, spectral_improvements=witness.improved,
                    spectral_cpu_seconds=witness.cpu, query_cpu_seconds=seconds,
                )
        results.append(result)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("traces", "follow-up", "short-library", "long-library", "mixed-library", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    args.scope = "frontier"
    exact = dyadic_fixture()
    jobs = selected(args.artifacts)
    groups = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for batch in pool.map(replay, [(args, rows) for rows in jobs]):
            groups.extend(batch)
            print(f"{len(groups)}/14 groups", flush=True)
    groups.sort(key=identity)
    if len({identity(r) for r in groups}) != 14:
        raise ValueError("incomplete held-out observations")
    args.output.write_text(json.dumps(dict(selection_sha256=INPUTS, fixture=exact, groups=groups), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
