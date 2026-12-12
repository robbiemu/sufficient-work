"""Exact residual-score and outward-box diagnostics for key-only SVD bases.

SVD only chooses binary64 factors. The certificate treats their stored words as
exact dyadic rationals. Integer products verify the residual score range. For
boxes, an exactly rounded 2^-20 projector plus a proved entrywise error bound
avoids per-row arithmetic with very wide integers. No dense observer information
is supplied to an implemented sparse reader.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import ceil
from pathlib import Path

import numpy as np


RANKS = (1, 2, 4, 8, 16, 32, 64, 96, 127)
DIMENSION = 128
HERE = Path(__file__).resolve().parent


def digest(path):
    with Path(path).open("rb") as stream:
        return __import__("hashlib").file_digest(stream, "sha256").hexdigest()


def bf_matrix(words):
    words = np.asarray(words, dtype="<u2")
    assert not np.any((words & 0x7F80) == 0x7F80)
    values = (words.astype("<u4") << 16).view("<f4").astype(np.float64)
    exponent = ((words >> 7) & 0xFF).astype(np.int64)
    fraction = (words & 0x7F).astype(np.int64)
    mantissa = np.where(exponent == 0, fraction, fraction + 128)
    physical_exp = np.where(exponent == 0, -133, exponent - 134)
    tz = np.array([999 if i == 0 else (i & -i).bit_length() - 1 for i in range(256)])
    unit_exp = int(np.min((physical_exp + tz[mantissa])[mantissa != 0])) if np.any(mantissa) else 0
    scaled = np.ldexp(values, -unit_exp)
    assert np.max(np.abs(scaled)) < 2**53
    integers = scaled.astype(np.int64)
    assert np.array_equal(np.ldexp(integers.astype(np.float64), unit_exp), values)
    return values, integers, unit_exp


def exact_dyadic_matrix(values):
    ratios = [float(value).as_integer_ratio() for value in values.flat]
    power = max(den.bit_length() - 1 for _, den in ratios)
    integers = np.array([num << (power - (den.bit_length() - 1))
                         for num, den in ratios], dtype=object).reshape(values.shape)
    return integers, power


def width_record(numerator, exponent):
    numerator = int(numerator)
    assert numerator >= 0
    num = numerator << max(0, exponent)
    den = 1 << max(0, -exponent)
    # Full residual oscillation <= 0.02 (half range <= 0.01).
    gate = (50 * num)**2 <= DIMENSION * den**2
    with localcontext() as ctx:
        ctx.prec = 36
        width = Decimal(num) / (Decimal(den) * Decimal(DIMENSION).sqrt())
    return {"score_oscillation_approx": str(width), "half_range_0p01_gate": gate}


def projection_panel(words, queries, store_basis):
    values, keys, key_exp = bf_matrix(words)
    # The mean affects the chosen basis only. The omitted common affine offset
    # cancels from the residual oscillation, so validation uses K(I-P).
    centered = values - values.mean(axis=0)
    _, singular, vt = np.linalg.svd(centered, full_matrices=False)
    basis = np.ascontiguousarray(vt.T, dtype="<f8")
    assert basis.shape == (128, 128) and np.all(np.isfinite(basis))
    np.save(store_basis, basis, allow_pickle=False)
    ubits, power = exact_dyadic_matrix(basis)
    denominator = 1 << (2 * power)
    assert 2 * power > 20
    pnum = np.zeros((128, 128), dtype=object)
    max_key = max(abs(int(x)) for x in (keys.min(), keys.max()))
    max_l1 = max(sum(abs(int(v)) for v in row) for row in keys)
    heads = [bf_matrix(np.asarray(q)) for q in queries]
    results = []
    for component in range(127):
        u = ubits[:, component]
        pnum += np.multiply.outer(u, u)
        rank = component + 1
        if rank not in RANKS:
            continue
        # Round the represented projector exactly. Each entry differs from P by
        # at most 2^-21, including ties. No floating-point bound is assumed.
        divisor = 1 << (2 * power - 20)
        rounded = ((pnum + divisor // 2) // divisor).astype(np.int64)
        max_column_l1 = max(sum(abs(int(x)) for x in column) for column in rounded.T)
        assert max_key * (max_column_l1 + 2**20) < 2**62
        residual = keys * np.int64(2**20) - keys @ rounded
        error_ticks = (max_l1 + 1) // 2
        lower = residual.min(axis=0).astype(object) - error_ticks
        upper = residual.max(axis=0).astype(object) + error_ticks
        widths = upper - lower
        field_bytes = max(1, ceil(max(int(w).bit_length() for w in widths) / 8))
        # Fixed-width positive widths plus a 128-byte header with unit exponent.
        box_bytes = 128 + 128 * field_bytes
        box_bytes = ((box_bytes + 127) // 128) * 128
        queried = []
        for _, q, q_exp in heads:
            qobject = np.asarray(q, dtype=object)
            residual_direction = denominator * qobject - pnum @ qobject
            scores = keys @ residual_direction
            exact_width = int(scores.max()) - int(scores.min())
            box_width = sum(abs(int(a)) * int(b) for a, b in zip(q, widths, strict=True))
            # The rounded boxes must enclose the actual exact-dyadic residuals.
            scale_gap = 2 * power - 20
            assert exact_width <= box_width << scale_gap
            queried.append({
                "actual_residual": width_record(exact_width, key_exp + q_exp - 2 * power),
                "outward_box": width_record(box_width, key_exp + q_exp - 20),
                "paid_gate_metadata_B": box_bytes,
                "additional_basis_B_if_used": rank * 128 * 8,
            })
        results.append({"rank": rank, "heads": queried,
                        "basis_prefix_sha256": sha256(basis[:, :rank].tobytes(order="C")).hexdigest(),
                        "residual_box_field_bytes": field_bytes,
                        "represented_basis_lattice_exponent": -power,
                        "box_lattice_exponent": key_exp - 20,
                        "rounding_error_ticks_per_coordinate": error_ticks,
                        "unexplained_key_energy_fraction_approx": float((singular[rank:]**2).sum() / (singular**2).sum())})
    return {"ranks": results, "basis_file_sha256": digest(store_basis),
            "key_integer_lattice_exponent": key_exp,
            "actual_score_validation": "Exact integers against the stored binary64 basis; box decisions are also exact.",
            "cost_scope": "Metadata and factor payload sizes only. Basis fitting and residual validation are dense writer/observer work; a lower-dimensional query index is not implemented by this diagnostic."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--layer", type=int, choices=(0, 13, 27), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata = json.loads((args.capture / "manifest.json").read_text())
    path = args.capture / f"layer-{args.layer:02}.npz"
    assert digest(path) == metadata["captures"][path.name]["file_sha256"]
    with np.load(path, allow_pickle=False) as archive:
        keys = archive["key_words"].copy()
        queries = archive["query_words"].copy()
        positions = archive["query_positions"].copy()
    panels = []
    for index, pos in enumerate(positions):
        n = int(pos) + 1
        result = projection_panel(keys[:n], queries[index],
                                  args.output_dir / f"basis-{args.layer:02}-{n}.npy")
        result.update(query_position=int(pos), rows=n)
        panels.append(result)
        print(json.dumps({"layer": args.layer, "rows": n,
                          "actual_passing_ranks": [[r["rank"] for r in result["ranks"]
                            if r["heads"][head]["actual_residual"]["half_range_0p01_gate"]]
                            for head in range(2)]}), flush=True)
    result = {"design_sha256": digest(HERE / "design.md"),
              "capture_manifest_sha256": digest(args.capture / "manifest.json"),
              "capture_archive_sha256": digest(path), "layer": args.layer,
              "native_group_size": 2, "panels": panels,
              "numpy_version": np.__version__}
    (args.output_dir / f"projection-{args.layer:02}.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
