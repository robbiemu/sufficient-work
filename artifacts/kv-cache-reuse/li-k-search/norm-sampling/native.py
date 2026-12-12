"""Frozen native two-head probability and staged-traffic observer."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from weights import PAGE, ZERO_CODE, certified_energy_counts, exact_dyadic_grid, extrema_counts, units, upper_code, weight_units, wide_prefix


HERE = Path(__file__).resolve().parent
MANIFEST = "a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686"
NATIVE_UNIT = 2.0 ** -133
KAPPA = 63 / 62
TAIL = 2.0 ** -24
BUDGETS = {"ordinary": 18585, "tilted": 4608, "quantized_tilt": 8192}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def align(size):
    return (size + 127) // 128 * 128


def scalar_layout(codes, energies):
    n = len(codes)
    lg = n.bit_length()
    prefix_count = 1 + (n + PAGE - 1) // PAGE
    norm_width = (273 + lg + 7) // 8
    energy_width = (529 + lg + 7) // 8
    signed_width = (262 + lg + 7) // 8
    norm = wide_prefix([weight_units(c) for c in codes], norm_width)
    energy = wide_prefix(energies, energy_width)
    raw = codes.astype("<u2").tobytes()
    assert len(norm) == norm_width * prefix_count
    assert len(energy) == energy_width * prefix_count
    return {
        "writer_initial_native_value_input_B": n * 256,
        "code_bytes": len(raw), "code_sha256": hashlib.sha256(raw).hexdigest(),
        "norm_prefix_bytes": len(norm), "norm_prefix_word_bytes": norm_width,
        "norm_prefix_sha256": hashlib.sha256(norm).hexdigest(),
        "norm_codes_plus_prefix_aligned_B": align(len(raw)) + align(len(norm)),
        "energy_prefix_bytes": len(energy), "energy_prefix_word_bytes": energy_width,
        "energy_prefix_sha256": hashlib.sha256(energy).hexdigest(),
        "energy_prefix_aligned_B": align(len(energy)),
        "signed_128coord_prefix_aligned_B": align(prefix_count * 128 * signed_width),
        "signed_coordinate_prefix_word_bytes": signed_width, "prefix_entries": prefix_count,
    }


def bf64(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def dyadic_caps(integer_gaps, gaps, n):
    octaves = n.bit_length() + 24
    integer_cuts, positive_tickets = exact_dyadic_grid(octaves)
    index = np.searchsorted(np.array(integer_cuts, dtype=object), integer_gaps, side="left")
    keep = index < len(positive_tickets)
    tickets = [positive_tickets[j] if j < len(positive_tickets) else 0 for j in index]
    caps = np.array(tickets, dtype=np.float64) / 2**(octaves + 7)
    lower = np.asarray(integer_cuts, dtype=np.float64) / (2**266 * math.sqrt(128))
    j = np.minimum(index, len(integer_cuts) - 1)
    distance = np.minimum(abs(lower[j] - gaps), abs(lower[np.maximum(0, j - 1)] - gaps))
    return caps, len(lower), int(len(np.unique(index[keep]))), float(distance.min()), tickets


def head_observer(dots, values, lengths, norms, energies, norm_units, extrema):
    n = len(values)
    integer_gaps = dots.max() - dots
    gaps = np.asarray(integer_gaps, dtype=np.float64) / (2**266 * math.sqrt(128))
    w = np.exp(-gaps)
    p = w / w.sum()
    true_rms2 = float(p @ (lengths * lengths))
    rms = math.sqrt(true_rms2)
    mean = p @ values
    mean2 = float(mean @ mean)
    r = float(p @ norms)
    tilt = p * norms / r
    caps, cuts, occupied, distance, tickets = dyadic_caps(integer_gaps, gaps, n)
    pc = caps / caps.sum()
    qc = pc * norms / (pc @ norms)
    rms_proxy2 = float(pc @ (lengths * lengths))
    rms_lower = math.sqrt(rms_proxy2 / (KAPPA * (1 + TAIL)))
    code_lower = math.sqrt(float(pc @ (norms * norms)) / (KAPPA * (1 + TAIL))) / (129 / 128)
    ordinary_bern, code_bern = certified_energy_counts(tickets, energies, norm_units, max(norm_units))
    lower_units, radius_ratio, minmax_count, minmax_power = extrema
    positive = norms > 0
    z = gaps[positive] - gaps[positive].min()
    span = math.ceil(math.log2(float(norms.max() / norms[positive].min())))
    j = np.clip(np.floor((z - 1 / 16) / math.log(2)).astype(int), 0, n.bit_length() + span)
    coarse = np.exp2(-j)
    proposal_ratio = float((coarse @ norms[positive]) / (np.exp(-z) @ norms[positive]))
    probe = {
        "rms": rms, "mean_norm": math.sqrt(mean2), "first_norm_moment": float(p @ lengths),
        "rounded_first_norm_moment": r, "max_norm_over_rms": float(lengths.max() / rms),
        "ordinary_centered_second_moment_over_rms2": (true_rms2 - mean2) / true_rms2,
        "tilted_centered_second_moment_over_rms2":
            (r * float(p[positive] @ (lengths[positive] ** 2 / norms[positive])) - mean2) / true_rms2,
        "true_tilt_expected_proposals_per_accept": proposal_ratio,
        "scalar_energy_rms_lower": rms_lower, "ordinary_bernstein_draws_with_energy": ordinary_bern,
        "code_energy_rms_lower": code_lower, "ordinary_bernstein_draws_with_code_energy": code_bern,
        "writer_min_lower": float(lower_units) * 2.0 ** -140, "writer_max_upper": float(norms.max()),
        "writer_only_max_upper_over_min_lower": float(radius_ratio) if radius_ratio is not None else None,
        "ordinary_bernstein_draws_with_writer_extrema": minmax_count,
        "ordinary_dyadic_draws_with_writer_extrema": minmax_power,
        "quantized_retained_original_mass": float(p[caps > 0].sum()),
        "quantized_omitted_original_mass": float(p[caps == 0].sum()),
        "quantized_score_bias_over_original_rms": float(np.linalg.norm(pc @ values - mean) / rms),
        "quantized_score_cut_count_excluding_max": cuts, "quantized_occupied_cells": occupied,
        "minimum_observed_distance_to_nonmax_score_cut": distance,
        "maximum_original_score_gap": float(gaps.max()),
        "true_tilt_positive_norm_exponent_span": span,
        "fine_scalar_uniform_log_grid_cut_upper": (2 * n.bit_length() + span + 40) * 65536,
    }
    return {"ordinary": p, "tilted": tilt, "quantized_tilt": qc}, probe


def survival_log(p, draws):
    with np.errstate(divide="ignore"):
        return draws * np.log1p(-p)


def run(root):
    assert sha(root / "manifest.json") == MANIFEST
    manifest = json.loads((root / "manifest.json").read_text())
    unit_lut = [units(w) if (w >> 7) & 255 != 255 else None for w in range(65536)]
    unit_array = np.asarray(unit_lut, dtype=object)
    squares = [x*x if x is not None else None for x in unit_lut]
    output = {"design_sha256": sha(HERE / "design.md"), "script_sha256": sha(Path(__file__)),
              "weights_script_sha256": sha(HERE / "weights.py"),
              "manifest_sha256": MANIFEST, "model": manifest["model"], "revision": manifest["revision"],
              "native_group_size": 2, "group": 0, "numpy": np.__version__, "layers": []}
    for layer in (0, 13, 27):
        path = root / f"layer-{layer:02}.npz"
        meta = manifest["captures"][path.name]
        assert sha(path) == meta["file_sha256"]
        with np.load(path, allow_pickle=False) as data:
            arrays = {k: data[k] for k in data.files}
        for name, arr in arrays.items():
            assert hashlib.sha256(arr.tobytes()).hexdigest() == meta["arrays"][name]["sha256"]
        assert arrays["query_positions"].tolist() == [4096, 4097, 16384, 16385]
        assert arrays["query_words"].shape == (4, 2, 128)
        keys, queries = unit_array[arrays["key_words"]], unit_array[arrays["query_words"]]
        values = bf64(arrays["value_words"])
        energies = [sum(squares[w] for w in row.tolist()) for row in arrays["value_words"]]
        codes = np.asarray([upper_code(e) for e in energies], dtype=np.uint16)
        lengths = np.array([math.sqrt(e) * NATIVE_UNIT for e in energies])
        norm_units = [weight_units(c) for c in codes]
        norms = np.array([float(s) * 2.0 ** -140 for s in norm_units])
        assert np.all(lengths <= norms) and np.all(norms <= (129 / 128) * lengths)
        calls = []
        for qpos, position in enumerate(arrays["query_positions"]):
            n = int(position) + 1
            layout = scalar_layout(codes[:n], energies[:n])
            active = codes[:n][codes[:n] != ZERO_CODE]
            minimum, maximum = (int(active.min()), int(active.max())) if active.size else (ZERO_CODE, ZERO_CODE)
            layout.update({"minimum_positive_code": minimum, "maximum_positive_code": maximum,
                           "contains_zero": bool(active.size != n)})
            extrema = extrema_counts(minimum, maximum, active.size != n)
            heads = []
            laws = []
            for h in (0, 1):
                dots = keys[:n] @ queries[qpos, h]
                law, summary = head_observer(dots, values[:n], lengths[:n], norms[:n], energies[:n], norm_units[:n], extrema)
                summary["head"] = h
                for name, draw in BUDGETS.items():
                    summary[f"{name}_expected_distinct"] = float((-np.expm1(survival_log(law[name], draw))).sum())
                heads.append(summary)
                laws.append(law)
            shared = {}
            comparisons = {name: (name, [draw, draw], name != "ordinary") for name, draw in BUDGETS.items()}
            # Additional comparisons requested after the frozen three budgets.
            comparisons["ordinary_code_energy"] = ("ordinary", [h["ordinary_bernstein_draws_with_code_energy"] for h in heads], True)
            comparisons["ordinary_writer_extrema"] = ("ordinary", [h["ordinary_bernstein_draws_with_writer_extrema"] for h in heads], False)
            comparisons["ordinary_dyadic_writer_extrema"] = ("ordinary", [h["ordinary_dyadic_draws_with_writer_extrema"] for h in heads], False)
            for name, (law_name, draws, read_codes) in comparisons.items():
                if any(draw is None for draw in draws):
                    shared[name] = None
                    continue
                log_miss = sum(survival_log(law[law_name], draw) for law, draw in zip(laws, draws))
                distinct = float((-np.expm1(log_miss)).sum())
                raw_values = distinct * 256
                keys_and_values = n * 256 + raw_values
                norm_codes = align(layout["code_bytes"]) if read_codes else 0
                extrema_bytes = 128 if "writer_extrema" in name else 0
                total = keys_and_values + norm_codes + extrema_bytes
                shared[name] = {"draws_per_head": draws, "expected_distinct_values": distinct,
                                "expected_native_value_B": raw_values, "full_score_key_B": n * 256,
                                "full_norm_code_B": norm_codes, "writer_extrema_read_B": extrema_bytes,
                                "expected_full_keys_plus_scalar_data_plus_staged_values_B": total,
                                "ratio_to_dense_KV": total / (512 * n)}
            calls.append({"rows": n, "source_KV_B": 512*n, "scalar_layout": layout, "heads": heads, "shared": shared})
        output["layers"].append({"layer": layer, "capture_sha256": meta["file_sha256"], "calls": calls})
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.capture)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")
