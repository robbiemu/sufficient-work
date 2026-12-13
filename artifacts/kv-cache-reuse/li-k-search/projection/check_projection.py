"""Synthetic native inputs, isolated dense observers and cold 128-byte ledgers."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np

from projection import (BF_UNIT, DIMENSION, LINE, MEAN_ADDRESS, ROOT_DESC, SNAPSHOT,
                        SOURCE_ROW, Purchaser, bf_units, bill, buy_widths,
                        halfwidth_at_most, ports_for, query, seal)
from history import run_history
from chain_replay import as_words, independent_matrix, outward_sqrt
from observer import audit
from prefix_compare import Block, adaptive_query, price, seal_checkpoints


SEED = 20261212


def digest(data):
    return sha256(data).hexdigest()


def bf16_nearest(f32):
    bits = np.asarray(f32, dtype="<f4").view("<u4")
    return ((bits + np.uint32(0x7FFF) + ((bits >> 16) & 1)) >> 16).astype("<u2")


def fixture(n):
    if n < DIMENSION + 1:
        raise ValueError("panel needs at least 129 rows")
    rng = np.random.default_rng(SEED + n)
    rows = np.zeros(n, dtype=SOURCE_ROW)
    rows["key"][:, 0] = bf16_nearest(np.linspace(-4, 4, n, dtype="<f4"))
    amplitude = as_words([2**-11])[0]
    signs = rng.integers(0, 2, size=(n, DIMENSION - 1), dtype=np.uint16)
    rows["key"][:, 1:] = amplitude | (signs << 15)
    # Row zero and the next 128 rows give a verifiable, scaled coordinate basis.
    rows["key"][:DIMENSION + 1] = 0
    for j in range(1, DIMENSION):
        rows["key"][j, j] = amplitude
    rows["key"][DIMENSION, 0] = 0x3F80
    signs = rng.integers(0, 2, size=(n, DIMENSION), dtype=np.uint16)
    rows["value"] = np.uint16(0x3E80) | (signs << 15)
    rows["value"][:, 0] = np.where(rows["key"][:, 0] & 0x8000, 0xC000, 0x4000)
    rows["value"][:, 1] = np.where(np.arange(n) % 19 < 8, 0, 0x3F80)
    for j, rank in enumerate([n // 7, n // 3, 2 * n // 3, n - 3]):
        rows["value"][rank, 2 + j] = 0xC200 if j % 2 else 0x4200
    order = rng.permutation(n)
    witness_ids = np.argsort(order)[:DIMENSION + 1]
    return rows[order], witness_ids


def panel_queries():
    rng = np.random.default_rng(SEED + 117)
    result = {}
    for name, leading in (("diffuse", 1/32), ("moderate", 8),
                          ("concentrated", 128), ("reverse", -64)):
        q = rng.choice([-1., 1.], DIMENSION)
        q[0] = leading
        result[name] = tuple(bf_units(w) for w in as_words(q))
    return result


def halfwidth_string(dot_units):
    return outward_sqrt(dot_units * dot_units, 4 * DIMENSION * BF_UNIT**4)


def fold(aggregate, head_ports):
    for name, port in head_ports.items():
        aggregate[name].lines.update(port.lines)


def native_gate(index_port, q):
    _, nr = SNAPSHOT.unpack(index_port.get(0, SNAPSHOT.size))
    descriptors = ROOT_DESC.iter_unpack(index_port.get(SNAPSHOT.size, nr * ROOT_DESC.size))
    return all(Block(desc, None, index_port, q).backward is not None for desc in descriptors)


def verify_basis(rows, witness_ids):
    keys, _ = independent_matrix(rows["key"][witness_ids])
    diffs = keys[1:] - keys[:1]
    assert np.all(np.count_nonzero(diffs, axis=0) == 1)
    assert np.all(np.count_nonzero(diffs, axis=1) == 1)
    assert np.all(diffs >= 0)
    return {"difference_rank": DIMENSION,
            "chronological_129_row_IDs_sha256": digest(witness_ids.astype("<u4").tobytes())}


class DenseObserver:
    """Cache repeated *observer* calls for identical already-issued words only."""
    def __init__(self, rows, tolerance=Fraction(1, 20)):
        self.rows = rows
        self.tolerance = tolerance
        self.seen = {}

    def check(self, q, output):
        key = (q, output.tobytes())
        if key not in self.seen:
            self.seen[key] = audit(self.rows, q, output, self.tolerance)
        return self.seen[key]


def compact_observation(obs):
    return {"error_over_original_RMS_upper": obs["RMS_error_ratio_upper"],
            "original_score_span_approx": obs["score_span_approx"],
            "output_FP32_sha256": obs["output_FP32_sha256"]}


def lower_mean_error(mean_words, dense_words, dense_radius, max_energy_fp_units):
    """Reverse triangle using an audited dense word and max original row norm >= M."""
    def fp_units(word):
        num, den = float(np.array(word, dtype="<u4").view("<f4")).as_integer_ratio()
        return num * ((1 << 149) // den)
    separation = sum((fp_units(a) - fp_units(b))**2 for a, b in zip(mean_words, dense_words, strict=True))
    grid = 10**9
    root = isqrt(separation * grid**2 // max_energy_fp_units)
    budget = (Fraction(root, grid) - Fraction(dense_radius)) * grid
    lower_ticks = max(0, budget.numerator // budget.denominator)
    return f"{lower_ticks // grid}.{lower_ticks % grid:09d}"


def run_method(rows, name, qof, observer, proxy_observer, spacing):
    files, objects, writer = seal(rows, name, spacing)
    aggregate = ports_for(files)
    heads = {}
    for label, q in qof.items():
        ports = ports_for(files)
        words, details = query(ports, q, name)
        full = details.pop("full_width_dot_units")
        residual = details.pop("residual_width_dot_units")
        record = details | {
            "box_full_halfwidth_upper": halfwidth_string(full),
            "box_residual_halfwidth_upper": halfwidth_string(residual),
        } | bill(ports, objects) | compact_observation(observer.check(q, words))
        if details["branch"].startswith("projected_"):
            proxy_q = (q[0],) + (0,) * (DIMENSION - 1)
            record["error_over_proxy_RMS_upper"] = proxy_observer.check(proxy_q, words)["RMS_error_ratio_upper"]
            if name == "adaptive_source":
                assert record["objects_read_B"]["original_key"] > 0
            else:
                assert record["objects_read_B"]["original_key"] == 0
        if name == "groups" or details["branch"] == "global_mean":
            if details["branch"] != "original_dense":
                assert record["objects_read_B"]["original_value"] == 0
        heads[label] = record
        fold(aggregate, ports)
    return {"writer": writer, "index_sha256_by_stream": {k: digest(v) for k, v in files.items() if k != "source"},
            "heads": heads, "four_head_union": bill(aggregate, objects)}, files


def sign_coverage(exact_bytes, common_bytes, samples):
    rng = np.random.default_rng(SEED + 917)
    exact_pass = projected_pass = mean_pass = 0
    for _ in range(samples):
        signs = rng.integers(0, 2, DIMENSION)
        q = [(2 * int(s) - 1) * BF_UNIT for s in signs]
        q[0] *= int(rng.choice([8, 64, 128]))
        _, _, full, residual = buy_widths(Purchaser(common_bytes), q)
        exact_pass += native_gate(Purchaser(exact_bytes), q)
        projected_pass += halfwidth_at_most(residual, 1, 100)
        mean_pass += halfwidth_at_most(full, 3, 64)
    return {"samples": samples, "residual_signs": "independent Rademacher, magnitude one",
            "leading_coordinate": "random sign and random magnitude in {8,64,128}",
            "old_exact_gate_pass": exact_pass, "projected_adaptive_gate_pass": projected_pass,
            "whole_mean_gate_pass": mean_pass}


def paid_order_witnesses(rows, qset, exact_index):
    """Post-issue original-score checks on the old order and the scalar order."""
    keys, _ = independent_matrix(rows["key"])
    _, root_count = SNAPSHOT.unpack_from(exact_index)
    descs = list(ROOT_DESC.iter_unpack(exact_index[SNAPSHOT.size:SNAPSHOT.size + ROOT_DESC.size * root_count]))
    orders = {"original_sum_order": [], "projected_scalar_order": []}
    start = 0
    for size, _, perm, *_ in descs:
        physical = np.frombuffer(exact_index, dtype="<u4", count=size, offset=perm)
        orders["original_sum_order"].append(physical)
        orders["projected_scalar_order"].append(start + np.argsort(keys[start:start + size, 0], kind="stable"))
        start += size
    max_key = int(np.max(np.abs(keys)))
    result = {}
    for name, q in qset.items():
        shift = min((abs(a) & -abs(a)).bit_length() - 1 for a in q if a)
        reduced = [a >> shift for a in q]
        safe = (max_key * sum(abs(a) for a in reduced)).bit_length() < 62
        dots = keys @ np.asarray(reduced, dtype=np.int64 if safe else object)
        result[name] = {}
        for order_name, roots in orders.items():
            witnesses = {}
            for idx in roots:
                differences = np.diff(dots[idx])
                for label, mask in (("strict_increase", differences > 0), ("strict_decrease", differences < 0)):
                    positions = np.flatnonzero(mask)
                    if len(positions) and label not in witnesses:
                        i = int(positions[0])
                        witnesses[label] = [int(idx[i]), int(idx[i + 1])]
            assert len(witnesses) == 2
            result[name][order_name] = witnesses
    return result


def run_panel(n, spacing):
    rows, witness_ids = fixture(n)
    qset = panel_queries()
    observer = DenseObserver(rows)
    proxy = rows.copy()
    proxy["key"][:, 1:] = 0  # dense observer only
    proxy_observer = DenseObserver(proxy, Fraction(39, 1000))
    info = {
        "rows": n, "input_BF16_sha256": digest(rows.tobytes()), "source_KV_B": rows.nbytes,
        "full_affine_rank": verify_basis(rows, witness_ids),
        "distinct_projected_scalars": len(np.unique(rows["key"][:, 0])),
        "four_supplied_native_queries_B": 2 * DIMENSION * len(qset),
        "four_emitted_FP32_outputs_B": 4 * DIMENSION * len(qset),
    }
    for method in ("adaptive", "groups", "mean"):
        info[method], files = run_method(rows, method, qset, observer, proxy_observer, spacing)
    common_bytes = files["common"]
    source_scalar, _ = run_method(rows, "adaptive_source", qset, observer, proxy_observer, spacing)
    for label in qset:
        assert source_scalar["heads"][label]["output_FP32_sha256"] == info["adaptive"]["heads"][label]["output_FP32_sha256"]
    info["adaptive_scalar_from_original"] = source_scalar
    if spacing != 1:
        by_rank, _ = run_method(rows, "adaptive", qset, observer, proxy_observer, 1)
        for label in qset:
            assert by_rank["heads"][label]["output_FP32_sha256"] == info["adaptive"]["heads"][label]["output_FP32_sha256"]
        info["adaptive_every_rank"] = by_rank

    raw, exact_index, writer = seal_checkpoints(rows, spacing)
    grouped_source, grouped_index = Purchaser(raw), Purchaser(exact_index)
    old = {}
    original_values, vs = independent_matrix(rows["value"])
    energy_cap = int(np.max(np.sum(original_values * original_values, axis=1))) << (2 * (vs + 16))
    mean_words = np.frombuffer(common_bytes, dtype="<u4", count=DIMENSION, offset=MEAN_ADDRESS)
    mean_lower = {}
    for label, q in qset.items():
        source, index = Purchaser(raw), Purchaser(exact_index)
        words, details = adaptive_query(source, index, q)
        assert details["branch"] == "dense"
        old[label] = details | price(source, index) | compact_observation(observer.check(q, words))
        mean_lower[label] = lower_mean_error(mean_words, words, old[label]["error_over_original_RMS_upper"],
                                             energy_cap)
        grouped_source.lines.update(source.lines)
        grouped_index.lines.update(index.lines)
    info["exact_monotone"] = {"writer": writer, "index_sha256": digest(exact_index),
                                "heads": old, "four_head_union": price(grouped_source, grouped_index)}
    # Every old-gate branch executed the unchanged dense reader on the full original source.
    assert len(grouped_source.lines) * LINE == rows.nbytes
    info["dense"] = {
        "shared_original_key_read_B": rows.nbytes // 2, "shared_original_value_read_B": rows.nbytes // 2,
        "total_shared_read_B": rows.nbytes,
        "outputs": {name: {k: head[k] for k in ("error_over_original_RMS_upper", "output_FP32_sha256")}
                    for name, head in old.items()},
    }
    info["random_sign_gate_screen"] = sign_coverage(exact_index, common_bytes, 512)
    info["observer_strict_original_dot_increase_and_decrease_row_IDs"] = paid_order_witnesses(rows, qset, exact_index)
    info["unchecked_global_mean_error_over_original_RMS_lower"] = mean_lower
    return info


def native_case(rows, q, method="adaptive", axis=0):
    files, objects, writer = seal(rows, method, spacing=4, axis=axis)
    ports = ports_for(files)
    words, details = query(ports, q, method)
    full, resid = details.pop("full_width_dot_units"), details.pop("residual_width_dot_units")
    result = details | bill(ports, objects) | compact_observation(audit(rows, q, words)) | {
        "box_full_halfwidth_upper": halfwidth_string(full),
        "box_residual_halfwidth_upper": halfwidth_string(resid),
        "resident_index_B": writer["resident_index_B"],
    }
    return result, words


def controls():
    cases = {}
    rows = np.zeros(2, dtype=SOURCE_ROW)
    rows["key"][:, 0] = as_words([-0.5, 0.5])
    rows["value"][:, 0] = as_words([-1, 1])
    q = (BF_UNIT,) + (0,) * (DIMENSION - 1)
    result, words = native_case(rows, q)
    assert result["branch"] == "global_mean" and not np.any(words)
    assert Fraction(39, 1000) < Fraction(result["error_over_original_RMS_upper"]) < Fraction(1, 20)
    cases["original_5pct_not_proxy_3p9pct"] = result
    try:
        audit(rows, q, words, Fraction(39, 1000))
    except AssertionError:
        pass
    else:
        raise AssertionError("the stricter observer must reject this valid 5% output")
    rows["key"][:, 0] = as_words([-1, 1])
    for bits in (950, 1300):
        q = (1 << bits,) + (0,) * (DIMENSION - 1)
        result, words = native_case(rows, q)
        assert words[0] == 0x3F800000 and not np.any(words[1:])
        assert isinstance(result["original_score_span_approx"], float if bits == 950 else str)
        cases[f"wide_query_span_{bits}_bits"] = result
    q = [0] * DIMENSION
    rows = np.zeros(257, dtype=SOURCE_ROW)
    q[2] = BF_UNIT
    cases["zero_original_RMS"], _ = native_case(rows, q)
    rows["value"][0, :2] = (0x0001, 0x8001)
    result, words = native_case(rows, q)
    assert 0 < int(words[0]) < 1 << 23 and int(words[1]) == (1 << 31 | int(words[0]))
    cases["signed_subnormal_outputs"] = result | {"first_words": [hex(int(w)) for w in words[:2]]}

    rows = np.zeros(2, dtype=SOURCE_ROW)
    rows["key"][:, 1] = as_words([-1, 1])
    rows["value"][:, 0] = as_words([-1, 1])
    q = [0] * DIMENSION
    q[1] = 32 * BF_UNIT
    result, words = native_case(rows, q)
    assert result["branch"] == "original_dense" and words[0] != 0
    cases["unsafe_omitted_residual"] = result | {
        "unchecked_projected_output": 0,
        "unchecked_error_over_original_RMS": "tanh(32/sqrt(128)) > 0.99",
    }
    rows = np.zeros(3, dtype=SOURCE_ROW)
    rows["key"][:, 1] = as_words([-1, -1, 1])
    rows["value"][:, 0] = as_words([-1, -1, 1])
    result, _ = native_case(rows, q)
    assert result["branch"] == "original_dense"
    cases["rootwise_common_shifts_do_not_cancel_globally"] = result | {
        "root_sizes": [2, 1], "within_root_residual_widths": [0, 0],
        "unchecked_projected_mean": "-1/3", "unchecked_error_over_original_RMS_lower": "1.3",
    }

    # A very large common residual is irrelevant to probabilities. The stored range is zero.
    rows, _ = fixture(257)
    rows["key"][:, 1:] = 0
    rows["key"][:, 17] = as_words([2**40])[0]
    rows["key"][:, [0, 37]] = rows["key"][:, [37, 0]]
    q = [0] * DIMENSION
    q[37] = 16 * BF_UNIT
    q[17] = (1 << 704) + 1
    result, words = native_case(rows, q, axis=37)
    assert result["branch"] == "projected_adaptive" and result["box_residual_halfwidth_upper"] == "0"
    no_copy, source_words = native_case(rows, q, "adaptive_source", axis=37)
    assert np.array_equal(words, source_words) and no_copy["objects_read_B"]["original_key"] > 0
    cases["nonzero_axis_wide_common_shift"] = result | {
        "selected_axis_zero_based": 37, "query_lattice_coordinate_bits": q[17].bit_length(),
        "original_roots": len(rows).bit_count(), "source_scalar_reader": no_copy,
    }

    # A tighter scalar evaluator gets a larger error budget for the projection itself.
    rows, _ = fixture(257)
    q = list(panel_queries()["moderate"])
    q[1:] = [4 * x for x in q[1:]]
    adaptive, _ = native_case(rows, q)
    groups, _ = native_case(rows, q, "groups")
    assert adaptive["branch"] == "original_dense" and groups["branch"] == "projected_groups"
    cases["different_proxy_budgets"] = {"adaptive": adaptive, "grouped": groups}

    # Even inside 0.01, an active value on the less likely original row has larger proxy RMS.
    rows = np.zeros(2, dtype=SOURCE_ROW)
    rows["key"][:, 1] = as_words([0, -(2**-3)])
    rows["value"][1, 0] = 0x3F80
    q = [0] * DIMENSION
    q[1] = BF_UNIT
    result, _ = native_case(rows, q)
    cases["original_RMS_differs_from_proxy_RMS"] = result | {
        "proxy_RMS_squared": "1/2",
        "original_RMS_squared": "1/(1+exp(1/(8*sqrt(128)))) < 1/2",
    }

    with localcontext() as ctx:
        ctx.prec = 60
        for tolerance, numerator, denominator in (("adaptive", 1, 100), ("grouped", 3, 64)):
            eta = Decimal(numerator) / Decimal(denominator)
            c = Decimal("0.039") if tolerance == "adaptive" else Decimal("0.0028")
            term = (eta.exp() - (-eta).exp()) / 2 + c * eta.exp()
            assert term < Decimal("0.05")
            cases[tolerance + "_transfer_bound_approx"] = str(term)
    for eta, c in [(Fraction(1, 100), Fraction(39, 1000)), (Fraction(3, 64), Fraction(7, 2500))]:
        assert eta / (1 - eta**2) + c / (1 - eta) < Fraction(1, 20)
    assert (Fraction(1, 45000) + Fraction(1, 362)) / (1 - Fraction(1, 2**31)) < Fraction(7, 2500)
    # Exact likelihood endpoint checks. r=(1,R), E[high]=1/(R+1) attains the bound.
    for R in (Fraction(2), Fraction(65, 64), Fraction(10**20, 3)):
        p = 1 / (R + 1)
        m = (1 - p) + p * R
        var = (1 - p) * (1 - m)**2 + p * (R - m)**2
        assert var / m**2 == (R - 1)**2 / (4 * R)
        assert ((R*R + 1) / 2) / R > 1
    cases["sharp_real_score_checks"] = {
        "endpoint_ratios_R": ["2", "65/64", "10^20/3"],
        "exact_CV_squared": "(R-1)^2/(4R)",
        "proxy_to_original_RMS_squared_at_the_same_witness": "(R^2+1)/(2R)",
    }
    # Refute c*cosh(eta)+sqrt(1+c^2)*sinh(eta) for an arbitrary proxy error.
    # For u=exp(eta), t=sinh(eta), h=cosh(eta), s=sqrt(cosh(2eta)), s-h=t^2/(s+h).
    # If s,h<2 and t>2c, c(s-h)>c*t^2/4>t*c^2/2 >= t(sqrt(1+c^2)-1).
    rejected = []
    for u, c in ((Fraction(2), Fraction(39, 1000)), (Fraction(129, 128), Fraction(1, 1000))):
        t = (u - 1/u) / 2
        h = (u + 1/u) / 2
        s_squared = (u**2 + 1/u**2) / 2
        assert s_squared - h*h == t*t and s_squared < 4 and h < 2 and t > 2*c
        rejected.append({"exp_eta": str(u), "c": str(c), "sinh_eta": str(t)})
    cases["rejected_joint_transfer_real_score_witnesses"] = rejected
    # R=4, values (-1,4). This counterexample to the joint bound even uses a finite FP32 x.
    c = Fraction(39, 1000)
    x = Fraction(103, 64)
    assert (x - Fraction(3, 2))**2 <= c*c * Fraction(17, 2)
    assert x / 2 > c * Fraction(5, 4) + Fraction(3, 4) * (1 + c*c / 2)
    cases["rejected_joint_transfer_FP32_word_real_scores"] = {
        "p_original": ["4/5", "1/5"], "p_proxy": ["1/2", "1/2"],
        "values": [-1, 4], "c": "39/1000", "actual_FP32_x": str(x),
        "actual_error_over_original_RMS": str(x / 2),
    }
    return cases


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="*", default=[4096, 16384, 65536])
    ap.add_argument("--spacing", type=int, default=64)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = {
        "base": "e0c0c0d72ff12721ba72744eae3bac4cd69611b0",
        "seed": SEED, "checkpoint_spacing": args.spacing,
        "machine_scope": "paid 128-byte backing lines, shared across four heads within a call",
        "controls": controls(), "incremental_writer": run_history(fixture(259)[0], panel_queries(), args.spacing),
        "panels": [run_panel(n, args.spacing) for n in args.sizes],
    }
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
