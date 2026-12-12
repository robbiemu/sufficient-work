"""Replay the independent projection review from the repository root."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import json
from math import factorial, isqrt
from pathlib import Path
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TARGET = HERE.parents[1] / "projection"
sys.path.insert(0, str(TARGET))
import projection
import observer
from check_projection import fixture, panel_queries
from packing import (ReadOnlyPort, binary_scale, charge, history_ledger, layout, mean_lower,
                     narrow_values, review_method, strict_order_pairs)

U = 1 << 133
EXPECTED_TARGET = "b6c4d111fb6086920afb6f36dddac39d63db65780d21651f0f49be1137d70a95"
ORIGINAL_TARGET = "268756fd44709438b8fffb2d3e8c5b5833653627d8a70165bd93964f08eb790e"
EXPECTED_DEPENDENCY = "1c5ab0ce6939708c0de786b94e5265304377c6947735cea030e86feda830a71c"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path, expected, inherited=None):
    assert digest(path) == expected
    for entry in path.read_text().splitlines():
        sha, name = entry.split()
        file = path.parent / name if inherited is None else HERE / "original" / name
        if inherited is not None and not file.exists():
            file = inherited / name
        assert digest(file) == sha, name


def transfer():
    # The scalar variance identity and worst likelihood multiplier use original mass.
    for R in (F(3, 2), F(10001, 10000), F(10**22, 7)):
        p = 1 / (1 + R)
        m = (1 - p) + R * p
        chi = ((1 - p) * (1 - m)**2 + p * (R - m)**2) / m**2
        displacement = (R - 1) / 2
        assert m == 2 * R / (1 + R)
        assert displacement**2 / R == chi == (R - 1)**2 / (4 * R)
        assert (1 + R * R) / (2 * R) > 1
    rare, R = F(1, 10**16), F(9)
    rms_ratio_sq = R / (1 + rare * (R - 1))
    assert R - F(1, 10**12) < rms_ratio_sq < R
    for h, c in [(F(1, 100), F(39, 1000)), (F(3, 64), F(7, 2500))]:
        # Geometric majorants from the Maclaurin series for exp and sinh.
        assert h / (1 - h * h) + c / (1 - h) < F(1, 20)

    # A second joint-constant counterexample within the actual adaptive gate.
    h, c = F(1, 100), F(39, 1000)
    p, R, v, x = F(19, 40), F(5101, 5000), F(19, 16), F(6071, 65536)
    assert R == 1 + 2*h + (2*h)**2 / 2  # Strictly below exp(2h).
    changed = p * R / (1 - p + p * R)
    o, proxy = -1 + (1 + v) * p, -1 + (1 + v) * changed
    M2, M2_proxy = 1 + p * (v**2 - 1), 1 + changed * (v**2 - 1)
    assert F.from_float(struct.unpack("<f", struct.pack("<f", float(x)))[0]) == x
    assert (x - proxy)**2 <= c**2 * M2_proxy and x > o
    # cosh h <= 1 + h²/[2(1-h²)], sinh h <= h/(1-h²/6), sqrt(1+c²)<=1+c²/2.
    rejected_upper = c * (1 + h*h / (2 * (1 - h*h))) + (1 + c*c / 2) * h / (1 - h*h / 6)
    assert rejected_upper < F(49009722, 10**9) < F(490116, 10**7)
    assert (x - o)**2 > F(490116, 10**7)**2 * M2
    # Independently check the frozen author's different representable output at R=4.
    old_x = F(103, 64)
    assert (old_x - F(3, 2))**2 <= c*c * F(17, 2)
    assert old_x / 2 > c * F(5, 4) + (1 + c*c / 2) * F(3, 4)
    return {"sharp_R": ["3/2", "10001/10000", "10^22/7"],
            "rare_RMS_ratio_squared": str(rms_ratio_sq),
            "joint_counterexample_actual_cutoff": {"eta": str(h), "c": str(c), "row_tilt": str(R),
                    "p_high": str(p), "p_proxy_high": str(changed), "values": ["-1", str(v)], "FP32_x": str(x),
                    "o": str(o), "o_proxy": str(proxy), "M_squared": str(M2), "M_proxy_squared": str(M2_proxy),
                    "actual_normalized_error_strict_lower": "0.0490116", "rejected_constant_strict_upper": "0.049009722"}}


def run_reader(rows, q, method, axis=0):
    files, _, _ = projection.seal(rows, method, spacing=2, axis=axis)
    requests = {name: [] for name in files}
    ports = {name: ReadOnlyPort(data, requests[name]) for name, data in files.items()}
    words, info = projection.query(ports, q, method)
    return words, info, charge(requests, layout(files, method)), files


def native_controls():
    rows = np.zeros(2, dtype=projection.SOURCE_ROW)
    rows["key"][:, 0] = [0xbf00, 0x3f00]
    rows["value"][:, 0] = [0xbf80, 0x3f80]
    q = (U,) + (0,) * 127
    words, detail, cost, _ = run_reader(rows, q, "adaptive")
    assert detail["branch"] == "global_mean" and not np.any(words) and sum(cost.values()) == 1152
    # x=1/(2 sqrt(128)); x-x^3/3 < tanh(x) < x follows by integrating 1-tanh²(x).
    x2 = F(1, 512)
    assert x2 * (1 - x2 / 3)**2 > F(44, 1000)**2 and x2 < F(45, 1000)**2
    original_spec = importlib.util.spec_from_file_location("frozen_projection_panel", HERE / "original/check_projection.py")
    old = importlib.util.module_from_spec(original_spec)
    original_spec.loader.exec_module(old)
    failure = {}
    for name, check in (("frozen_original", lambda: old.native_case(rows, q)),
                        ("corrected_proxy_threshold", lambda: observer.audit(rows, q, words, F(39, 1000)))):
        try:
            check()
        except AssertionError:
            failure[name] = "AssertionError"
        else:
            raise AssertionError("Expected rejection of the valid original output by the 0.039 tolerance")
    examined = observer.audit(rows, q, words)
    assert F(44, 1000) < F(examined["RMS_error_ratio_upper"]) < F(45, 1000)
    controls = {"corrected_original_versus_proxy": {"old_and_strict_results": failure,
                 "analytic_actual_error": "tanh(1/(2*sqrt(128))) between 0.044 and 0.045",
                 "new_original_upper": examined["RMS_error_ratio_upper"]}}

    rows["key"][:, 0] = [0xbf80, 0x3f80]
    spans = []
    for b in (950, 1300):
        q = (1 << b,) + (0,) * 127
        results = {}
        for method in ("adaptive", "groups", "mean"):
            words, detail, _, _ = run_reader(rows, q, method)
            assert words[0] == 0x3f800000 and not np.any(words[1:])
            results[method] = detail["branch"]
        try:
            old.native_case(rows, q)
        except OverflowError:
            pass
        else:
            raise AssertionError("Expected raw-numerator binary64 conversion overflow in the original observer")
        audited = observer.audit(rows, q, words)
        display = audited["score_span_approx"]
        assert isinstance(display, float if b == 950 else str)
        with localcontext() as ctx:
            ctx.prec = 80
            physical = Decimal(2)**(b - 132) / Decimal(128).sqrt()
            assert abs(Decimal(str(display)) / physical - 1) < Decimal("1e-12")
        spans.append({"lattice_query_high_bit": b, "span": display, "branches": results,
                      "previous_observer": "OverflowError", "new_original_upper": audited["RMS_error_ratio_upper"]})
    controls["wide_varying_queries"] = spans

    axis = 97
    rows = np.zeros(7, dtype=projection.SOURCE_ROW)
    rows["key"][:, axis] = [0x8000, 0, 0, 0x3f80, 0xbf80, 0x3f80, 0x3f80]
    rows["key"][:, 119] = 0x5380  # constant coordinate 2^40
    hi = np.flatnonzero(rows["key"][:, axis] == 0x3f80)
    lo = np.flatnonzero(rows["key"][:, axis] == 0xbf80)
    rows["value"][hi, :4] = [0x7f7f, 0xff7f, 1, 0x8001]
    rows["value"][lo, :4] = [0xff7f, 0x7f7f, 0x8001, 1]
    extremes = {}
    for sign in (1, -1):
        q = [0] * 128
        q[axis], q[119] = sign * ((1 << 722) + 1), (1 << 1100) + 3
        expected = (rows["value"][hi[0] if sign > 0 else lo[0]].astype("<u4") << 16)
        for method in ("adaptive", "adaptive_source", "groups", "mean"):
            words, info, cost, files = run_reader(rows, q, method, axis)
            assert np.array_equal(words, expected)
            assert info["residual_width_dot_units"] == 0
            if method == "adaptive_source":
                assert cost["original_key"] > 0 and len(files["scalar"]) == 0
            if method == "groups":
                assert not cost["original_key"] and not cost["original_value"]
                grouped = [struct.unpack_from("<6Q", files["aux"], 16 + 48*i) for i in range(3)]
                assert [desc[1] for desc in grouped] == [2, 2, 1]
                counted = [struct.unpack_from("<HI", files["aux"], grouped[0][2] + 6*i) for i in range(2)]
                assert counted == [(0, 3), (0x3f80, 1)]
            extremes[f"{sign:+d}/{method}"] = {"branch": info["branch"], "first_words": [hex(int(x)) for x in words[:4]]}
    controls["signed_zero_ties_maximum_BF16_and_subnormal_FP32"] = extremes
    rows["value"] = 0
    zero = {}
    for method in ("mean", "adaptive", "groups"):
        words, detail, _, _ = run_reader(rows, q, method, axis)
        assert not np.any(words) and observer.audit(rows, q, words)["RMS_error_ratio_upper"] == "0"
        zero[method] = detail["branch"]
    controls["zero_original_RMS"] = zero

    rows = np.zeros(2, dtype=projection.SOURCE_ROW)
    rows["key"][1, :2] = [0x3f80, 0x0001]
    rows["value"][:, 0] = [0xbf80, 0x3f80]
    boundary = {}
    for method, a, b in [("adaptive", 1, 100), ("groups", 3, 64)]:
        last = isqrt(128 * (2*a*U**2)**2 // b**2)
        selections = []
        for delta in (0, 1):
            q = [64 * U, last + delta] + [0] * 126
            _, details, cost, _ = run_reader(rows, q, method)
            assert details["residual_width_dot_units"] == last + delta
            assert details["branch"] == ("projected_" + method if delta == 0 else "original_dense")
            assert cost["count_axis_extrema"] == 640
            if delta:
                assert cost["original_key"] + cost["original_value"] == rows.nbytes
            selections.append(details["branch"])
        boundary[method] = selections
    controls["adjacent_exact_squared_gate_numerators"] = boundary

    rows = np.zeros(3, dtype=projection.SOURCE_ROW)
    rows["key"][:, 1] = rows["value"][:, 0] = [0xbf80, 0xbf80, 0x3f80]
    q = (0, 32 * U) + (0,) * 126
    words, details, cost, _ = run_reader(rows, q, "adaptive")
    assert details["branch"] == "original_dense" and cost["count_axis_extrema"] == 640 and sum(cost.values()) == 2176
    assert sum(F(5)**k / factorial(k) for k in range(8)) > 118
    controls["local_zero_widths_global_failure"] = {"root_sizes": [2, 1], "incorrect_original_normalized_error_strict_lower": "1.3",
                                                    "charged_header_plus_dense_B": sum(cost.values())}
    return controls


def main():
    check_manifest(TARGET / "SHA256SUMS", EXPECTED_TARGET)
    check_manifest(TARGET.parent / "alternatives/SHA256SUMS", EXPECTED_DEPENDENCY)
    check_manifest(HERE / "original-SHA256SUMS", ORIGINAL_TARGET, TARGET)
    published = json.loads((TARGET / "receipt.json").read_text())
    first = json.loads((HERE / "original/receipt.json").read_text())
    for field in first:
        if field == "controls":
            assert all(published[field][k] == v for k, v in first[field].items())
            assert set(published[field]) - set(first[field]) == {"original_5pct_not_proxy_3p9pct", "wide_query_span_950_bits", "wide_query_span_1300_bits"}
        else:
            assert published[field] == first[field]
    result = {"base": published["base"], "final_manifest": EXPECTED_TARGET, "original_manifest": ORIGINAL_TARGET,
              "alternatives_manifest": EXPECTED_DEPENDENCY, "final_author_receipt": digest(TARGET / "receipt.json"),
              "first_author_receipt": digest(HERE / "original/receipt.json"), "transfer": transfer(), "native_controls": native_controls()}
    qset = panel_queries()
    bits = bytearray()
    for q in qset.values():
        for coord in q:
            word, = struct.unpack("<I", struct.pack("<f", float(F(coord, U))))
            assert word & 65535 == 0
            bits.extend((word >> 16).to_bytes(2, "little"))
    assert len(bits) == 1024
    result["supplied_four_query_words_sha256"] = sha256(bits).hexdigest()
    result["append_history"] = history_ledger(fixture(259)[0], qset, published["incremental_writer"])
    panels = []
    for panel in published["panels"]:
        n = panel["rows"]
        rows, ids = fixture(n)
        key_unit = binary_scale(rows["key"])
        keys = narrow_values(rows["key"], key_unit)
        values = narrow_values(rows["value"], 4)
        basis = keys[ids]
        assert not np.any(basis[0]) and np.array_equal(basis[1:128, 1:], np.eye(127, dtype=np.int64) * (key_unit // 2048))
        assert not np.any(basis[1:128, 0]) and not np.any(basis[128, 1:]) and basis[128, 0] == key_unit
        lower = {name: mean_lower(keys, values, q, key_unit) for name, q in qset.items() if name != "diffuse"}
        assert all(F(x) > F(5147, 100000) for x in lower.values())
        methods = {}
        for method, g, name in [("adaptive", 1, "adaptive_every_rank"), ("adaptive", 64, "adaptive"),
                               ("adaptive_source", 64, "adaptive_scalar_from_original"), ("groups", 64, "groups"),
                               ("mean", 64, "mean"), ("exact_monotone", 64, "exact_monotone"), ("dense", 64, "dense")]:
            methods[name] = review_method(rows, qset, panel, method, g, name)
        panels.append({"rows": n, "original_KV_sha256": panel["input_BF16_sha256"], "basis_rank": 128,
                       "exact_key_grid_denominator": key_unit,
                       "original_strict_adjacent_pairs_checked": strict_order_pairs(keys, qset, panel),
                       "unchecked_uniform_mean_original_RMS_lower": lower, "methods": methods})
    result["panels"] = panels
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
