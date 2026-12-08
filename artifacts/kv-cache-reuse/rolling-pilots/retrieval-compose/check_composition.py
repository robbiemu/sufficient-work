"""Exact two-stage counterexample using the repository's physical rolling codec."""

from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import json
import sys

import numpy as np

repo = Path(sys.argv[1]).resolve()
rolling = repo / "artifacts/kv-cache-reuse/cross-layer-rolling/compact/program"
sys.path.insert(0, str(rolling))
import rolling_replay

rolling_replay.modules(repo, Path(__file__).resolve().parent)
import split_values


def square_norm(v):
    return sum(x * x for x in v)


def linear(*components):
    return tuple(sum(c * v[j] for c, v in components) for j in range(2))


def bf16_words(v):
    f32 = np.asarray(v, dtype="<f4")
    u32 = f32.view("<u4")
    return ((u32 + 0x7fff + ((u32 >> 16) & 1)) >> 16).astype("<u2")


def exact_coordinates(v):
    return tuple(F(float(x)) for x in v)


def finite_output(v, dtype):
    if dtype == "BF16":
        return exact_coordinates(rolling_replay.decode(bf16_words(v)))
    assert dtype == "FP32"
    return exact_coordinates(np.asarray(v, dtype="<f4"))


def main():
    # 400 physical seals and 128 exact suffix rows. The oldest seal is all
    # -400 v, subsequent 399 seals and exact suffix are all v. Equal logits.
    # The common factor 128 cancels from every mean and pressure calculation.
    v = (F(1), F(1, 4))
    omitted_v = linear((-400, v))
    assert exact_coordinates(rolling_replay.decode(bf16_words(omitted_v))) == omitted_v
    tile = np.zeros((128, 128), dtype="float32")
    tile[:, :2] = v
    tape = split_values.SplitValues(tolerance=.049, compress=True)
    tape.append(bf16_words(tile))
    assert tape.suffix_bytes(0) == 0
    f = exact_coordinates(tape.decode(0, coarse=False)[0, :2])
    _, _, _, energies, radii = tape.get_fields(0)
    row_e, row_r = F(float(energies[0])), F(float(radii[0]))
    assert row_e <= square_norm(v)
    assert square_norm(linear((1, f), (-1, v))) <= row_r**2
    assert len(set(energies)) == 1 and len(set(radii)) == 1
    original_mean = linear((F(400,401), v), (F(1,401), omitted_v))
    qz = (400 * square_norm(v) + square_norm(omitted_v)) / 401
    assert original_mean == (0, 0) and qz == 400 * square_norm(v)
    assert square_norm(v) / qz == F(1, 400)
    # Exact unit weights and rational reductions isolate the codec and casting.
    # No key/data-dependent arithmetic approximation is needed in this fixture.
    retained_candidate = linear((F(399,400), f), (F(1,400), v))
    retained_lower_Q = 399 * row_e + square_norm(v)
    receipts = {}
    for dtype in ("FP32", "BF16"):
        emitted = finite_output(retained_candidate, dtype)
        rounding_residual = linear((399, f), (1, v), (-400, emitted))
        residual_plus = 399 * row_r + sum(abs(x) for x in rounding_residual)
        conditional_sq = residual_plus**2 / (400 * retained_lower_Q)
        actual_full_sq = square_norm(emitted) / qz
        assert conditional_sq < F(49, 1000)**2
        assert actual_full_sq > F(1, 20)**2
        u_print = sqrt(float(conditional_sq))
        receipts[dtype] = dict(words=[str(x) for x in emitted],
                               conditional_upper=u_print,
                               complete_input_error=sqrt(float(actual_full_sq)),
                               unchanged_output_bound=sqrt(u_print**2 + (1 + u_print)**2 / 400))
    # HT energy is never a substitute for the dense original energy. At
    # threshold 1, the light row with w=1/100 and v=100 can hit or miss.
    # The exact window row has weight 1 and value 0.
    true_z, true_q = 1 + F(1, 100), F(1, 100) * 100**2
    hit_z, hit_q = F(2), F(100**2)
    miss_q = F(0)
    assert hit_z * hit_q / (true_z * true_q) == F(20000, 101)
    assert miss_q < true_q < hit_q

    # A positive three-row gate, exact interval endpoints/word residuals.
    # The exact window is 1 at weight 1 and two light values are +-1 with
    # weight 1/512. At threshold 1/128 each light row has hit chance 1/4.
    # The population bound uses only the two light rows, norm<=1, c=1.
    # For an independent reader, these finite deterministic bounds replace
    # the statistical confidence inputs while exercising their interface.
    theta, light_weight = F(1, 128), F(1, 512)
    z = 1 + 2 * light_weight
    q = z
    numerator = F(1)
    worst_actual, worst_bound = 0., 0.
    for first in (0, 1):
        for second in (0, 1):
            a = 1 + (first + second) * theta
            sample_n = 1 + (first - second) * theta
            # Both light reconstructions have a positive absolute error of
            # 1/32 versus the original values, even for the negative row.
            proposal = (sample_n + (first + second)*theta/32) / a
            word = finite_output((proposal, 0), "BF16")[0]
            sample_code = (first + second) * theta / 32
            sample_numeric = abs(sample_n + sample_code - a * word)
            sample_residual = sample_code + sample_numeric
            assert abs(sample_n - a * word) <= sample_residual
            assert abs((sample_n - numerator) - (a - z)) <= 4 * theta
            # D in [1,1+2 theta], Q>=1, |v_i-c|<=2, each |a_i-w_i|<=theta.
            # Endpoints certify every actual BF16 word at target 1/20.
            bound = max(float(sample_residual + 4 * theta + abs(a - d)*abs(word-1))/sqrt(float(d))
                        for d in (F(1), 1 + 2*theta))
            for d in (F(1), 1 + 2 * theta):
                lhs = sample_residual + 4 * theta + abs(a - d) * abs(word - 1)
                assert lhs * lhs <= F(1, 20)**2 * d
            actual = abs(float(numerator - z*word)) / sqrt(float(z*q))
            assert actual <= bound
            worst_actual, worst_bound = max(worst_actual, actual), max(worst_bound, bound)
    # Two-row spectral failure: (1,-1) and sparse weights (1,0) give true
    # error one; full-width centered spread squared is 1/2, sigma^2=2.
    spread_sq = (F(1) - F(1, 2))**2 + (F(0) - F(1, 2))**2
    assert 2 * spread_sq == 1 and (F(1) - 1)**2 == 0
    print(json.dumps(dict(rows=51328, sealed=400, omitted_full_tiles=1,
                          ordinary_mass="1/401", exact_retained_relative_full="1/20",
                          value_code=f"{tape.prefix_bytes(0)}-byte prefix, zero refinement bytes",
                          retained_full_decode=[str(x) for x in f], emitted=receipts,
                          three_row_HT=dict(masks_checked=4, max_joint_upper=worst_bound,
                                            max_actual_error=worst_actual)), indent=2))


if __name__ == "__main__":
    main()
