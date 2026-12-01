#!/usr/bin/env python3
"""Check the regional center return against independent dense or rational arithmetic."""

from argparse import Namespace
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from kv_cert_intervals import exp_bounds, norm_bounds, scores, scores_shifted_exact
from kv_cert_reference import adversarial_fixtures, dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import global_norms
from replay_kv_region_index import (
    CHUNK, LEAF, Regions, center_output, directed_missing_bounds, layer_rows, output_check, served,
)


def rational(value):
    return Fraction.from_float(float(value))


def opposed_endpoints():
    # The same opened vectors and mass bound admit both extrema. Returning the
    # opened mean on the negative completion would give 8% normalized error.
    query = np.zeros((1, 1))
    keys = np.zeros((25, 1))
    weights = np.ones((1, len(keys)))
    keep = np.arange(24)
    points = []
    for sign in (-1., 1.):
        values = np.ones_like(keys)
        values[-1] = sign
        args = (keep, (weights, weights), values, 1., 1., np.ones(1))
        assert output_check(*args) is None
        output, missing, upper = output_check(*args, center=True)
        assert rational(missing) >= Fraction(1, 25) and rational(upper) < Fraction(1, 20)
        assert reference_error_bounds(output, dense_reference_bounds(query, keys, values))[1][0] <= upper
        assert .95999999999999 < output[0, 0] < .96000000000001
        points.append(output)
    assert np.array_equal(*points)


def rejected_scales_and_cutoffs():
    values = np.asarray([[2.**-100]])
    tiny_weight = np.asarray([[2.**-1000]])
    one = np.ones_like(tiny_weight)
    keep = np.array([0])
    cap = float(values[0, 0])
    for u in (0., 2.**-1005):
        for center in (False, True):
            assert output_check(keep, (tiny_weight, tiny_weight), values, cap, cap,
                                np.array([u]), center=center) is None
    for unseen in (-np.nextafter(0., 1.), np.inf, np.nan, 1. / 19.):
        assert output_check(keep, (one, one), values, cap, cap, np.array([unseen]), center=True) is None
    huge = np.asarray([[2.**1000]])
    large_value = np.asarray([[2.**110]])
    assert output_check(keep, (huge, huge), large_value, 2.**110, 2.**110,
                        np.zeros(1), center=True) is None
    assert output_check(keep, (one, one), values, 0., np.inf, np.zeros(1), center=True) is None
    legacy = output_check(keep, (one, one), values, cap, cap, np.zeros(1))
    center = output_check(keep, (one, one), values, cap, cap, np.zeros(1), center=True)
    assert np.array_equal(legacy[0], center[0]) and np.array_equal(center[0], values)


def represented_scaling():
    # Compare the exact real (1-u)*a with the binary64 vector returned for
    # represented a. Include a subtraction that rounds back to one and a
    # component product that rounds to a subnormal.
    least = np.nextafter(0., 1.)
    for u in (0., 2.**-60, np.nextafter(.04, 1.), np.nextafter(.05, 0.)):
        for row, cap in (([.375, -.6875, .125], 1.), ([11*least, -least, 0.], 2.**-133)):
            point, error = center_output(np.array([row]), np.array([u]), np.zeros(1), cap)
            scale = 1 - rational(u)
            squared = sum((rational(x) - scale*rational(a))**2 for x, a in zip(point[0], row))
            margin = (rational(error[0]) - rational(u)) * rational(cap)
            assert margin >= 0 and squared <= margin**2


def rational_weights():
    rng = np.random.default_rng(416771)
    for _ in range(64):
        count = 32
        weights = rng.integers(1, 65, size=count)
        weights[-1] = 1
        values = rng.integers(-8, 9, size=(count, 4)).astype(float)
        values = np.ldexp(values, rng.integers(-120, 118, size=(count, 1)))
        scale_lo, scale_hi = norm_bounds(values)
        # The envelope can substantially overstate the single omitted weight.
        unopened = np.array([float(rng.integers(1, 25))])
        w = weights.astype(float)[None, :]
        point, missing, upper = output_check(np.arange(count-1), (w, w), values,
                                             scale_lo.max(), scale_hi.max(), unopened, center=True)
        z = int(weights.sum())
        assert Fraction(1, z) <= rational(missing) and rational(upper) <= Fraction(1, 20)
        peak_squared = max(sum(rational(v)**2 for v in row) for row in values)
        squared = Fraction(0)
        for x, column in zip(point[0], values.T):
            mean = sum(int(weight)*rational(v) for weight, v in zip(weights, column)) / z
            squared += (mean - rational(x))**2
        assert squared <= rational(upper)**2 * peak_squared


def directed_bf16():
    checked = []
    for name, query, keys, values in adversarial_fixtures():
        reference = dense_reference_bounds(query, keys, values)
        lo, hi = norm_bounds(values)
        weights = exp_bounds(*scores_shifted_exact(query, keys))
        result = output_check(np.arange(len(keys)), weights, values, lo.max(), hi.max(),
                              np.zeros(len(query)), center=True)
        assert result is not None and result[1] == 0.
        observed = reference_error_bounds(result[0], reference)[1].max()
        assert observed <= result[2] and rational(result[2]) <= Fraction(1, 20)
        if name == "binary32_norm_overflow":
            # The persistent FP32 norm endpoint overflows. Exercise the actual
            # dense integer/Decimal completion, including its returned vector.
            bounds = global_norms(values)[:2]
            assert np.isinf(bounds[1])
            bank = np.zeros((8*len(query), query.shape[1]))
            index = Regions.build(keys[:0], bank)
            mass = np.full((len(query), len(keys)), 1. / len(keys))
            item = served(query, keys, values, index, scores(query, keys),
                          (*bounds, np.linalg.norm(values, axis=1).max()), mass @ values, mass,
                          profile=True, chronological=False, reference=reference,
                          warm_mass=.97, radial=True, center_return=True)
            assert item["numerical_fallback"] and item["dense_completion"]
            assert item["independent_directed_output_error_upper"] <= item["certified_output_error"]
        checked.append(name)
    return checked


def common_offset_replay():
    # Repeat the same two BF16 rows so the second query also visits a sealed
    # chunk. The true mean is the same at both positions. Binary64 gives zero.
    width = 128
    query = np.zeros((6, width))
    query[:, :2] = [2.**60, 1.]
    pair = np.zeros((2, width))
    pair[:, :2] = [[2.**60, 128.], [2.**60, 0.]]
    value_pair = np.zeros_like(pair)
    value_pair[:, 0] = [1., -1.]
    logits = query @ pair.T / np.sqrt(width)
    assert np.array_equal(logits[:, 0], logits[:, 1])
    reference = dense_reference_bounds(query, pair, value_pair)
    assert np.all((.99997559136 < reference.lower[:, 0]) & (reference.upper[:, 0] < .99997559137))

    def words(array):
        return (array.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)

    options = Namespace(rephase=False, chronological=False, repacked=False, eager_profiles=False,
                        method=("radial97", "radial97_center"), cohort="fixture",
                        directed_layer=0, directed_prompt="common-offset")
    metadata = {"id": "common-offset", "workload": "fixture"}
    positions = [1, CHUNK+1]
    with TemporaryDirectory() as temp:
        path = Path(temp) / "layer_00.npz"
        repeats = CHUNK//2+1
        np.savez(path, q=words(np.stack((query, query))), query_positions=positions,
                 k=words(np.tile(pair, (repeats, 1))[:, None, :]),
                 v=words(np.tile(value_pair, (repeats, 1))[:, None, :]))
        # Loose geometric enclosures may overflow before the exact retry.
        with np.errstate(over="ignore"):
            rows, _ = layer_rows((path, metadata, np.zeros((6, 8, width)), None, options))
    assert [row["position"] for row in rows] == positions
    assert [row["leaves"] for row in rows] == [0, CHUNK//LEAF]
    for row in rows:
        # Slot zero requests an independent audit. The sealed query triggers
        # its own audit through the exact retry.
        for item in row["methods"].values():
            assert item["numerical_fallback"] and item["dense_completion"]
            assert item["historical_keys"] == row["position"]
            assert item["actual_missing"] == item["independent_directed_missing_upper"] == 0.
            assert 0. <= item["actual_output_error"] == item["independent_directed_output_error_upper"] < 1e-12
            assert item["actual_output_error"] <= item["certified_output_error"] < .05


def per_head_diagnostics():
    # Head zero misses about 2.47e-54. The others miss about 2.4%, so an
    # incorrect ordinary diagnostic on head zero can pass a group-maximum check.
    query = np.zeros((6, 4))
    query[:, 0] = 2.
    query[0, 0] = 32.
    keys = np.zeros((CHUNK+1, 4))
    keys[-1, 0] = 8.
    values = np.ones((len(keys), 1))
    interval = scores(query, keys)
    logits = query @ keys.T / 2.
    mass = np.exp(logits - logits.max(axis=1, keepdims=True))
    mass /= mass.sum(axis=1, keepdims=True)
    dense = mass @ values
    index = Regions.build(keys[:-1], np.zeros((6*8, 4)))
    for center in (False, True):
        def replay(diagnostic_output, diagnostic_mass, reference=None):
            return served(query, keys, values, index, interval, (1., 1., 1.), diagnostic_output,
                          diagnostic_mass, profile=True, chronological=False, reference=reference,
                          warm_mass=.97, radial=True, center_return=center)

        ordinary = replay(dense, mass)
        assert .02 < ordinary["actual_missing"] < .025 and ordinary["historical_keys"] < CHUNK
        assert "independent_directed_output_error_upper" not in ordinary
        for kind in ("output", "mass", "nonfinite"):
            diagnostic_output, diagnostic_mass = dense.copy(), mass.copy()
            if kind == "output":
                diagnostic_output[0, 0] -= .005
            elif kind == "mass":
                diagnostic_mass[0] = mass[1]
            else:
                diagnostic_mass[0] = np.nan
            item = replay(diagnostic_output, diagnostic_mass)
            assert not item["numerical_fallback"] and item["historical_keys"] == ordinary["historical_keys"]
            for actual, directed in (("missing", "missing_upper"), ("output_error", "output_error_upper")):
                assert 0. <= item["actual_"+actual] == item["independent_directed_"+directed] <= item["certified_"+actual]
        # A directed reference outside head zero's own certificate must fail,
        # even though the discrepancy is below the group's reported bound.
        reference = dense_reference_bounds(query, keys, values)
        reference.lower[0, 0] = reference.upper[0, 0] = .995
        with np.testing.assert_raises_regex(ArithmeticError, "directed dense output"):
            replay(dense, mass, reference)

    # The exact 1/32 mass is a closed endpoint. One binary64 step below it
    # must still fail after refining the independent grid.
    uniform = np.zeros((32, 1))
    keep = np.arange(32) != 0
    limit = np.array([1./32])
    assert np.array_equal(directed_missing_bounds(uniform[:1], uniform, keep, limit, 19, None), limit)
    with np.testing.assert_raises_regex(ArithmeticError, "directed missed-mass"):
        directed_missing_bounds(uniform[:1], uniform, keep, np.nextafter(limit, 0.), 19, None)


if __name__ == "__main__":
    opposed_endpoints()
    rejected_scales_and_cutoffs()
    represented_scaling()
    rational_weights()
    common_offset_replay()
    per_head_diagnostics()
    print(json.dumps({"opposed_endpoints": 2, "rejected_scales_and_cutoffs": True,
                      "represented_scaling": 8, "rational_weight_groups": 64,
                      "common_offset_replay_positions": [1, CHUNK+1], "per_head_diagnostics": True,
                      "directed_bf16_groups": directed_bf16()}))
