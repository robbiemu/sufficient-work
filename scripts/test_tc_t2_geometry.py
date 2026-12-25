#!/usr/bin/env python3
"""Small exact controls for tc_t2_geometry.py. Provide the strict kernel path."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

import numpy as np

from tc_t2_geometry import geometry
import replay_tc_t2_certified as dense


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def shift(a, b, t):
    return [x+t*y for x, y in zip(a, b, strict=True)]


def exact(a):
    return [[F(float(z)) for z in row] for row in a]


def residual(a, basis):
    for row in basis:
        a = shift(a, row, -dot(a, row)/dot(row, row))
    return a


def run(lib, w, x, v):
    for features in (x, v):
        dense.validate(w, features, np.zeros(len(features), dtype=np.int64))
    levels, row, summary = geometry(lib, w, x, v)
    json.dumps(summary, allow_nan=False)
    assert type(row) is int and row == summary["max_id"]
    assert levels.shape == (len(x),) and levels.dtype.kind == "i"
    return levels.tolist(), row, summary


def rational(lib):
    v = np.zeros((4, 16), dtype=np.float32)
    v[0, :3] = [1.000061, .75, -.25]
    v[1, 1:4] = [-.3125, 1.25, .625]
    v[2, 2:5] = [.8125, -1., 1.375]
    v[3, 3:6] = [1.0625, .3125, -.125]
    w = np.zeros((5, 16), dtype=np.float32)
    w[:2, 15] = .8125
    w[1, 14] = 2.**-32  # Distinct exact norm, indistinguishable rounded norm.
    w[2:, :6] = np.array([[1, 4, 0, -1, 3, 0], [3, 2, -5, 7, 1, -3],
                           [-1, 4, 3, 1, -2, -6]])/256
    x = np.zeros((5, 16), dtype=np.float32)
    x[:, :4] = [[.125, 2.333, 1, -.5], [1, .75, -4.125, 1], [-.5, 2, 4, -3],
                [0, 0, 0, 0], [-2, 1, .25, -.5]]
    x[0, 6], x[1, 6], x[2, 7], x[3, 8] = 100, -250, 140, 1
    x[4, 6:8] = [-16, -20]
    levels, public, s = run(lib, w, x, v)
    assert public == 1 and s["exact_rows"] == 2 and levels[3] == 0
    assert 45 <= levels[0] <= 51 and levels[1:3] == [100, 100]
    w, x, v = map(exact, (w, x, v))
    maximum = max(dot(r, r) for r in w)
    assert dot(w[public], w[public]) == F(s["max_norm_squared_exact"]) == maximum
    assert F(s["max_norm_lower"])**2 <= maximum <= F(s["max_norm_upper"])**2
    # Independent projection by exact, unnormalized Gram-Schmidt.
    basis = []
    for row in v:
        basis.append(residual(row, basis))
    checked = 0
    for i, xi in enumerate(x):
        r = residual(xi, basis)
        p = shift(xi, r, -1)
        assert dot(p, p) <= F(s["projected_candidate_norm_upper"])**2
        assert dot(r, r) >= F(s["residual_norm_lower"])**2 > 0
        for k, wk in enumerate(w):
            pw = shift(wk, residual(wk, basis), -1)
            assert dot(pw, pw) <= F(s["projected_head_norm_upper"])**2 <= F(1, 100)
            if k == public:
                continue
            for target in (-levels[i], 0, F(levels[i], 3), levels[i]):
                new = shift(pw, r, (target-dot(pw, xi))/dot(r, r))
                assert dot(new, xi) == target
                assert all(dot(new, b) == dot(wk, b) for b in v)
                assert dot(new, new) <= F(s["replacement_norm_upper"])**2 < F(16, 25) < maximum
                assert max(abs(dot(new, b)) for b in x) <= F(s["replacement_abs_logit_upper"]) <= 128
                checked += 1
    return dict(levels=levels, rational_checks=checked, max_id=public)


def controls(lib):
    v = np.eye(4, 16, dtype=np.float32)
    w = np.zeros((4097, 16), dtype=np.float32)
    w[:, 15], w[-1, 15] = .25, .875
    x = np.zeros((5, 16), dtype=np.float32)
    x[0, 4], x[1, 4], x[2, 5], x[3, 6], x[4, 7] = 100, 250, 64, 200, 1
    levels, index, s = run(lib, w, np.tile(x, (27, 1)), v)
    assert index == 4096 and levels == [51, 100, 50, 100, 0]*27
    assert s["work"]["candidate_pair_dots"] == 135**2
    # At level 52 the first candidate would cause a logit of 130 on the second.
    # At exactly 128 a guard can conservatively decline the endpoint.
    boundary = x.copy()
    boundary[1, 4] = 200
    assert run(lib, w, boundary, v)[0][0] == 63
    failures = []

    def refused(weights, features, panel, reason):
        try:
            run(lib, weights, features, panel)
        except ArithmeticError as err:
            assert reason in str(err)
            failures.append(str(err))
        else:
            raise AssertionError("unsupported case passed")

    refused(w[:-1], x, v, "maximum norm")
    refused(w, x, v[[0, 1, 2, 1]], "dependent validation")
    refused(w, v, v, "residual norm")
    x[0, 0] = 2048
    refused(w, x, v, "zero level")
    w[-1, 0] = .125
    refused(w, x, v, "projection norm")
    return dict(chunk_shape=[len(levels), len(w)], first_levels=levels[:5], refused=failures)


if __name__ == "__main__":
    kernel = dense.load_kernel(Path(sys.argv[1]))
    print(json.dumps(dict(rational=rational(kernel), controls=controls(kernel)), indent=2))
