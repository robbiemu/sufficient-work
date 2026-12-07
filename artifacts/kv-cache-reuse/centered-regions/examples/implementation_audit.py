"""Check the reader's emitted binary64 vectors against an exact mass-box oracle."""
import argparse
import hashlib
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from random import Random
import sys
from types import SimpleNamespace

import numpy as np
from witness_check import dot, exceeds, minus, plus, times


def frac(v):
    return F.from_float(float(v))


def run_code(lo, hi, tail_lo, tail_hi, mask, values, tail, scalar=False):
    norm = ci.norm_bounds(values)
    return candidate.certify(lo, hi, tail_lo, tail_hi, mask, values[mask], tail,
                             norm, ci.norm_bounds(tail), use_coordinates=not scalar)


def assert_every_corner(report, lo, hi, tail_lo, tail_hi, mask, values, tail, caps):
    """For each head, optimize over all mass vertices and unseen vector directions."""
    heads, width = report.output.shape
    assert report.bound.shape == (heads,)
    assert report.opened_radius.shape == (heads, int(mask.sum()))
    assert report.unpaid_radius.shape == (heads, len(mask)-int(mask.sum()))
    assert heads == len(lo)
    assert np.isfinite(report.bound).all()
    count = 0
    vals = [tuple(map(frac, v)) for v in np.concatenate((tail, values))]
    known = np.r_[np.ones(len(tail), dtype=bool), mask]
    for h in range(heads):
        x = tuple(map(frac, report.output[h]))
        bound = frac(report.bound[h])
        intervals = zip(np.r_[tail_lo[h], lo[h]], np.r_[tail_hi[h], hi[h]])
        options = [tuple(sorted({frac(l), frac(u)})) for l, u in intervals]
        norm2 = [dot(v, v) for v in vals]
        for i, loaded in enumerate(known):
            if not loaded:
                assert caps[i-len(tail)]**2 == norm2[i]
        for masses in product(*options):
            z = sum(masses)
            q = sum(m * sq for m, sq in zip(masses, norm2))
            residual = times(-z, x)
            unseen_r = F(0)
            for i, loaded in enumerate(known):
                if loaded:
                    residual = plus(residual, times(masses[i], vals[i]))
                else:
                    unseen_r += masses[i]*caps[i-len(tail)]
            assert not exceeds(dot(residual, residual), unseen_r, z*q, bound), (h, masses)
            count += 1
    return count


def exact_sharp():
    weights = 2.**np.arange(-2, 4)
    lo = weights[:, None]*np.array([1-3/32, 1-4/32, 1/32])
    hi = weights[:, None]*np.array([1+3/32, 1+4/32, 1/32])
    tail_lo = tail_hi = weights[:, None]
    values = np.zeros((3, 128))
    values[:, :3] = [[1., 0., 1.], [0., 1., 1.], [-.75, -1., 0.]]
    tail = np.zeros((1, 128))
    tail[0, :3] = [-1., -1., 33/32]
    mask = np.array([True, True, False])
    coord = run_code(lo, hi, tail_lo, tail_hi, mask, values, tail)
    scalar = run_code(lo, hi, tail_lo, tail_hi, mask, values, tail, True)
    expected = np.zeros_like(coord.output)
    expected[:, 2] = 1.
    assert np.array_equal(coord.output, expected)
    assert np.all(coord.bound < .05) and np.all(scalar.bound > .05)
    true_sq, scalar_sq = F(25, 12303), F(121, 34175)
    for bounds, exact in ((coord.bound, true_sq), (scalar.bound, scalar_sq)):
        assert all(exact <= frac(b)**2 < exact + F(1, 10**12) for b in bounds)
    corners = assert_every_corner(coord, lo, hi, tail_lo, tail_hi, mask, values, tail, [None, None, F(5, 4)])
    return {"tested_heads": len(weights), "corner_checks": corners, "width": 128,
            "coordinate_upper": coord.bound.tolist(), "per_row_triangle_upper": scalar.bound.tolist()}


def lower_endpoint_hidden():
    values = np.array([[2.], [.25]])
    mask = np.array([False, False])
    lo, hi = np.array([[1., 1.]]), np.array([[3., 4.]])
    tail_lo = np.ones((1, 1))
    tail = np.array([[8.]])
    rep = run_code(lo, hi, tail_lo, tail_lo, mask, values, tail)
    assert rep.output.item() == 1.
    assert np.all(rep.unpaid_radius >= [6, 13/4])
    assert rep.unpaid_radius.sum() < 37/4 + 1.e-11
    corners = assert_every_corner(rep, lo, hi, tail_lo, tail_lo, mask, values, tail, [F(2), F(1, 4)])
    return {"corner_checks": corners, "computed_upper_per_hidden_class": rep.unpaid_radius[0].tolist(),
            "attained_numerator": "37/4"}


def randomized():
    rng = Random(297811)
    heads = 6
    patterns = [(1, 0, 0, 0), (.75, 1, 0, 0), (0, 0, -.375, .5), (0, -1.5, 0, 0)]
    caps = (F(1), F(5, 4), F(5, 8), F(3, 2))
    fixtures, corners, nontrivial_ratios = 24, 0, 0
    for i in range(fixtures):
        count = rng.randrange(1, 5)
        n_tail = rng.randrange(1, 3)
        ids = [rng.randrange(len(patterns)) for _ in range(count)]
        cap = [caps[j] for j in ids]
        values = np.array([patterns[j] for j in ids], dtype=float)
        tail = np.array([patterns[rng.randrange(len(patterns))] for _ in range(n_tail)], dtype=float)
        mask = np.array([rng.randrange(2) != 0 for _ in range(count)])
        if i % 8 == 0:
            mask[:] = False
        if i % 8 == 1:
            mask[:] = True
        lo = np.array([[rng.randrange(10)/8 for _ in ids] for _ in range(heads)])
        hi = lo + np.array([[rng.randrange(8)/8 for _ in ids] for _ in range(heads)])
        tlo = np.array([[rng.randrange(1, 9)/8 for _ in range(n_tail)] for _ in range(heads)])
        thi = tlo + np.array([[rng.randrange(5)/8 for _ in range(n_tail)] for _ in range(heads)])
        if i % 4 == 0:
            hi = lo.copy()
        if i % 2 == 0:
            thi = tlo.copy()
        report = run_code(lo, hi, tlo, thi, mask, values, tail)
        corners += assert_every_corner(report, lo, hi, tlo, thi, mask, values, tail, cap)
        nontrivial_ratios += np.count_nonzero(report.coordinate_radius < .99*report.scalar_radius)
    return {"seed": 297811, "cases": fixtures, "heads": heads*fixtures, "corner_checks": corners,
            "heads_with_geometric_gain_above_one_percent": int(nontrivial_ratios)}


def guarded():
    minpos, maxpos = np.nextafter(0., 1.), np.finfo(float).max
    tiny = np.arange(1., 11.) * minpos
    assert np.array_equal(candidate.midpoint(tiny, tiny), tiny)
    assert np.all(candidate.midpoint(tiny, tiny+minpos) >= tiny)
    assert np.all(candidate.midpoint(tiny, tiny+minpos) <= tiny+minpos)
    t = np.ones((1, 1))
    one, none = np.array([True]), np.array([False])
    known = np.array([[1.]])
    zeros = np.zeros_like(t)
    checks = {}
    with np.errstate(all="ignore"):
        for tag, lo, hi, tl, th, values, tail in (
            ("nonfinite_mass", t, np.full_like(t, np.inf), t, t, known, known),
            ("zero_denominator", zeros, zeros, zeros, zeros, known, known),
            ("numerator_overflow", t, t, np.array([[2.**1000]]), np.array([[2.**1000]]), known, np.array([[2.**100]])),
            ("denominator_overflow", t*maxpos, t*maxpos, t*maxpos, t*maxpos, known, known),
        ):
            try:
                run_code(lo, hi, tl, th, one, values, tail)
            except ArithmeticError as e:
                checks[tag] = str(e)
            else:
                raise AssertionError(tag)
        zero = run_code(t, t, t, t, none, zeros, zeros)
        assert zero.scale[0] == 0 and np.isposinf(zero.bound[0])
    return dict(checks, **{"zero_energy_refused": True, "subnormal_midpoint_points": len(tiny)})


def injected_overflow():
    """Reach the reader's cold retry using a valid finite, deliberately loose box."""
    import packed
    import sparse_values
    native = np.zeros((1, 128), dtype="<u2")
    words = native.copy()
    words[0, 0] = 0x3f80
    ids = np.array([0], dtype="<u2")
    idp = packed.Packed(ids[:, None])
    kp, vp = packed.Packed(native), packed.Packed(words)
    q = np.zeros((6, 128))
    tail = np.zeros((2, 128))
    tail[:, 0] = [1, -1]
    norms = ci.norm_bounds(replay.decode(words))
    original = reader.exact_classes
    reader.exact_classes = lambda *args: (np.zeros((6, 1)), np.full((6, 1), np.finfo(float).max))
    reader.rg, reader.cert, reader.sparse = replay, candidate, sparse_values
    options = SimpleNamespace(initial_allowance=.08, batch=1, key_weight=1, scalar=False)
    try:
        with np.errstate(all="ignore"):
            out, receipt = reader.group_read(q, np.zeros_like(tail), tail, ids, vp, kp, idp, words, norms, None, "full", options)
    except (ValueError, ArithmeticError) as exc:
        return {"status": "uncaught", "type": type(exc).__name__, "message": str(exc)}
    finally:
        reader.exact_classes = original
    assert np.isfinite(receipt["bound"]).all() and max(receipt["bound"]) < .05
    assert np.all(np.abs(out[:, 0] - 1/3) < 1.e-11) and not np.any(out[:, 1:])
    return {"status": "certified", "fallback": receipt["fallback"],
            "fallback_bytes": receipt["components"]["fallback"], "max_bound": max(receipt["bound"])}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("implementation", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.implementation.resolve()))
    import replay_joint as reader
    replay = reader.configure(args.repo.resolve())
    ci = replay.ci
    import certificate as candidate
    result = {
        "sources_sha256": {path.name: sha(path) for path in
                           (Path(reader.__file__), Path(candidate.__file__), Path(ci.__file__),
                            Path(replay.__file__), Path(replay.rounded_residual.__code__.co_filename))},
        "numpy": np.__version__, "python": sys.version.split()[0],
        "coordinate": exact_sharp(), "unseen_lower_corner": lower_endpoint_hidden(),
        "exact_mass_box_oracle": randomized(), "guard": guarded(),
        "finite_box_overflow_reader": injected_overflow(),
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
