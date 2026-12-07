"""Exact rational checks of emitted-output certificates and paid fallback."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import argparse
import math
import random
import sys
import warnings

import numpy as np


def rational(value):
    return Fraction.from_float(float(value))


def check_case(cert, boxes, values, known, tail_size=1, strict=False):
    """Enumerate mass box vertices and derive exact error using the emitted x."""
    boxes = np.asarray(boxes, dtype="f8")
    values = np.asarray(values, dtype="f8")
    mask = np.asarray(known, dtype=bool)
    tail = values[:tail_size]
    prefix = values[tail_size:]
    lo, hi = boxes.T[:, None, tail_size:]
    tail_lo, tail_hi = boxes.T[:, None, :tail_size]
    norm = cert.base.ci.norm_bounds(prefix)
    tail_norm = cert.base.ci.norm_bounds(tail)
    out = cert.certify(lo, hi, tail_lo, tail_hi, mask, prefix[mask], tail, norm, tail_norm)
    x = tuple(map(rational, out.output[0]))
    vectors = [tuple(map(rational, row)) for row in values]
    norms_l = np.r_[tail_norm[0], norm[0]]
    norms_h = np.r_[tail_norm[1], norm[1]]
    energies = tuple(sum(v * v for v in vec) for vec in vectors)
    for lower, upper, energy in zip(norms_l, norms_h, energies):
        assert rational(lower) ** 2 <= energy <= rational(upper) ** 2
    count = 0
    maximum = Fraction()
    for weights in product(*[tuple(map(rational, box)) for box in boxes]):
        z = sum(weights)
        energy = sum(m * e for m, e in zip(weights, energies))
        if z == 0 or energy == 0:
            assert not math.isfinite(out.bound[0])
            continue
        residual2 = sum(
            sum(m * (val - component) for m, val in zip(weights, coordinate)) ** 2
            for component, coordinate in zip(x, zip(*vectors))
        )
        maximum = max(maximum, residual2 / (z * energy))
        assert rational(out.scale[0]) ** 2 <= z * energy
        if math.isfinite(out.bound[0]):
            assert residual2 <= rational(out.bound[0]) ** 2 * z * energy
        elif strict:
            raise AssertionError("nonfinite bound in ordinary range")
        count += 1
    return maximum, count, out


def verify_fallback(joint, cert):
    import mixed
    import packed

    rg = joint.rg
    words = np.full((2, 128), 0x3f80, dtype="<u2")
    ids = np.zeros(128, dtype="<u2")
    ids[-1] = 1
    native_words = rg.physical.rotate(words[ids, None, :], np.arange(128))[:, 0]
    q = np.zeros((6, 128))
    tail_key = np.zeros((1, 128))
    tail_value = np.ones_like(tail_key)
    vp, kp, ip = packed.Packed(words), packed.Packed(words), packed.Packed(ids[:, None])
    norms = rg.ci.norm_bounds(rg.decode(words))
    layout = mixed.Mixed(rg.Layout("prototype", ids, native_words, words, 128),
                         native_words, words, vp, True, 0, 128, [1])
    args = SimpleNamespace(initial_allowance=.08, scalar=False, batch=24, key_weight=.8, adapt_batch=True)
    attempts = 0
    for bad in ((-1, 2), (2, 1), (1, np.inf), (np.nan, 1), (0, 0)):
        lo, hi = (np.full((6, 1), v, dtype="f8") for v in bad)
        tail0 = np.zeros((6, 1)) if bad == (0, 0) else np.ones((6, 1))
        expected = (ArithmeticError, ValueError)
        try:
            cert.certify(lo, hi, tail0, tail0, np.ones(1, dtype=bool), rg.decode(words[:1]),
                         tail_value, tuple(v[:1] for v in norms), rg.ci.norm_bounds(tail_value))
        except expected:
            continue
        raise AssertionError(f"invalid input reached certificate {bad}")
    for mode in ("full", "joint"):
        original = cert.certify

        def force_failure(*args, **kwargs):
            result = original(*args, **kwargs)
            result.bound[:] = np.inf
            return result

        cert.certify = force_failure
        try:
            output, report = joint.group_read(q, tail_key, tail_value, ids, vp, kp, ip,
                                               words, norms, layout, mode, args)
        finally:
            cert.certify = original
        assert report["fallback"] and report["components"]["fallback"] > 0
        assert report["closed_regions"] == 0
        assert np.max(np.abs(output - 1)) < 2e-13
        assert np.max(report["bound"]) < .05
        if mode == "full":
            fees = report["components"]
            expected = fees["header"] + fees["keys"] + fees["ids"] + fees["exact_tail"] + fees["value_norms"] + vp.bill()
        else:
            expected = sum(layout.price(rg.Refinement(layout, layout.ksource, norms[0], 0), len(ids) + 1).values()) + 2 * 128 + 256
        assert report["components"]["fallback"] == expected
        attempts += 1
    return attempts


def main(args):
    sys.path.insert(0, str(args.source))
    import replay_joint as joint
    joint.rg = joint.configure(args.repo)
    import certificate as cert
    import sparse_values
    joint.cert, joint.sparse = cert, sparse_values

    fixtures = [
        ("unpaid lower wins", [(4, 4), (1, 6)], [(5,), (1,)], [False]),
        ("unpaid upper wins", [(4, 4), (1, 6)], [(.5,), (1,)], [False]),
        ("unpaid zero value", [(4, 4), (0, 6)], [(5,), (0,)], [False]),
        ("tight boxes, division rounding", [(7, 7), (6, 6)], [(3, 7), (-8, 1)], [True]),
        ("coordinate improves scalar", [(1, 3)] * 4, [(16, 0), (-16, 0), (0, 32), (0, -32)], [True] * 3),
        ("dot cancellation", [(1, 1)] * 3, [(2.**80,), (1.,), (-2.**80,)], [True, True]),
        ("near BF16 norm extremes", [(1, 1), (.5, 1.5), (1, 2)],
         [(2.**127, -2.**-133), (-2.**127, 2.**127), (2.**-133, 2.**-133)], [True, False]),
        ("subnormal anchored mass", [(1, 1), (0, 2.**-1074)], [(1, 2), (0, 2.**-133)], [False]),
        ("unusable lower RMS", [(2.**-900, 2.**-880), (2.**-900, 2.**-880)],
         [(2.**-133,), (2.**-133,)], [True]),
    ]
    vertices = 0
    for name, boxes, values, mask in fixtures:
        max2, n, out = check_case(cert, boxes, values, mask, strict=name != "unusable lower RMS")
        vertices += n
        if name == "coordinate improves scalar":
            assert out.coordinate_radius[0] < out.scalar_radius[0]
        if name == "unusable lower RMS":
            assert out.scale[0] == 0 and not math.isfinite(out.bound[0])
        if name in ("unpaid lower wins", "unpaid upper wins", "unpaid zero value"):
            expected = {
                "unpaid lower wins": 11.,
                "unpaid upper wins": 6.,
                "unpaid zero value": 12.,
            }[name]
            assert expected <= float(out.unpaid_radius[0, 0]) <= expected * (1 + 1e-12)
        print(name, "worst exact relative error", math.sqrt(float(max2)), "bound", out.bound[0])

    rng = random.Random(90173)
    for _ in range(500):
        values = [tuple(rng.randrange(-16, 17) * 2.**rng.randrange(-10, 11) for _ in range(4))
                  for _ in range(6)]
        values[0] = (1., 0., -1., 0.)
        boxes = [(rng.randrange(2, 16) * .125, 2.)]
        for i in range(5):
            lo = rng.randrange(0, 41) * 2.**rng.randrange(-20, 7)
            hi = lo + rng.randrange(0, 41) * 2.**rng.randrange(-20, 7)
            boxes.append((lo, hi))
        mask = [bool(rng.randrange(2)) for _ in range(4)]
        _, n, _ = check_case(cert, boxes, values, mask, tail_size=2, strict=True)
        vertices += n
    print("rational mass vertices", vertices)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        print("forced, charged exact retries", verify_fallback(joint, cert))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("repo", "source"):
        parser.add_argument(field, type=lambda p: Path(p).resolve())
    main(parser.parse_args())
