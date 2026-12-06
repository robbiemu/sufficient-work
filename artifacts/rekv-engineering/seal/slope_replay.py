"""Compare the complete slope seals with reciprocal queries and one frozen repair wave."""

import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from native import NativeSealer
from replay import HERE, MANIFEST, audit, cases, finite, oracle, replace_seals

sys.path.insert(0, str(HERE.parent / "bounds"))
from slope_scaled import add_slope_fields, scaled_metadata


F = oracle.F


def coefficients(g, qf, rf, projected, b, e):
    """Mirror the slope and wider logit guard with CPU reductions."""
    kn, _, vr, vo, rk, sk, rv, sv, rc, sc, rw, sw = g
    qf, rf, projected = qf[:, None, None], rf[:, :, None], projected[:, :, None]
    key_row = np.minimum(qf*rk, projected*rw)
    key_op = np.minimum(qf*sk, projected*sw)
    score = F(2.**-20)*qf*kn
    d = oracle.RF*(key_row + rf*rc + score + F(2.**-80))
    D = oracle.RF*(key_op + rf*sc + F(32**.5)*score + F(2.**-80))
    dh = np.minimum(d, F(2.))
    quadratic = np.where(dh <= 1., F(.25), F(oracle.common.upper32(1./3.)))
    f = 1. + dh*(.5 + quadratic*dh)
    H = dh*f
    b, e = [x.reshape(6, -1, 4, 32) for x in (b, e)]
    mass, moment, peak = b.sum(3), oracle.norm(b, 2.**-119), b.max(3)
    E = (1. + H)*(F(1. + 2.**-13)*abs(b - e).sum(3) + F(2.**-13)*mass + F(2.**-65))
    B = np.minimum(mass*H, f*D*moment)
    value = np.minimum(mass*rv, moment*sv)
    key = np.minimum(B*vr, np.minimum(vo*H*moment, vo*f*D*peak))

    def fold(x):
        return np.where(d > 2., np.inf, (x + F(2.**-55))*oracle.L).sum(2)

    return fold(value + key + E*vr), fold(B + E)


def packed(a):
    q = a.q64.astype(F)
    km, ks, vm, vs = [oracle.common.widen(w).astype(F)[None, :, :] for w in (a.km, a.ks, a.vm, a.vs)]
    slope = q[:, None, :]*ks
    step = np.maximum(abs(slope).max(2, keepdims=True)*F(1./oracle.W), F(2.**-80))
    codes = np.rint(np.clip(slope*(F(1.)/step), -oracle.W, oracle.W)).astype(np.int32)
    residual = oracle.fma(-step, codes.astype(F), slope)
    projected_q = q[:, None, :]*np.maximum(ks, F(2.**-34))
    qf, rf, projected = [oracle.RF*oracle.norm(x)*oracle.S for x in (q, residual, projected_q)]
    query_mid = oracle.tree(q[:, None, :]*km)
    high = oracle.intdot(codes, a.key_high.transpose(0, 2, 1))
    low = oracle.intdot(codes, (a.shared & 3).transpose(0, 2, 1))
    scores = oracle.fma(step, (4*high + low).astype(F), query_mid[:, :, None])*oracle.S
    pivot = scores.max(2)
    unrounded = oracle.zoom(scores, pivot[:, :, None])*F(oracle.W)
    weights = np.rint(np.clip(unrounded, 0., oracle.W))
    mass = weights.sum(2)
    dot = oracle.intdot(weights.astype(np.int32), a.shared//4)
    num = oracle.fma(dot.astype(F), vs, mass[:, :, None]*vm)
    g = a.metadata[:, :a.pages].reshape(12, -1, 4)
    aa, bb = coefficients(g, qf, rf, projected, weights, unrounded)
    return oracle.Partials(pivot, mass, num, oracle.L*oracle.norm(num), aa, bb)


def restore_path(a, budget):
    raw = copy(a)
    raw.metadata = a.metadata[:10]
    partials = packed(a)
    for tile in range(a.sealed_tiles, a.tiles):
        suffix = oracle.raw(raw, tile)
        partials = oracle.Partials(*(np.concatenate((x, y[:, None]), 1) for x, y in zip(partials, suffix)))
    state = oracle.summary(a, partials)
    initial = state[1].copy()
    selected = []
    if budget and np.any(initial > oracle.PASS):
        priority = oracle.priority(a, partials, state, "frozen", None)
        selected = np.lexsort((np.arange(len(priority)), -priority))[:budget].tolist()
        for tile in selected:
            for destination, source in zip(partials, oracle.raw(raw, tile)):
                destination[:, tile] = source
        state = oracle.summary(a, partials)
    return initial, selected, state[1], state[0]


def run(case, native, budget):
    reference = add_slope_fields(oracle.Capture(case.source, 10, case.operands()))
    k, v = [x[:reference.end].reshape(-1, 128, 128) for x in (case.k, case.v)]
    candidate = replace_seals(reference, native(k, v))
    arms = {"reference_slope": reference, "native_slope": candidate}
    outcomes = {name: restore_path(capture, budget) for name, capture in arms.items()}
    errors = audit(reference)({name: path[3] for name, path in outcomes.items()})
    result = {}
    for name, (initial, selected, pressure, output) in outcomes.items():
        accepted = (0. <= pressure) & (pressure <= oracle.PASS)
        if np.any(errors[name][accepted] > pressure[accepted]):
            raise ArithmeticError(f"{case.provenance()}: {name} failed the directed dense audit")
        words = oracle.common.bf16_words(output).astype("<u2")
        result[name] = {"initial_pressure": finite(initial), "final_pressure": finite(pressure),
                        "selected_tiles": selected, "directed_error": errors[name].tolist(),
                        "output_sha256_le_u16": sha256(words.tobytes()).hexdigest()}
    fields = scaled_metadata(candidate)[0][:2].reshape(2, -1)
    ratios = [candidate.metadata[i + 10, :candidate.pages][field > 0] / field[field > 0]
              for i, field in enumerate(fields)]
    return {**case.provenance(), "arms": result,
            "native_to_fp64_geometry_ratio": [[float(x.min()), float(x.max())] if x.size else [] for x in ratios]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--native", required=True, type=Path)
    parser.add_argument("--budget", type=int, default=8)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    if not 0 <= args.budget <= 32 or (args.limit is not None and args.limit < 1):
        parser.error("invalid restoration budget or case limit")
    native = NativeSealer(args.native, slope=True)
    print(json.dumps({"run": {"manifest": MANIFEST, "budget": args.budget, "offsets": [0, 36],
                              "reciprocal": True, "schedule": "parallel"}}), flush=True)
    for i, case in enumerate(cases(args.capture, MANIFEST), start=1):
        print(json.dumps(run(case, native, args.budget), allow_nan=False), flush=True)
        if i == args.limit:
            break


if __name__ == "__main__":
    main()
