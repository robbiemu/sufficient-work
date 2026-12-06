"""Replay a per-channel scaled key residual certificate on development states."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1]
for path in (
    HERE.parent / "panel", ARTIFACTS / "rekv-solve/spark/integer",
    ARTIFACTS / "rekv-solve/spark", ARTIFACTS.parent / "scripts",
):
    sys.path.insert(0, str(path))

from cases import cases
import integer_oracle as core
from panel_oracle import audit


def scaled_metadata(capture):
    mid, step = [core.common.widen(w) for w in (capture.km, capture.ks)]
    code = capture.radix * capture.key_high.astype(np.int16) + (capture.shared & (capture.radix - 1))
    proxy = mid[:, None, :] + step[:, None, :] * code
    scale = np.maximum(step, 2.**-34)
    keys = capture.k64[:capture.end].reshape(-1, 128, 128)
    residual = (keys - proxy) / scale[:, None, :]
    pages = residual.reshape(-1, 32, 128)
    row, operator = core.geom(pages)
    entry_peak = np.max(np.abs(pages), axis=(1, 2))
    row, operator, entry_peak = core.common.upper32(
        np.stack([row, operator, entry_peak]) * (1. + 2.**-46))
    fields = np.stack([row, np.minimum(operator, 8. * row), entry_peak]).reshape(3, -1, 4)
    return fields, scale


def add_slope_fields(capture):
    fields, _ = scaled_metadata(capture)
    rows = np.pad(fields[:2].reshape(2, capture.pages), ((0, 0), (0, capture.total_pages - capture.pages)))
    capture.metadata = np.concatenate((capture.metadata, rows), axis=0)
    return capture


def projected_radii(capture, scale):
    projected = capture.q64.astype(np.float32)[:, None, :] * scale.astype(np.float32)
    l2_radius = core.RF * core.norm(projected) * core.S
    l1_radius = core.RF * np.sum(np.abs(projected), axis=2) * core.S
    return l2_radius, l1_radius


def wide_coefficients(g, qf, rf, b, e):
    """Use the same page inequalities on the range 0 <= d <= 2."""
    kn, _, vr, vo, rk, sk, rv, sv, rc, sc = g
    qf, rf = qf[:, None, None], rf[:, :, None]
    sr = core.F(2.**-20) * qf * kn
    d = core.RF * (qf * rk + rf * rc + sr + core.F(2.**-80))
    D = core.RF * (qf * sk + rf * sc + core.F(32**.5) * sr + core.F(2.**-80))
    h = np.minimum(d, 2.)
    c = np.where(h <= 1., core.F(.25), core.F(core.common.upper32(1. / 3.)))
    f = 1. + h * (.5 + c * h)
    factor = h * f
    b, e = [value.reshape(6, -1, 4, 32) for value in (b, e)]
    mass, moment, peak = b.sum(3), core.norm(b, 2.**-119), b.max(3)
    E = (1. + factor) * (core.F(1. + 2.**-13) * abs(b - e).sum(3)
                         + core.F(2.**-13) * mass + core.F(2.**-65))
    B = np.minimum(mass * factor, moment * f * D)
    A_value = np.minimum(mass * rv, moment * sv)
    A_key = np.minimum(np.minimum(B * vr, vo * factor * moment), vo * f * peak * D)

    def fold(value):
        return np.where(d > 2., np.inf, core.L * (value + core.F(2.**-55))).sum(2)

    return fold(A_value + A_key + E * vr), fold(B + E)


def scaled_partials(capture, *, wide=False, entry_box=False):
    fields, scale = scaled_metadata(capture)
    l2_radius, l1_radius = projected_radii(capture, scale)
    original_guard = core.guard

    def guard(g, qf, rf, b, e, raw):
        if raw:
            return original_guard(g, qf, rf, b, e, raw)
        # Pass upper endpoints for equivalent head-specific geometry to the
        # original scalar recipe. A device implementation can take the min
        # of the two products directly.
        product = fields[:2, None].astype(np.float64) * l2_radius[None, :, :, None]
        if entry_box:
            infinity_bound = fields[2, None].astype(np.float64) * l1_radius[:, :, None]
            product[0] = np.minimum(product[0], infinity_bound)
            product[1] = np.minimum(product[1], core.up(core.up(32.**.5) * infinity_bound))
        equivalent = core.common.upper32(core.up(product / qf[None, :, None, None]))
        replaced = list(g)
        replaced[4] = np.minimum(g[4], equivalent[0])
        replaced[5] = np.minimum(np.minimum(g[5], equivalent[1]), 8. * replaced[4])
        if wide:
            return wide_coefficients(replaced, qf, rf, b, e)
        return original_guard(replaced, qf, rf, b, e, raw)

    try:
        core.guard = guard
        return core.initial(capture)
    finally:
        core.guard = original_guard


def replay(capture, partials, forecast, budget, checker):
    summary = core.summary(capture, partials)
    initial = summary[1].copy()
    priorities = core.priority(capture, partials, summary, "frozen", forecast)
    order = np.lexsort((np.arange(len(priorities)), -priorities))
    taken = []
    for tile in order[:budget]:
        if np.all(summary[1] <= core.PASS):
            break
        for array, restored in zip(partials, core.raw(capture, int(tile))):
            array[:, tile] = restored
        summary = core.summary(capture, partials)
        taken.append(int(tile))
    error = checker({"out": summary[0]})["out"]
    accepted = summary[1] <= core.PASS
    if not np.all(error[accepted] <= summary[1][accepted]):
        raise ArithmeticError("accepted head failed the independent interval audit")

    def finite(values):
        return [float(x) if np.isfinite(x) else None for x in values]

    return {"initial": finite(initial), "final": finite(summary[1]),
            "accepted_heads": int(accepted.sum()), "tiles": taken, "directed_error": error.tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--budget", type=int, default=4)
    parser.add_argument("--layer", type=int)
    parser.add_argument("--group", type=int, choices=(0, 1))
    args = parser.parse_args()
    print(json.dumps({"manifest": args.manifest, "budget": args.budget}), flush=True)
    for case in cases(args.capture, args.manifest):
        if ((args.layer is not None and args.layer != case.layer)
                or (args.group is not None and args.group != case.group)):
            continue
        capture = core.Capture(case.source, 10, case.operands())
        checker = audit(capture)
        results = {}
        arms = {"ordinary": core.initial, "slope_scaled": scaled_partials,
                "scaled_wide": lambda capture: scaled_partials(capture, wide=True),
                "scaled_box_wide": lambda capture: scaled_partials(capture, wide=True, entry_box=True)}
        for name, initial in arms.items():
            partials, forecast = initial(capture)
            results[name] = replay(capture, partials, forecast, args.budget, checker)
        print(json.dumps({**case.provenance(), **results}, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
