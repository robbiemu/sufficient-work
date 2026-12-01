#!/usr/bin/env python3
"""Generate shared deterministic inputs for exact and signed-screen comparators."""
import argparse
import json
from pathlib import Path

import numpy as np


def paired(n, m, rng, interior, damping):
    # Singular values before normalization lie in [.8,1.2]. Random left axes
    # keep the dense input in general sample coordinates. Input preparation is
    # common to every method and outside calibration timings.
    rot = np.linalg.qr(rng.normal(size=(n, n)))[0]
    perturb = rng.choice([-1., 1.], (n, n))
    directions = rot @ (np.eye(n) + (.2 / n) * perturb)
    directions /= np.linalg.norm(directions, axis=0)
    signs = np.ones(n) if interior else rng.choice([-1., 1.], n)
    x = np.zeros((n, 2*n + 1))
    x[:, :-1:2] = 2 * directions
    x[:, 1:-1:2] = directions * signs
    raw_lam = damping * 5*n / (2*n + 1)
    # A dyadic choice makes exact cancellation of the pair residuals reproducible.
    delta = 2.**-int(np.ceil(np.log2(16*(n + raw_lam)))) if interior else 0.
    orientation = rng.choice([-1., 1.], (m, n))
    first_base = rng.integers(-1, 2, (m, n))
    second_base = rng.integers(-1, 2, (m, n))
    weights = np.empty((m, 2*n + 1))
    weights[:, :-1:2] = first_base + orientation * ((.5 + delta) / 2)
    weights[:, 1:-1:2] = second_base + orientation * (.5 - delta)
    weights[:, -1] = 3
    expected = np.empty_like(weights, dtype=np.int8)
    expected[:, :-1:2] = first_base
    expected[:, 1:-1:2] = second_base + orientation * (signs > 0)
    expected[:, -1] = 3
    return x, weights, expected, delta


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--regime", choices=("paired","paired-interior","near-low","isotropic"), required=True)
    p.add_argument("--rows", type=int, default=256)
    p.add_argument("--width", type=int, default=512, help="near-low and isotropic only")
    p.add_argument("--outputs", type=int, default=16)
    p.add_argument("--seed", type=int, default=4257)
    p.add_argument("--damping", type=float, default=.02)
    args = p.parse_args()
    if min(args.rows,args.width,args.outputs) < 1 or args.damping <= 0:
        p.error("invalid dimension or damping")
    rng = np.random.default_rng(args.seed)
    fields = {}
    if args.regime.startswith("paired"):
        x,w,expected,delta = paired(args.rows,args.outputs,rng,args.regime == "paired-interior",args.damping)
        fields.update(expected_codes=expected, delta=delta)
        width = x.shape[1]
    else:
        width = args.width
        w = rng.normal(size=(args.outputs, width))
        if args.regime == "near-low":
            rank = min(4,args.rows,width)
            x = rng.normal(size=(args.rows,rank)) @ rng.normal(size=(rank,width))
            x += .00001 * rng.normal(size=x.shape)
        else:
            x = rng.normal(size=(args.rows,width))
    meta = dict(regime=args.regime,seed=args.seed,rows=args.rows,width=width,outputs=args.outputs,
                damping_fraction=args.damping)
    np.savez(args.output, activations=x, weight=w, manifest=json.dumps(meta), **fields)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
