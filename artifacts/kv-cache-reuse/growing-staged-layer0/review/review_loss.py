"""Audit selected emitted vectors with an independent unnormalized softmax and value RMS."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


def stable_target(q, k, v):
    # Input coordinates are BF16 embedded in binary64. The plain einsum uses
    # a different contraction from the trial's two matrix products.
    score = np.einsum("hd,nd->hn", q, k, dtype="f8", optimize=False) / math.sqrt(q.shape[1])
    weights = np.exp(score-score.max(axis=1)[:, None])
    total = np.asarray([math.fsum(row) for row in weights])
    numerator = np.einsum("hn,nd->hd", weights, v, dtype="f8", optimize=False)
    square = np.einsum("nd,nd->n", v, v, dtype="f8", optimize=False)
    energy = np.asarray([math.fsum(row * square) for row in weights])
    return numerator/total[:, None], np.sqrt(energy/total)


def run(args):
    sys.path.insert(0, str(args.packet))
    path = args.packet / "trial_pressure.py"
    if not path.exists():
        path = args.packet / "trial.py"
    spec = importlib.util.spec_from_file_location("pressure_replay_for_loss_check", path)
    trial = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(trial)
    original = trial.evaluate
    reevaluated = {}
    reference = {}

    def independently(q, k, v, estimate, detail, rg):
        original(q, k, v, estimate, detail, rg)
        key = (k.shape[0], q.tobytes())
        if key not in reference:
            reference[key] = stable_target(q, k, v)
        true_x, rms = reference[key]
        relative = np.sqrt(np.einsum("hd,hd->h", estimate-true_x, estimate-true_x)) / rms
        actual = np.asarray(detail["observed"])
        bound = np.asarray(detail["bound"])
        assert np.max(np.abs(relative-actual)) < 2e-12
        assert np.all(relative <= bound + 2e-12) and np.all(bound <= .05)
        reevaluated.setdefault(detail["output_sha256"], dict(
            visible=k.shape[0], observed_max=float(relative.max()),
            delta_from_trial_max=float(np.max(np.abs(relative-actual))),
            minimum_gate_margin=float(np.min(bound-relative))))

    trial.evaluate = independently
    for name, case, offsets in (
            ("pg", "holdout:pg19-test-26493-16384", [0,65,66,184,266,384]),
            ("ruler", "holdout:ruler-niah_multikey_1-seed-41-16384", [2,66,194,384]),
            ("archive", "archive:ruler-niah_multikey_1-seed-40-24576", [14])):
        for pressure in (.005, .02):
            opt = argparse.Namespace(repo=args.repo, inputs=args.inputs, archives=args.archives,
                output=args.output / f"partial-{name}-{pressure}.json", case=case, slots=16384,
                offsets=offsets, query_file=(args.packet/"queries"/f"{case.replace(':','-')}-q.npz"
                                             if name != "archive" else None),
                force_retry=14 if name == "archive" else None,
                fixed_prefix=False, rebuild=False, pressure=pressure)
            trial.run(opt)
    report = dict(distinct_outputs=len(reevaluated), target_groups=len(reference),
                  max_observed=max(r["observed_max"] for r in reevaluated.values()),
                  max_discrepancy=max(r["delta_from_trial_max"] for r in reevaluated.values()),
                  smallest_margin=min(r["minimum_gate_margin"] for r in reevaluated.values()))
    (args.output / "loss.json").write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "packet", "inputs", "archives", "output"):
        cli.add_argument(name, type=Path)
    run(cli.parse_args())
