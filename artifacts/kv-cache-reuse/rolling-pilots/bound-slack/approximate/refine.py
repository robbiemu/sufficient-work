#!/usr/bin/env python3
"""Refine two fixed-mask slack sweeps with actual adaptive FP32 issuance."""

import argparse
from contextlib import redirect_stdout
import importlib.util
from io import StringIO
import json
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("repo", "archive", "scratch", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--offset", type=int, choices=(0,383), required=True)
    args = parser.parse_args()
    assert not args.scratch.exists() and not args.output.exists()
    src = Path(__file__).with_name("approximate_slack.py")
    spec = importlib.util.spec_from_file_location("subject", src)
    subject = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(subject)
    subject.SLACK = tuple(j/64 for j in range(64,513))
    cuts = subject.choose_cuts

    def chosen_cuts(*values):
        order, schemas, bytes_paid = cuts(*values)
        return order, {k: schemas[k] for k in ("split_budget","one_percent")}, bytes_paid

    subject.choose_cuts = chosen_cuts
    sys.argv = [str(src), str(args.repo), str(args.archive), str(args.scratch), "--offset", str(args.offset)]
    with redirect_stdout(StringIO()):
        subject.main()
    data = json.loads(args.scratch.read_bytes())
    split_joint = {0: 3758336, 383: 3515904}[args.offset]
    summary = {}
    for name, result in data["profile"].items():
        last, joint, first_lost, first_joint_lost = None, None, None, None
        for arm in result["arms"]:
            factor = arm["multiplier"]
            success = arm["unavailable"] is None
            if success:
                assert first_lost is None
                last = factor
                consumed = result["paid_K_B"] + arm["V_B"] + arm["norm_B"]
                if consumed < split_joint:
                    assert first_joint_lost is None
                    joint = factor
                elif first_joint_lost is None:
                    first_joint_lost = factor
            elif first_lost is None:
                first_lost = factor
            if not success and first_joint_lost is None:
                first_joint_lost = factor
        summary[name] = dict(last_issuance=last,first_unavailable=first_lost,
                             last_strict_joint_win=joint,first_without_joint_win=first_joint_lost,
                             retained_pool_rows=result["retained_pool_rows"],K_B=result["paid_K_B"])
    args.output.write_text(json.dumps(dict(offset=args.offset,slack_step=1/64,summary=summary),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
