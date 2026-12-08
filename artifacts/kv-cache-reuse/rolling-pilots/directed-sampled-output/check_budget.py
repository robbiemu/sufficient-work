#!/usr/bin/env python3
"""Compare direct endpoint testing with numerical Bennett radius inversion."""
import argparse
from fractions import Fraction
import importlib.util
import json
import math
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import progressive_rows  # Supplies the locally pinned interval and first-entry helpers.


def lower_root(target):
    assert target>0
    root=math.sqrt(float(target))
    while Fraction(root)**2>target:
        root=math.nextafter(root,0.)
    return Fraction(root)


def budgets(record):
    for x in record["endpoints"]:
        full=Fraction(x["D"])*Fraction(record["Q_lower"])
        yield lower_root(full)/20-Fraction(record["arithmetic_residual_upper"])-Fraction(x["penalty_upper"])


def direct(gate,record):
    """Test whether the allowed radius clears the event's fixed log budget."""
    allowance=min(budgets(record))
    if allowance < 0:
        return False
    variance,bound=record["variance_upper"],record["increment_upper"]
    if variance==0 or bound==0:
        return True
    r=float(allowance)
    if Fraction(r)>allowance:
        r=math.nextafter(r,0.)
    return gate.exponent_lower(r,variance,bound)>=Fraction(record["exponent_required_upper"])


def inverted(gate,record):
    radius=gate.bennett_radius(record["variance_upper"],record["increment_upper"],
                               record["exponent_required_upper"])
    for item in record["endpoints"]:
        total=Fraction(radius)+Fraction(record["arithmetic_residual_upper"])+Fraction(item["penalty_upper"])
        if total**2>Fraction(item["D"])*Fraction(record["Q_lower"])/400:
            return False
    return True


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("gate","frozen_checks","output"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    module=importlib.util.spec_from_file_location("certificate_component",args.gate)
    gate=importlib.util.module_from_spec(module)
    module.loader.exec_module(gate)
    data=json.loads(args.frozen_checks.read_bytes())
    records=[r for q in data["queries"] for h in q["head_checks"] for r in h]
    direct_out=[direct(gate,r) for r in records]
    original=[r["passed"] for r in records]
    assert original == direct_out == [inverted(gate,r) for r in records]
    timings={}
    for _ in range(19):
        order=(inverted,direct) if _%2 else (direct,inverted)
        for f in order:
            start=perf_counter_ns()
            checks=[f(gate,r) for r in records]
            duration=perf_counter_ns()-start
            assert checks==original
            timings.setdefault(f.__name__,[]).append(duration)
    result=dict(checks=len(records),accepted=sum(original),component_median_ns={
        k:int(median(v)) for k,v in timings.items()},component_trials_ns=timings)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(result["checks"],result["accepted"],result["component_median_ns"],flush=True)


if __name__=="__main__":
    main()
