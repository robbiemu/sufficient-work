#!/usr/bin/env python3
"""Convert certified row distances into a lower bound on complete Wz reads."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np

from audit_tc_t2_span import digest
import tc_t2_rank_bound as checker

CAPS = (8, 16, 24, 32, 48, 64, 96, 128, 256)


def subsets(x, case, queries):
    values = case["pair_radii"]
    if not all(type(z) is int and 0 <= z <= 256 for row in values for z in row):
        raise ValueError("expected exact integer radii")
    pair = np.asarray(values, dtype=np.int64)
    if pair.shape != (len(x), queries):
        raise ValueError("invalid distances")
    # Zero is a missing witness. Every positive entry gives a strict constraint.
    r = np.where(pair > 0, pair, 257).min(axis=1)
    if np.count_nonzero(r <= 256) != case["rows"] or np.count_nonzero(pair) != case["pairs"]:
        raise ValueError("counts differ")
    tests = []
    for cap in CAPS:
        selected = r <= cap
        if tests and tests[-1]["rows"] == int(selected.sum()):
            tests[-1]["caps"].append(cap)
            continue
        bound = checker.rank_bound(x[selected], r[selected])
        tests.append(dict(caps=[cap], **bound))
    return dict(tests=tests, additional_lower=max(0, max(t["lower"] for t in tests)-queries))


def audit(trace, source):
    path = Path(__file__).resolve()
    manifest = path.parents[1] / "artifacts/tc_spark_public_trace_manifest.json"
    expected = json.loads(manifest.read_text())["files"][trace.name]["sha256"]
    d = json.loads(source.read_text())
    if (d["trace"] != trace.name or digest(trace) != expected or d["input_sha256"] != expected
            or d["script_sha256"] != digest(path.with_name("audit_tc_t2_adaptive.py"))
            or d["query_ids"] != [0, 12, 24, 36] or len(d["by_cut"]) != 2):
        raise ValueError("source or input changed")
    with np.load(trace, allow_pickle=False) as a:
        x = a["candidate_h"]
    if x.shape != (d["candidates"], d["width"]) or x.shape != (1152, 896):
        raise ValueError("unexpected feature panel")
    return dict(trace=trace.name, input_sha256=expected, adaptive_sha256=digest(source),
                query_ids=d["query_ids"], by_cut=[subsets(x, case, 4) for case in d["by_cut"]])


def test():
    x = np.eye(9, 16, dtype=np.float32)*24
    case = dict(pair_radii=[[0, 1+i, 2, 0] for i in range(9)], rows=9, pairs=18)
    a = subsets(x, case, 4)
    assert a["additional_lower"] == 5 and len(a["tests"]) == 1
    assert a["tests"][0]["radius2"] == 33
    case = dict(pair_radii=[[0]*4 for _ in range(9)], rows=0, pairs=0)
    b = subsets(x, case, 4)
    assert b["additional_lower"] == 0 and len(b["tests"]) == 1
    # Truncating 1.5 to 1 would create a false dimension bound for 3 I_5.
    for bad in (1.5, True, -1, 257):
        try:
            subsets(np.eye(5, dtype=np.float32)*3,
                    dict(pair_radii=[[bad, 0, 0, 0]]*5, rows=5, pairs=5), 4)
        except ValueError as exc:
            assert str(exc) == "expected exact integer radii"
        else:
            raise AssertionError("noninteger or out-of-domain radius")
    return [a, b]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adaptive", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--trace", type=Path)
    group.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    if args.self_test:
        result = dict(self_test=test())
    else:
        if not args.adaptive:
            parser.error("need the adaptive receipt")
        result = audit(args.trace, args.adaptive)
    result.update(python=platform.python_version(), numpy=np.__version__,
                  script_sha256=digest(Path(__file__)), checker_sha256=digest(Path(checker.__file__)))
    print(json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
