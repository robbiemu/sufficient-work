"""Verify scalar dimension certificates offline. Does not recompute the matrix products."""
from hashlib import sha256
import json
from pathlib import Path

from test_tc_t2_rank_bound import scalar_replay


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check(record, case):
    radii = {i: min(z for z in row if z) for i, row in enumerate(case["pair_radii"]) if any(row)}
    assert len(radii) == case["rows"]
    assert sum(bool(z) for row in case["pair_radii"] for z in row) == case["pairs"]
    assert all(len(row) == 4 for row in case["pair_radii"])
    assert all(type(z) is int and 0 <= z <= 256 for row in case["pair_radii"] for z in row)
    trials = record["tests"]
    assert [c for t in trials for c in t["caps"]] == [8, 16, 24, 32, 48, 64, 96, 128, 256]
    for t in trials:
        assert t["cols"] == 896 and t["rows"] <= 1152
        for cap in t["caps"]:
            subset = [z for z in radii.values() if z <= cap]
            assert len(subset) == t["rows"]
            if subset:
                assert sum(z*z for z in subset) == t["radius2"]
        if t["rows"]:
            assert 0 < t["projection_norm2_upper"]
            assert all(0 <= t[key] <= t["rows"]*t["cols"]
                       for key in ("round_input_count", "round_product_count"))
            assert all(type(z) is int and z >= 0 for z in t["diagonal"])
            assert t["offdiag2"] >= 0
            for scale in (t["scale"], t["divisor"]):
                assert scale > 0 and (scale & (scale-1)) == 0
        assert scalar_replay(t) == t["lower"]
    best = max(trials, key=lambda t: t["lower"])
    assert record["additional_lower"] == max(0, best["lower"]-4)
    print("pairs", case["pairs"], "rows", case["rows"], "max radius", max(radii.values()),
          "subset cap / rows / dimension", [(t["caps"][0], t["rows"], t["lower"]) for t in trials])
    print("additional complete products required", record["additional_lower"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path("artifacts/tc-decision-sprint")
    for side in ("code", "prose"):
        path = root/f"t-adaptive-{side}.json"
        inputs = json.loads(path.read_text())
        result = json.loads((root/f"t-distances-{side}.json").read_text())
        assert result["adaptive_sha256"] == digest(path)
        assert result["script_sha256"] == digest(Path("scripts/audit_tc_t2_distances.py"))
        assert result["checker_sha256"] == digest(Path("scripts/tc_t2_rank_bound.py"))
        assert result["trace"] == inputs["trace"] == f"head_public_{side}.npz"
        assert result["input_sha256"] == inputs["input_sha256"]
        assert result["query_ids"] == inputs["query_ids"] == [0, 12, 24, 36]
        assert len(result["by_cut"]) == len(inputs["by_cut"]) == 2
        print(side, digest(path))
        for rec, case in zip(result["by_cut"], inputs["by_cut"], strict=True):
            check(rec, case)
