"""Compare the frozen key pressures on the same chronological cache."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path


def load(path):
    data = path.read_bytes()
    plain = gzip.decompress(data) if path.suffix == ".gz" else data
    return json.loads(plain), sha256(plain).hexdigest()


def p95(items):
    values = sorted(items)
    return values[(95 * len(values) - 1) // 100]


def check(previous, candidate):
    a, a_sha = load(previous)
    b, b_sha = load(candidate)
    for key in ("case", "fixture_q_sha256", "inputs_sha256", "receipt_sha256", "writes", "seals"):
        assert a[key] == b[key]
    assert b["key_pressure_budget"] == .02
    assert len(a["calls"]) == len(b["calls"])
    baseline, old, new, scale, key_fraction = [], [], [], [], []
    for before, after in zip(a["calls"], b["calls"]):
        for field in ("offset", "n", "pool", "spill", "classes", "common", "best_complete_keys"):
            assert before[field] == after[field]
        assert before["groups"][0] == after["groups"][0]
        for name in ("legacy", "centered"):
            assert before["groups"][1].get(name) == after["groups"][1].get(name)
        prior_stage = before["groups"][1]["staged"]
        stage = after["groups"][1]["staged"]
        assert stage["coarse"] == prior_stage["coarse"] and stage["opened"] <= prior_stage["opened"]
        assert 0 <= max(stage["observed"]) <= .05 and 0 <= max(stage["bound"]) <= .05
        assert all(v <= e + 1e-13 for v, e in zip(stage["observed"], stage["bound"]))
        assert not stage["fallback"]
        baseline.append(after["best_complete_keys"])
        old.append(before["staged_centered"])
        new.append(after["staged_centered"])
        scale.append(1024 * after["n"])
        raw = after["n"] - after["pool"] + after["spill"]
        shared = after["common"] - 1024 * raw
        key_fraction.append(Fraction(stage["key_bytes"] + shared + 256 * raw, 256 * after["n"]))
    deltas = [n - c for n, c in zip(new, baseline)]
    return dict(
        case=b["case"], calls=len(baseline), uncompressed_sha256={"0.005": a_sha, "0.02": b_sha},
        wins=sum(d < 0 for d in deltas), improvements_over_0_005=sum(n < o for n, o in zip(new, old)),
        p95_delta_bytes=p95(deltas),
        paired_p95_pp=100 * float(p95(Fraction(d, z) for d, z in zip(deltas, scale))),
        old_p95_delta_bytes=p95(o-c for o, c in zip(old, baseline)),
        marginal_p95_pct={key: 100 * float(p95(Fraction(v, s) for v, s in zip(series, scale)))
                          for key, series in (("exact", baseline), ("staged", new))},
        group1_key_p95_pct_of_BF16=100 * float(p95(key_fraction)),
        max_delta_bytes=max(deltas), warm_delta_bytes=sum(deltas),
        lifetime_delta_bytes=b["results"]["lifetime_delta_bytes"],
        max_bound=b["results"]["max_cert"], max_observed=b["results"]["max_observed"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = {name: check(args.packet / f"trial-{name}-full.json.gz",
                        args.packet / f"sealed-{name}-0.02.json.gz") for name in ("pg", "ruler", "archive")}
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
