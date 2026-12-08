"""Validate the receipts and sum both KV groups before the primary p95."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE / "plan.json").read_bytes())
ARMS = ("static", "shared", "complete")


def p95(items):
    values = sorted(items)
    return values[(95 * len(values) - 1) // 100] if values else None


def as_float(value):
    return float(value) if value is not None else None


def read_case(spec, directory, manifest_sha):
    path = directory / (spec["id"] + ".json.gz")
    payload = path.read_bytes()
    case = json.loads(gzip.decompress(payload))
    assert case["prompt"] == spec["id"] and case["manifest_sha256"] == manifest_sha
    assert case["limit"] is None
    positions = spec["query_positions"]
    assert len(positions) <= PLAN["greedy_steps"] and len(case["rows"]) == 2 * len(positions)
    indexed = {(r["group"], r["offset"]): r for r in case["rows"]}
    assert len(indexed) == len(case["rows"])
    layers, groups = [], [[], []]
    totals = {name: {"bill": Counter(), "phase": Counter(), "fallback": 0, "scratch": 0,
                     "persistent": 0, "max_bound": 0., "max_observed": 0.} for name in ARMS}
    seal_offsets = []
    previous_sealed = 0
    for offset, position in enumerate(positions):
        parts = [indexed[group, offset] for group in (0, 1)]
        n = position + 1
        assert n == spec["prefill_length"] + offset + 1
        sealed = (n - 64) // 128 * 128
        phase = "cold" if offset == 0 else "warm" if sealed == previous_sealed else "seal"
        previous_sealed = sealed
        if phase == "seal":
            seal_offsets.append(offset)
        layer_cost = {name: 0 for name in ARMS}
        for group, part in enumerate(parts):
            assert part["rows"] == n and part["sealed"] == sealed and part["phase"] == phase
            group_cost = {}
            for name in ARMS:
                arm = part["arms"][name]
                bounds, errors = arm["bound"], arm["observed"]
                assert len(bounds) == len(errors) == 6
                assert all(0 <= observed <= bound <= 0.05 for observed, bound in zip(errors, bounds))
                assert sum(arm["bill"].values()) == arm["bytes"]
                assert arm["bill"]["fallback_read"] == 0 or arm["fallback"]
                if name == "shared":
                    assert arm["snapshot_published"] == (phase != "warm" and not arm["fallback"])
                accum = totals[name]
                accum["max_bound"] = max(accum["max_bound"], *bounds)
                accum["max_observed"] = max(accum["max_observed"], *errors)
                accum["fallback"] += int(arm["fallback"])
                accum["scratch"] = max(accum["scratch"], arm["scratch_bytes"])
                accum["persistent"] = max(accum["persistent"], arm["persistent_bytes"])
                accum["bill"].update(arm["bill"])
                accum["phase"][phase] += arm["bytes"]
                layer_cost[name] += arm["bytes"]
                group_cost[name] = arm["bytes"]
            groups[group].append((512 * n, group_cost))
        layers.append((1024 * n, layer_cost))
    for accum in totals.values():
        accum["lifetime"] = sum(accum["phase"].values())
        assert accum["lifetime"] == sum(accum["bill"].values())
    return dict(
        id=spec["id"], workload=spec["workload"], context=spec["nominal_context"], rows=len(positions),
        seals=seal_offsets, receipt_sha256=sha256(payload).hexdigest(), cores=case["source_sha256"],
        totals=totals, layer=layers, groups=groups, terminated=spec["terminal_token_id"] is not None,
        process_peak_rss=case["process_peak_rss"],
    )


def stats(rows):
    return {
        "observations": len(rows),
        "p95_bytes": {name: p95(cost[name] for _, cost in rows) for name in ARMS},
        "p95_fraction_of_bf16": {
            name: as_float(p95(Fraction(cost[name], raw) for raw, cost in rows)) for name in ARMS
        },
        "paired": {
            name: {
                "p95_difference_bytes": p95(cost[name] - cost["complete"] for _, cost in rows),
                "p95_difference_fraction": as_float(
                    p95(Fraction(cost[name] - cost["complete"], raw) for raw, cost in rows)
                ),
                "wins": sum(cost[name] < cost["complete"] for _, cost in rows),
                "ties": sum(cost[name] == cost["complete"] for _, cost in rows),
            } for name in ("static", "shared")
        },
    }


def summarize(cases):
    def cell(panel):
        layers = stats([row for case in panel for row in case["layer"]])
        groups = [stats([row for case in panel for row in case["groups"][g]]) for g in (0, 1)]
        coverage = bool(panel) and all(case["rows"] == PLAN["greedy_steps"] for case in panel)
        gates = {}
        for name in ("static", "shared"):
            c = layers["p95_fraction_of_bf16"]
            paired = layers["paired"][name]["p95_difference_fraction"]
            gates[name] = (
                coverage and c[name] < c["complete"] and paired < 0
                and all(case["totals"][name]["lifetime"] < case["totals"]["complete"]["lifetime"] for case in panel)
            )
        return dict(layer=layers, groups=groups, complete_histories=coverage, passes=gates)

    return {
        work: {
            "pooled": cell([c for c in cases if c["workload"] == work]),
            **{
                str(rung["context"]): cell([
                    c for c in cases if c["workload"] == work and c["context"] == rung["context"]
                ]) for rung in PLAN["cohorts"]
            },
        } for work in ("pg19", "ruler")
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "receipts", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    contents = args.manifest.read_bytes()
    meta = json.loads(contents)
    assert meta["plan_sha256"] == sha256((HERE / "plan.json").read_bytes()).hexdigest()
    manifest_sha = sha256(contents).hexdigest()
    cases = [read_case(prompt, args.receipts, manifest_sha) for prompt in meta["prompts"]]
    assert len(cases) == 12 and len({case["id"] for case in cases}) == 12
    assert all(case["cores"] == cases[0]["cores"] for case in cases)
    report = summarize(cases)
    history = [{k: v for k, v in case.items() if k not in ("layer", "groups", "cores")} for case in cases]
    args.output.write_text(json.dumps(dict(sources=cases[0]["cores"], manifest_sha256=manifest_sha,
                                           histories=history, cohorts=report), indent=2, sort_keys=True) + "\n")
    for work, panels in report.items():
        for name, record in panels.items():
            layer = record["layer"]
            print(work, name, layer["observations"], layer["p95_fraction_of_bf16"], record["passes"], flush=True)


if __name__ == "__main__":
    main()
