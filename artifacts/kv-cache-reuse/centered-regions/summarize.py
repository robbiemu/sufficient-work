"""Read matched savings, uncertainty ablations and prefix transcode costs."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
from statistics import median


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data)), sha256(data).hexdigest()


def p95(samples):
    ordered = sorted(samples)
    return ordered[(95 * len(ordered) - 1) // 100]


def values(call):
    return sum(group["components"]["values"] for group in call["groups"])


def assess(call, past=None):
    baseline, candidate = (call["methods"][name] for name in ("full", "joint"))
    if past is not None:
        assert past["n"] == call["n"]
    delta = candidate["layer_bytes"] - baseline["layer_bytes"]
    value_delta = values(candidate) - values(baseline)
    maximum_bound, maximum_observed, retries = {}, {}, Counter()
    for arm, record in (("full", baseline), ("joint", candidate)):
        groups = record["groups"]
        assert len(groups) == 2 and record["layer_bytes"] == sum(g["group_bytes"] for g in groups) - record["shared_bytes"]
        assert all(sum(g["components"].values()) == g["group_bytes"] for g in groups)
        for group in groups:
            assert len(group["bound"]) == len(group["observed"]) == 6
            assert all(0 <= error <= bound + 1e-13 and bound <= .05
                       for error, bound in zip(group["observed"], group["bound"]))
            retries[arm] += int(group["fallback"])
        maximum_bound[arm] = max(max(g["bound"]) for g in groups)
        maximum_observed[arm] = max(max(g["observed"]) for g in groups)
    return dict(
        offset=call["offset"], n=call["n"], full=baseline["layer_bytes"], joint=candidate["layer_bytes"],
        stronger_full=min(baseline["layer_bytes"], past["methods"]["full"]["layer_bytes"]) if past else None,
        paired_bytes=delta, key_side_delta=delta - value_delta, value_delta=value_delta,
        mandatory_key_delta=candidate["mandatory_key_bytes"] - baseline["mandatory_key_bytes"],
        maximum_bound=maximum_bound, maximum_observed=maximum_observed, retries=dict(retries),
        max_unopened_ordinary_mass=max(max(group["unopened_ordinary_mass"]) for group in candidate["groups"]),
        regions_closed=sum(group["closed_regions"] for group in candidate["groups"]),
        pairs_closed=sum(group["closed_pairs"] for group in candidate["groups"]),
        rounds=[g["rounds"] for g in candidate["groups"]],
    )


def phase(rows):
    raw = [1024 * r["n"] for r in rows]
    differences = [r["paired_bytes"] for r in rows]
    fields = ("paired_bytes", "key_side_delta", "value_delta", "mandatory_key_delta")
    stats = dict(
        count=len(rows),
        wins=sum(k < 0 for k in differences),
        ties=sum(k == 0 for k in differences),
        p95_fraction={name: float(p95(Fraction(r[name], n) for r, n in zip(rows, raw))) for name in ("joint", "full")},
        p95_paired_fraction=float(p95(Fraction(r["paired_bytes"], n) for r, n in zip(rows, raw))),
        median_bytes={k: median(r[k] for r in rows) for k in fields},
        p95_bytes={k: p95(r[k] for r in rows) for k in fields},
        peak_rounds=max(max(r["rounds"]) for r in rows),
        pairs_closed=[min(r["pairs_closed"] for r in rows), max(r["pairs_closed"] for r in rows)],
        maximum_unopened_ordinary_mass=max(r["max_unopened_ordinary_mass"] for r in rows),
        maximum_bound={k: max(r["maximum_bound"][k] for r in rows) for k in ("full", "joint")},
        maximum_observed={k: max(r["maximum_observed"][k] for r in rows) for k in ("full", "joint")},
        retries={k: sum(r["retries"][k] for r in rows) for k in ("full", "joint")},
    )
    if all(r["stronger_full"] is not None for r in rows):
        stronger = [r["joint"] - r["stronger_full"] for r in rows]
        stats["vs_cheaper_full"] = dict(
            wins=sum(k < 0 for k in stronger),
            p95_paired_bytes=p95(stronger),
            p95_paired_fraction=float(p95(Fraction(k, n) for k, n in zip(stronger, raw))),
        )
    return stats


def main(args):
    doc, digest = load(args.receipt)
    legacy, legacy_sha = (None, None) if args.legacy is None else load(args.legacy)
    old = {}
    if legacy is not None:
        assert legacy["manifest_sha256"] == doc["manifest_sha256"]
        old = {h["id"]: h for h in legacy["histories"]}
    histories, panels = [], {}
    for h in doc["histories"]:
        matched = {}
        if old:
            prior = old[h["id"]]
            assert prior["store_sha256"] == h["store_sha256"]
            matched = {c["offset"]: c for c in prior["calls"]}
        calls = [assess(c, matched.get(c["offset"])) for c in h["calls"]]
        panels.setdefault(h["workload"], []).extend(calls)
        context = h["id"].rsplit("-", 1)[-1]
        panels.setdefault(h["workload"] + "-" + context, []).extend(calls)
        writer = h["publication_bytes"]
        extra_publication = writer["joint"] - writer["full"]
        warm_savings = -sum(c["paired_bytes"] for c in calls)
        lifetime = warm_savings - extra_publication
        histories.append(dict(
            id=h["id"], pool=h["pool"], workload=h["workload"], store_sha256=h["store_sha256"],
            calls=calls, publication_bytes=writer, extra_publication_bytes=extra_publication,
            transcode_input_bytes=h["transcode_input"], warm_savings_bytes=warm_savings,
            net_after_publication_bytes=lifetime, net_with_native_key_reread_bytes=lifetime - 512 * h["pool"],
        ))
    groups = {name: phase(calls) for name, calls in panels.items()}
    summary = dict(
        receipt_sha256=digest, legacy_sha256=legacy_sha, manifest_sha256=doc["manifest_sha256"],
        implementation_sha256=doc["implementation_sha256"], densities=groups, histories=histories,
    )
    args.output.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")
    for name, stats in groups.items():
        print(name, stats["count"], stats["wins"], stats["p95_bytes"]["paired_bytes"],
              round(100 * stats["p95_paired_fraction"], 4), stats.get("vs_cheaper_full", {}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--legacy", type=Path)
    main(parser.parse_args())
