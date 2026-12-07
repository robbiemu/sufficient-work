"""Verify receipt joins and evaluate the prespecified layer-13 panel gate (standard library)."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def percentile(numbers, percent):
    return sorted(numbers)[(len(numbers) * percent + 99) // 100 - 1]


def percent(byte_count, n):
    return Fraction(100 * byte_count, 512 * n)


def traffic(rows, left, right):
    if not rows:
        return {"calls": 0, "traffic_pass": False}
    ratios = [(percent(r[left], r["n"]), percent(r[right], r["n"])) for r in rows]
    a, b = zip(*ratios)
    diff = [x - y for x, y in ratios]
    wins, ties = sum(x < 0 for x in diff), diff.count(0)
    p95, full95, d95 = percentile(a, 95), percentile(b, 95), percentile(diff, 95)
    return dict(calls=len(rows), candidate_p95=float(p95), control_p95=float(full95),
                difference_of_p95_pp=float(p95 - full95), paired_p95_pp=float(d95),
                paired_p50_pp=float(percentile(diff, 50)), wins=wins, ties=ties, losses=len(rows)-wins-ties,
                traffic_pass=bool(p95 < full95 and d95 < 0 and 2*wins > len(rows)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "receipt", "output"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    plan = json.loads((HERE / "plan.json").read_bytes())
    development = HERE.parent / "coded-projection-deflate.json.gz"
    assert sha(development) == plan["development_receipt_sha256"]
    old = [r for r in json.load(gzip.open(development, "rt"))["rows"] if r["mode"] == "shared"]
    man = json.loads(args.manifest.read_bytes())
    result = json.load(gzip.open(args.receipt, "rt"))
    assert result["plan_sha256"] == man["plan_sha256"] == sha(HERE / "plan.json")
    assert result["manifest_sha256"] == sha(args.manifest)
    prompts = {p["id"]: p for p in man["prompts"]}
    ids = [f"{base}-{r['context']}" for r in plan["rungs"]
           for base in ([f"pg19-test-{n}" for n in r["books"]] +
                        [f"ruler-niah_multikey_1-seed-{n:02d}" for n in r["seeds"]])]
    assert len(ids) == len(set(ids)) == 12 and list(prompts) == ids
    assert [c["prompt"] for c in result["cases"]] == ids
    dev = json.loads((HERE.parent / "greedy-manifest.json").read_bytes())["prompts"]
    families = lambda pp: {p["id"].rsplit("-", 1)[0] for p in pp}
    assert len(families(prompts.values())) == 12 and families(dev).isdisjoint(families(prompts.values()))
    work = ("pg19", "ruler")
    stats = dict(plan_sha256=man["plan_sha256"], manifest_sha256=sha(args.manifest), receipt_sha256=sha(args.receipt),
                 retrospective={}, workloads={}, contexts={}, histories={}, examples={}, seal={})
    for l in (0, 13, 27):
        stats["retrospective"][str(l)] = {w: traffic([r for r in old if r["layer"] == l and r["workload"] == w],
                                                     "total", "full_coded") for w in work}
    all_rows, warm, seal = [], [], []
    for case in result["cases"]:
        name = case["prompt"]
        prompt = prompts[name]
        reached = [o for o in plan["offsets"] if o < len(prompt["query_positions"])]
        out = case["rows"]
        assert [(r["group"], r["offset"]) for r in out] == [(g, o) for g in (0, 1) for o in reached]
        static = {(r["group"], r["offset"]): r for r in case["static"]}
        assert len(static) == len(set(reached) - {0}) * 2
        for row in out:
            assert row["history"] == name and row["n"] == prompt["query_positions"][row["offset"]] + 1
            assert row["workload"] == prompt["workload"] and row["context"] == prompt["nominal_context"]
            for kind in ("shared", "full"):
                observed, bound = row[kind + "_observed"], row[kind + "_bound"]
                assert len(observed) == len(bound) == 6
                assert all(0 <= a <= b <= .05 for a, b in zip(observed, bound))
            if not row["fallback"]:
                assert row["candidate"] == sum(row["bill"].values())
            if not row["retry"]:
                assert row["full_coded"] == row["full_key_read"] + row["full_value_read"]
            if row["offset"]:
                match = static[row["group"], row["offset"]]
                if not match["fallback"] and not row["fallback"]:
                    warm.append(dict(row, static=match["total"]))
            elif not row["fallback"]:
                seal.append(dict(workload=row["workload"], group=row["group"], history=name,
                                 candidate=row["sparse_sealed_v"] + row["bill"]["static"],
                                 full=row["full_sealed_v"]))
        all_rows.extend(out)
        stats["histories"][name] = dict(traffic(out, "candidate", "full_coded"),
                                        generated=len(prompt["generated_ids"]), eos=prompt["terminal_token_id"],
                                        measured_offsets=reached, coverage_pass=15 in reached)
    for w in work:
        rows = [r for r in all_rows if r["workload"] == w]
        by_context = {str(r["context"]): traffic([q for q in rows if q["context"] == r["context"]],
                                                  "candidate", "full_coded") for r in plan["rungs"]}
        selected = [r for r in warm if r["workload"] == w]
        exceptions = sum(any((r["retry"], r["fallback"], r["missing_snapshot"])) for r in rows)
        omitted = [name for name in ids if prompts[name]["workload"] == w and not stats["histories"][name]["coverage_pass"]]
        s = traffic(rows, "candidate", "full_coded")
        s.update(candidate_fallbacks=sum(r["fallback"] for r in rows), comparator_retries=sum(r["retry"] for r in rows),
                 missing_snapshots=sum(r["missing_snapshot"] for r in rows), missing_coverage=omitted,
                 warm_shared_vs_static=traffic(selected, "candidate", "static"),
                 gate_pass=s["traffic_pass"] and not exceptions and not omitted)
        if rows:
            for kind in ("shared", "full"):
                for item in ("observed", "bound"):
                    key = f"{kind}_{item}"
                    s["max_" + key] = max(max(r[key]) for r in rows)
            ranked = sorted(rows, key=lambda r: percent(r["candidate"] - r["full_coded"], r["n"]))
            for label, r in (("near_median", ranked[(len(ranked)-1)//2]), ("worst", ranked[-1])):
                stats["examples"][f"{w}_{label}"] = dict(history=r["history"], group=r["group"], offset=r["offset"],
                    n=r["n"], pool=r["pool"], kept=r["kept"], candidate=r["candidate"], full=r["full_coded"],
                    candidate_minus_full_pp=float(percent(r["candidate"]-r["full_coded"], r["n"])),
                    worst_head_observed=max(r["shared_observed"]), worst_head_bound=max(r["shared_bound"]))
        stats["workloads"][w] = s
        stats["contexts"][w] = by_context
        spans = [s["candidate"]-s["full"] for s in seal if s["workload"] == w]
        stats["seal"][w] = dict(groups=len(spans), extra_value_and_summary_bytes=sum(spans),
                                min_per_group=min(spans, default=None), max_per_group=max(spans, default=None),
                                query_bytes_saved_on_measured_calls=sum(r["full_coded"]-r["candidate"] for r in rows))
    stats["both_workloads_pass"] = all(stats["workloads"][w]["gate_pass"] for w in work)
    args.output.write_text(json.dumps(stats, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
