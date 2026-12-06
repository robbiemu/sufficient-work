"""Validate and summarize successive-token decoder receipts at the prompt level."""

import argparse
import gzip
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent


def quantile(values, q):
    x = sorted(values)
    i = q * (len(x) - 1)
    lo = int(i)
    return x[lo] + (i - lo) * (x[min(lo + 1, len(x) - 1)] - x[lo])


def timings(samples):
    return {metric: {
        "median_us": median(row[metric] for row in samples),
        "p95_us": quantile([row[metric] for row in samples], .95),
        "max_us": max(row[metric] for row in samples),
    } for metric in ("wall_us", "gpu_us")}


def load(path):
    stream = gzip.open if path.suffix == ".gz" else open
    with stream(path, "rt", encoding="utf-8") as source:
        return json.loads(next(source))["run"], [json.loads(line) for line in source]


def verify(run, records):
    first = run["prefix"] + 1
    lengths = list(range(first, first + run["steps"]))
    cases = {}
    for entry in records:
        prompts, arm = tuple(entry["prompts"]), entry["arm"]
        if not prompts or len(prompts) != len(set(prompts)):
            raise ValueError("expected distinct prompts in each batch")
        arms = cases.setdefault(prompts, {})
        if arm in arms:
            raise ValueError("duplicated decoder case")
        arms[arm] = entry
        rows = entry["samples"]
        if [row["rows"] for row in rows] != lengths:
            raise ValueError("decode rows differ from the run header")
        compact_layers = len(run.get("compact_layers") or []) if arm == "mixed" else (
            28 if arm.startswith("compact") else 0
        )
        groups = 2 * len(prompts) * compact_layers
        delays = []
        if arm in ("compact", "compact_frobenius"):
            delays = [0] * groups
        elif arm in ("compact_stagger", "mixed"):
            per_layer = 2 * len(prompts)
            layers = run["compact_layers"] if arm == "mixed" else range(28)
            delays = [(128 * (layer * per_layer + group)) // (28 * per_layer)
                      for layer in layers for group in range(per_layer)]
        for row in rows:
            if (row["boundary"] != (row["rows"] % 128 == 0)
                    or not all(isfinite(row[key]) and row[key] > 0 for key in ("wall_us", "gpu_us"))
                    or not 0 <= row["pressure_max"] <= 0.04999999701976776
                    or not 0 <= row["fallback_heads"] <= 6 * groups
                    or not 0 <= row["repairs"] <= 8 * groups
                    or not 0 <= row.get("promoted", 0) <= groups
                    or len(row["top1"]) != len(prompts)):
                raise ValueError("invalid timing or certificate metadata")
            if "promoted" in row:
                promoted = sum(row["rows"] - d >= 128 and (row["rows"] - d) % 128 == 0 for d in delays)
                if row["promoted"] != promoted:
                    raise ValueError("promotion record disagrees with the declared schedule")
            losses = row["next_nll"]
            if run.get("feedback", "teacher") == "teacher" and (
                    len(losses) != len(prompts) or any(not isfinite(x) or x < 0 for x in losses)):
                raise ValueError("invalid teacher-forced losses")
    if not cases or any(set(arms) != set(run["arms"]) for arms in cases.values()):
        raise ValueError("missing matched decoder arms")
    return cases


def compare(rows, baseline):
    """Use the same growing sequence in both arms."""
    ratios = [x["wall_us"] / y["wall_us"] for x, y in zip(rows, baseline)]
    boundary_ratios = [r for r, row in zip(ratios, rows) if row["boundary"]]
    result = {
        "total_wall_ratio": sum(x["wall_us"] for x in rows) / sum(y["wall_us"] for y in baseline),
        "paired_median_wall_ratio": median(ratios),
        "paired_p95_wall_ratio": quantile(ratios, .95),
        "boundary_wall_ratios": boundary_ratios,
        "top1_agreement": sum(a == b for x, y in zip(rows, baseline)
                              for a, b in zip(x["top1"], y["top1"])),
        "compared_tokens": sum(len(row["top1"]) for row in rows),
    }
    if rows[0]["next_nll"] is not None:
        differences = [a - b for x, y in zip(rows, baseline)
                       for a, b in zip(x["next_nll"], y["next_nll"])]
        result["mean_next_nll_delta"] = sum(differences) / len(differences)
    return result


def describe(run, records):
    cases = verify(run, records)
    result = []
    for prompts, arms in cases.items():
        controls = [name for name in ("flash", "flash_graph", "raw_split", "packed_lossless")
                    if name in arms]
        report = {}
        for name, arm in arms.items():
            rows = arm["samples"]
            ordinary = [row for row in rows if not row["boundary"]]
            promotion = [row for row in rows if row.get("promoted", 0)]
            report[name] = {
                **{key: value for key, value in arm.items() if key not in ("samples", "prompts", "arm")},
                "all": timings(rows),
                "ordinary": timings(ordinary) if ordinary else None,
                "boundaries": [row["wall_us"] for row in rows if row["boundary"]],
                "promotion_steps": len(promotion),
                "promotions": sum(row.get("promoted", 0) for row in rows),
                "peak_promotions_per_step": max(row.get("promoted", 0) for row in rows),
                "fallback_heads": sum(row["fallback_heads"] for row in rows),
                "restored_tiles": sum(row["repairs"] for row in rows),
                "max_pressure": max(row["pressure_max"] for row in rows),
                "tokens_per_second": 1e6 * len(prompts) * len(rows) / sum(row["wall_us"] for row in rows),
                "comparison": {control: compare(rows, arms[control]["samples"])
                               for control in controls if control != name},
            }
            if run.get("profile_layers"):
                report[name]["median_layer_attention_us"] = [
                    median(row["layer_attention_us"][i] for row in rows) for i in range(28)
                ]
        result.append({"prompts": prompts, "arms": report})
    return {"run": run, "cases": result}


def panel(directory):
    protocol = json.loads((HERE / "protocol.json").read_bytes())
    for name, digest in protocol["sources_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source differs from protocol at {name}")
    reports = {}
    for job in protocol["jobs"]:
        file = directory / (job["id"] + ".jsonl.gz")
        if not file.exists():
            file = file.with_suffix("")
        run, rows = load(file)
        header = {key: job[key] for key in ("prefix", "steps", "execution", "feedback", "arms")}
        header.update(warmup=protocol["warmup"], manifest=protocol["capture_sha256"])
        if "mixed" in job["arms"]:
            header["compact_layers"] = protocol["compact_layers"]
        if any(run.get(key) != value for key, value in header.items()):
            raise ValueError(f"{job['id']} differs from the frozen protocol")
        names = ("decode.py", "growing.py", "promotion.py", "lossless_control.py")
        if run["sources_sha256"] != {name: protocol["sources_sha256"][name] for name in names}:
            raise ValueError(f"{job['id']} source hashes differ from the frozen protocol")
        if {tuple(entry["prompts"]) for entry in rows} != set(map(tuple, job["prompts"])):
            raise ValueError(f"{job['id']} differs from the frozen prompt batches")
        reports[job["id"]] = describe(run, rows)
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    report = panel(args.receipt) if args.receipt.is_dir() else describe(*load(args.receipt))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
