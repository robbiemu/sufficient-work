#!/usr/bin/env python3
"""Compare recorded Spark screen timings with and without agreement eligibility."""

from collections import defaultdict
import gzip
import json
from pathlib import Path


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"


def load(artifact):
    with gzip.open(ARTIFACTS / f"tc_t_{artifact}_spark.json.gz", "rt") as source:
        return json.load(source)


def bundle(row):
    return row["q"], row["offset"], row["cut"]


def dense_ms(row):
    return row["timing"]["median_ms"]


def matched_comparisons(screens, baselines, *, mean):
    method = "grouped" if mean else "build_256-2048-8192"
    for panel, dense_rows in baselines.items():
        by_bundle = defaultdict(list)
        for row in dense_rows:
            if row["kind"] == "result":
                by_bundle[bundle(row)].append(row)

        seen = set()
        for screen in screens[panel]:
            key = bundle(screen) if screen["kind"] == "result" else None
            if key not in by_bundle or screen["method"] != method:
                continue
            matches = by_bundle[key]
            thresholds = [screen["cutoff"]] if mean else screen["thresholds"]
            accepted = [screen["fp64_accepted"]] if mean else screen["accepted64"]
            if screen["fp64_disagreements"] or any(
                row["thresholds"] != thresholds or row["accepted_fp64"] != accepted for row in matches
            ):
                raise ValueError(f"Inconsistent screen and dense references for {panel}, {key}")

            fastest = min(matches, key=dense_ms)
            agrees = min((row for row in matches if row["fp64_disagreements"] == 0), key=dense_ms)
            # Staged rows already include plan construction. Mean rows bill it separately.
            screen_ms = screen["ms"] + (screen["plan_ms"] if mean else 0)
            seen.add(key)
            yield panel, key, screen_ms, fastest, agrees
        if seen != by_bundle.keys():
            raise ValueError(f"Missing screen measurements for {panel}, {by_bundle.keys() - seen}")


def main():
    shared, precision, mean = (load(name) for name in ("shared", "precision", "mean_gradient"))
    independent = list(matched_comparisons(shared["staged"], precision["dense"], mean=False))
    grouped = list(matched_comparisons(mean["screen"], mean["dense"], mean=True))

    print("| Screen and cutoff | Wins against fastest dense | Wins against fastest dense with zero FP64 disagreements |")
    print("| --- | ---: | ---: |")
    for name, cases in (("Independent-query staging", independent), ("Mean-gradient screening", grouped)):
        for cut, label in ((".90", "tuned"), ("zero", "zero")):
            selected = [row for row in cases if row[1][2] == cut]
            count = len(selected)
            fastest_wins = sum(ms < dense_ms(fastest) for _, _, ms, fastest, _ in selected)
            agreement_wins = sum(ms < dense_ms(agrees) for _, _, ms, _, agrees in selected)
            print(f"| {name}, {label} | {fastest_wins}/{count} | {agreement_wins}/{count} |")

    _, _, ms, fastest, agrees = next(
        row for row in independent if row[:2] == ("gpt2_prose", (16, 0, ".90"))
    )
    print(f"\nGPT-2/WikiText, 16 directions at offset 0, tuned cutoff. Staging {ms:.2f} ms, "
          f"fastest dense {dense_ms(fastest):.2f} ms ({fastest['fp64_disagreements']} disagreements), "
          f"fastest dense with zero disagreements {dense_ms(agrees):.2f} ms.")


if __name__ == "__main__":
    main()
