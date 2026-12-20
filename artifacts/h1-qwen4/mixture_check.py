"""Recompute the routed sum gates and report the local effect of every changed mask."""

import argparse
from fractions import Fraction
import gzip
import json
from math import isfinite
from pathlib import Path
from statistics import median

from heldout_check import (
    DOMAINS,
    PLAIN,
    SEEDS,
    compare,
    digest,
    metrics,
    printable,
    random_masks,
    require,
)

HERE = Path(__file__).resolve().parent
KINDS = ("bf16", "fp8")
TABLES = ("walsh", "mixed")


def verify_fit(log):
    trials = log["trials"]
    upper = len(trials)
    require(1 <= upper <= 24 and set(map(int, trials)) == set(range(1, upper + 1)), "counts")
    brackets = [upper] if upper == 1 or not log["matched"] else [upper - 1, upper]
    require(brackets == log["brackets"] and (log["matched"] or upper == 24), "brackets")
    masks = {s: list(random_masks(s)) for s in SEEDS}
    labels = {"plain": PLAIN, "dyadic": log["pilots"][2]["mask"]}
    seen, peaks = {}, {}
    elapsed = 0

    def trial(row, arm, seed=None, n=0):
        nonlocal elapsed
        require((row["arm"], row["seed"], row["draws"]) == (arm, seed, n), "pairing")
        choices = masks[seed][: n + 1] if seed else [labels[arm]]
        require(choices == row["candidates"] and len(choices) == len(row["scores"]), "choice set")
        for s, v in zip(choices, row["scores"]):
            require(len(s) == 128 and set(s) <= set("+-") and isfinite(v) and v >= 0, "score")
            require(seen.setdefault(s, v) == v, "calibration drift")
        j = row["scores"].index(min(row["scores"]))
        require(row["winner"] == j and row["mask"] == choices[j], "winner")
        require((row["group_count"], row["crest_limit"]) == (18432, 31), "group count")
        require(peaks.setdefault(choices[j], row["crest_pass"]) == row["crest_pass"], "audit drift")

        costs = [row[k + "_ns"] for k in ("prepare", "construct", "score", "verify")]
        require(min(costs) > 0 and sum(costs) == row["total_ns"], "cost")
        elapsed += sum(costs)

    require(len(log["pilots"]) == 3 and len(log["plain"]) == 9, "controls")
    trial(log["pilots"][0], "plain")
    trial(log["pilots"][1], "search", SEEDS[0], 2)
    trial(log["pilots"][2], "dyadic")
    for row in log["plain"]:
        trial(row, "plain")
    clocks = {}
    for n in range(1, upper + 1):
        rows = trials[str(n)]
        require(len(rows) == 18, "pair coverage")
        for j, s in enumerate(SEEDS):
            pair = rows[2 * j : 2 * j + 2]
            a, b = pair if j % 2 == 0 else pair[::-1]
            trial(a, "dyadic")
            trial(b, "search", s, n)
            if n in brackets:
                labels[f"{n}/{s}"] = b["mask"]
        a, b = [median(r["total_ns"] for r in rows if r["arm"] == arm) for arm in ("dyadic", "search")]
        require((b > a) == (n == upper and log["matched"]), "crossover")
        clocks[n] = [a, b]
    require(elapsed <= log["experiment_ns"], "clock")
    return labels, dict(
        brackets=brackets,
        matched=log["matched"],
        medians=clocks,
        plain=median(r["total_ns"] for r in log["plain"]),
        dyadic_pass=peaks[labels["dyadic"]],
        unique_winners=len(set(labels.values())),
        failed_audits=[k for k, s in labels.items() if not peaks[s]],
    )


def stream(data, counts):
    checks = data["local"]
    require(len(checks) == len(counts) == 256, "local count")
    for cells, n in zip(checks, counts):
        require(len(cells) == 3, "domains")
        for v, r in zip(cells, n[1:]):
            require(isfinite(v) and v >= 0 and (r > 0 or v == 0), "local score")

    s = data["tokens"]
    require(len(s) == 5184 and all(isfinite(x) and x >= 0 for x in s), "routed scores")
    return list(map(Fraction, s))


def report(folder, kind):
    path = folder / f"moe-{kind}.json"
    data = folder / f"moe-{kind}.jsonl.gz"
    fit = json.loads(path.read_text())
    require(fit["kind"] == kind and fit["capture"] == digest(folder / "capture.json"), "capture")
    for name, value in fit["sources"].items():
        origin = HERE.parents[1] / "scripts" if name.startswith("replay_") else HERE
        require(digest(origin / name) == value, "changed source " + name)
    census = []
    for i in range(0, 256, 32):
        p = folder / f"expert{i}.json"
        require(fit["census"][p.name] == digest(p), "census")
        census += json.loads(p.read_text())["runs"]
    require([r["expert"] for r in census] == list(range(256)), "expert order")
    counts = [r["token_counts"] for r in census]
    require(list(map(sum, zip(*counts))) == [4608, 13824, 13824, 13824], "routes")
    labels, cost = verify_fit(fit["bank"])
    with gzip.open(data, "rt") as stream_in:
        scores = json.load(stream_in)
    require(scores["fit"] == digest(path) and labels == scores["labels"], "freeze")
    require(set(labels.values()) == set(scores["a4"]), "A4 coverage")
    require(set(scores["w4"]) == set(TABLES), "W4A4 coverage")
    energy = stream(scores["reference"], counts)
    require(min(energy) > 0, "zero reference")

    def cells(values):
        v = stream(values, counts)
        result = {}
        for i, d in enumerate(DOMAINS):
            sl = slice(i * 1728, (i + 1) * 1728)
            result[d] = metrics(v[sl], energy[sl])
        return result

    empirical = {s: cells(v) for s, v in scores["a4"].items()}
    a4 = {}
    for domain in DOMAINS:
        selected = empirical[labels["dyadic"]][domain]
        pairs = {k: compare(selected, empirical[s][domain]) for k, s in labels.items() if k != "dyadic"}
        ok = all(selected[0]["gates"].values()) and all(all(v["gates"].values()) for v in pairs.values())
        a4[domain] = dict(
            passed=ok, absolute={k: empirical[s][domain][0] for k, s in labels.items()}, paired=pairs
        )

    w4 = {}
    for name in TABLES:
        header = scores["w4"][name]
        require(header["table"] == json.loads((folder / (name + ".json")).read_text())["info"], "table")
        arms = header["arms"]
        require(set(arms) == {"plain", "single", "selected"}, "arms")
        raw = {arm: cells(v) for arm, v in arms.items()}
        absolute = {arm: {d: r[0] for d, r in stats.items()} for arm, stats in raw.items()}
        paired = {d: compare(raw["selected"][d], raw["plain"][d]) for d in DOMAINS}
        changes = {}
        for i, r in enumerate(census):
            a, b = (arms[arm]["local"][i] for arm in ("selected", "plain"))
            if not r[kind]["tests"][name]["attempts"][-1]["mask"]:
                require(a == b, "unchanged expert drift")
                continue
            changes[i] = dict(
                tokens=counts[i],
                ratio=sum(a) / sum(b) if sum(b) else None,
                domain_ratio=[x / y if y else None for x, y in zip(a, b)],
            )
        w4[name] = dict(absolute=absolute, vs_plain=paired, changes=changes)
    return printable(
        dict(
            fit=digest(path),
            scores=digest(data),
            cost=cost,
            a4=a4,
            w4=w4,
            passed=cost["matched"] and cost["dyadic_pass"] and all(v["passed"] for v in a4.values()),
        )
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE / "evidence")
    p.add_argument("--json", action="store_true")
    args = p.parse_args()
    reports = {k: report(args.data, k) for k in KINDS}
    if args.json:
        print(json.dumps(reports, allow_nan=False, indent=2))
        return
    for k, r in reports.items():
        print(k, "routed A4", "PASS" if r["passed"] else "FAIL", r["cost"])
        for domain, v in r["a4"].items():
            a = v["absolute"]["dyadic"]
            failures = {k: [g for g, f in q["gates"].items() if not f] for k, q in v["paired"].items()}
            print(
                domain,
                "NMSE%, p99%, max%",
                [round(100 * a[f], 5) for f in ("nmse", "p99", "maximum")],
                "SSE/plain",
                round(v["paired"]["plain"]["sse_ratio"], 5),
                "failures",
                {m: y for m, y in failures.items() if y},
            )
        for name, w in r["w4"].items():
            print(
                name,
                "W4A4 SSE/plain",
                {d: round(v["sse_ratio"], 6) for d, v in w["vs_plain"].items()},
                "changed experts",
                {
                    e: round(v["ratio"], 4) if v["ratio"] is not None else None
                    for e, v in w["changes"].items()
                },
            )


if __name__ == "__main__":
    main()
