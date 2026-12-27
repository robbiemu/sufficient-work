"""Check reported aggregates against the individual results, independently of the Gram replay."""
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from math import isclose
from pathlib import Path
from statistics import fmean

RESULTS = Path("artifacts/tc-followup/selection/results")


def read(name):
    path = RESULTS / name
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        return json.load(stream)


def check_values(got, saved):
    if isinstance(saved, dict):
        assert got.keys() == saved.keys()
        for key in got:
            check_values(got[key], saved[key])
    elif isinstance(saved, list):
        assert len(got) == len(saved)
        for a, b in zip(got, saved, strict=True):
            check_values(a, b)
    elif isinstance(saved, float):
        assert isclose(got, saved, abs_tol=1e-13, rel_tol=1e-13), (got, saved)
    else:
        assert got == saved


def summarize(rows):
    result = {"n": len(rows)}
    for field in ("tau", "cos", "overlap", "raw"):
        values = [r["targets"][field] for r in rows if r["targets"][field] is not None]
        result[field] = [min(values), fmean(values), max(values)] if values else []
    for method in ("kendall", "exact", "recall", "direction", "thinned"):
        gates = [r["decision"][method] for r in rows]
        result[method] = dict(good=sum(g["good"] for g in gates), approved=sum(g["approved"] for g in gates),
                              wrong=sum(g["approved"] and not g["good"] for g in gates),
                              fallback=sum(not g["approved"] for g in gates), full=sum(g["full"] for g in gates))
        if method != "kendall":
            result[method].update(expected_approved=float(sum(Fraction(g["probability"]) for g in gates)),
                                  expected_wrong=float(sum(Fraction(g["probability"]) for g in gates
                                                           if not g["good"])))
    return result


def main():
    requests = read("requests.json")
    attn = read("attention.json.gz")
    interventions = read("interventions.json.gz")
    overall, split, metrics = defaultdict(list), defaultdict(lambda: defaultdict(list)), defaultdict(list)
    for name, row in requests.items():
        panel, loss, query = name.split("-")
        group = loss+"-"+query
        overall[group].append(row)
        overall[panel[:-1]+"-"+group].append(row)
        fold = "held-" if int(panel[-1]) >= 2 else "development-"
        for proxy, measured in attn["requests"][name].items():
            split[fold+group][proxy].append(measured)
        metrics[group].append(interventions["rows"][name])
    check_values({k: summarize(v) for k, v in overall.items()}, read("summary.json"))
    check_values({k: {p: summarize(v) for p, v in methods.items()} for k, methods in split.items()},
                 read("attention-summary.json"))
    aggregate = {}
    for group, rows in metrics.items():
        aggregate[group] = {}
        for cell in sorted(set().union(*(set(r) for r in rows))):
            values = [r[cell] for r in rows if cell in r]
            output = {}
            for i, field in enumerate(interventions["fields"]):
                valid = [row[i] for row in values if row[i] is not None]
                target = {"tau": .5, "overlap": 12}.get(field.split("_")[-1], .8)
                output[field] = dict(total=len(values), valid=len(valid), hits=sum(x >= target for x in valid),
                                     mean=fmean(valid) if valid else None)
            aggregate[group][cell] = output
    check_values(aggregate, read("mechanism.json.gz"))
    print("verified", len(overall), "primary groups,", sum(map(len, split.values())),
          "attention groups and", sum(map(len, aggregate.values())), "mechanism/group tables")
    for subgroup, gates in sorted(split.items()):
        s = summarize(gates["attention45"])
        print(subgroup, "attention45 n/rank-good/Kendall-pass/recall-good/exact-good/direction-good/direction-pass",
              s["n"], s["kendall"]["good"], s["kendall"]["approved"], s["recall"]["good"],
              s["exact"]["good"], s["direction"]["good"], s["direction"]["approved"])
    for who in ("head", "full"):
        match = [r["controls"]["first_letter"][who] for r in overall["letter-single"]]
        print("single letter same-label winners", who, "min/mean/max", min(match), fmean(match), max(match))
    indices = [attn["groups"].index(g) for g in ("attn4", "attn5")]
    held = [v for k, v in attn["energy"].items() if int(k.split("-")[0][-1]) >= 2]
    for field in ("raw", "center"):
        shares = [sum(t[field][i] for i in indices) for t in held]
        print("held two attention groups", field, "energy-share min/mean/max",
              *(format(n, ".6f") for n in (min(shares), fmean(shares), max(shares))))
    print("PASS aggregate counts, denominators, probabilities and target statistics")


if __name__ == "__main__":
    assert __debug__
    main()
