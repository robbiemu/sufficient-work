"""Standard-library reaggregation for either frozen full-product panel."""

import argparse
from fractions import Fraction
import gzip
import json
from math import isfinite
from pathlib import Path
from statistics import median

from heldout_check import DOMAINS, SEEDS, compare, digest, metrics, printable, require

HERE = Path(__file__).resolve().parent
TABLES = ("walsh", "paley", "mixed")


def stamp(src):
    for key, value in src.items():
        path = HERE / key if key != "replay_hadamard_practical.py" else HERE.parents[1] / "scripts" / key
        require(path.is_file() and digest(path) == value, "changed source " + key)


def calibration(bank):
    plain = "+" * 512
    det = bank["pilots"][2]
    clocks = {}
    labels = {"plain": plain, "seeded": det["mask"]}
    signs = set()
    parts = 0

    def trial(run, arm, n=0, seed=None):
        nonlocal parts
        require((run["arm"], run["draws"], run["seed"]) == (arm, n, seed), "cost pairing")
        scores = run["scores"]
        require(
            len(scores) == n + 1 and all(isfinite(v) and v >= 0 for v in scores), "calibration scores"
        )
        require(scores.index(min(scores)) == run["winner"], "not the minimum")
        s = run["mask"]
        require(len(s) == 512 and set(s) <= set("+-"), "bad mask")
        if arm == "seeded":
            require(
                s == det["mask"] and run["history"] == det["history"] and 1 <= len(run["history"]) <= 5,
                "seeded path",
            )
            require(run["history"][0]["active"] == list(range(0, 576, 96)), "starting rows")
            last = run["history"][-1]
            require(
                last["failures"] == 0 and last["peak"] == run["peak"] and last["signs"] == s,
                "seeded audit",
            )
        else:
            require(not run["history"] and (run["winner"] != 0 or s == plain), "search mask")
        times = [run[k + "_ns"] for k in ("prep", "selection", "scoring", "final_check")]
        require(min(times) > 0 and sum(times) == run["total_ns"], "cost sum")
        parts += sum(times)

    for r, (arm, n, seed) in zip(
        bank["pilots"], [("plain", 0, None), ("search", 2, SEEDS[0]), ("seeded", 0, None)], strict=True
    ):
        trial(r, arm, n, seed)
    require(len(bank["plain"]) == len(SEEDS), "plain trial count")
    for r in bank["plain"]:
        trial(r, "plain")
    a = bank["brackets"]
    require(a in ([1], [24]) or (len(a) == 2 and a[1] == a[0] + 1), "timing brackets")
    for count, runs in bank["trials"].items():
        n = int(count)
        require(1 <= n <= 24 and len(runs) == 2 * len(SEEDS), "trial coverage")
        for i, seed in enumerate(SEEDS):
            pair = runs[2 * i : 2 * i + 2]
            d, s = pair if i % 2 == 0 else pair[::-1]
            trial(d, "seeded")
            trial(s, "search", n, seed)
            if n in a:
                labels[f"{n}/{seed}"] = s["mask"]
                signs.add(s["mask"])
        clocks[n] = [median(r["total_ns"] for r in runs if r["arm"] == k) for k in ("seeded", "search")]
    require(parts + bank["setup_ns"] <= bank["experiment_ns"], "fit elapsed time")
    for n in a:
        require((clocks[n][1] >= clocks[n][0]) == (n == a[-1] and a != [24]), "brackets do not straddle")
    require(bank["matched"] == (a != [24]), "budget")
    return labels, dict(
        matched=bank["matched"],
        seeded_audit=det["passed"],
        brackets=a,
        median_ns=clocks,
        plain_ns=median(r["total_ns"] for r in bank["plain"]),
        unique_random_winners=len(signs),
        queries=len(det["history"]),
    )


def cell(row, labels):
    require(set(row["labels"]) == set(labels) | {"single"}, "label coverage")
    require(all(row["labels"][k] == s for k, s in labels.items()), "frozen masks")
    require(set(row["sse"]) == set(row["labels"].values()), "missing or extra masks")

    def values(v):
        require(len(v) == 1536 and all(isfinite(x) and x >= 0 for x in v), "bad score stream")
        return list(map(Fraction, v))

    ref = values(row["reference"])
    require(min(ref) > 0, "zero output")
    raw = {m: metrics(values(v), ref) for m, v in row["sse"].items()}
    a = raw[labels["seeded"]]
    absdata = {k: raw[s][0] for k, s in row["labels"].items()}
    pairs = {k: compare(a, raw[s]) for k, s in labels.items() if k != "seeded"}
    passed = all(a[0]["gates"].values()) and all(all(x["gates"].values()) for x in pairs.values())
    better = a[0]["sse"] < absdata["plain"]["sse"]

    # Post hoc only. The 18 budgeted winners exclude the separate single-draw control.
    ours, plain = (row["sse"][labels[k]] for k in ("seeded", "plain"))
    best = min(absdata[k]["sse"] for k in labels if k not in ("seeded", "plain"))
    require(best > 0, "zero search SSE")
    post_hoc = dict(
        parent_wins=sum(x < y for x, y in zip(a[1], raw[labels["plain"]][1], strict=True)),
        token_wins=sum(x < y for x, y in zip(ours, plain, strict=True)),
        savings_vs_best=100 * (1 - a[0]["sse"] / best),
    )
    return printable(
        dict(
            absolute=absdata,
            paired=pairs,
            post_hoc=post_hoc,
            passed=passed,
            improved=better,
            peak=row["peak"],
            misses=len(row["above_limit"]),
        )
    )


def report(folder, table, shift=False):
    fit = folder / (table + "-fit.json")
    archive = folder / (("shift-" if shift else "") + table + "-scores.jsonl.gz")
    header = json.loads(fit.read_text())
    require(
        header["name"] == table and header["capture"] == digest(folder / "capture.json"), "fit source"
    )
    require(
        header["table"] == json.loads((folder / (table + ".json")).read_text())["info"], "table identity"
    )
    require(header["seeds"] == SEEDS, "seeds")
    stamp(header["sources"])
    labels, cost = calibration(header["calibration"])
    fit_hash = digest(fit)
    test_hash = digest(folder / ("shift_capture.json" if shift else "extra_capture.json"))
    cells = {}
    with gzip.open(archive, "rt") as f:
        for domain in ("manual", "python", "headers") if shift else DOMAINS:
            row = json.loads(next(f))
            if shift:
                require(row["parents"] == digest(folder / "shift_parents.json"), "parent pin")
            require(
                (row["domain"], row["fit"], row["extra"]) == (domain, fit_hash, test_hash), "score pin"
            )
            cells[domain] = cell(row, labels)
        require(not f.read(1), "extra domain")
    passed = cost["matched"] and cost["seeded_audit"] and all(c["passed"] for c in cells.values())
    return dict(
        passed=passed,
        useful=passed and all(c["improved"] for c in cells.values()),
        cells=cells,
        cost=cost,
        fit=fit_hash,
        archive=digest(archive),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "evidence")
    parser.add_argument("--json", action="store_true")
    parser.add_argument(
        "--shift", action="store_true", help="test the same fits on three more file types"
    )
    args = parser.parse_args()
    results = {key: report(args.data, key, args.shift) for key in TABLES}
    if args.json:
        print(json.dumps(results, indent=2, allow_nan=False))
        return
    for name, t in results.items():
        c = t["cost"]
        print(
            name,
            "brackets (seeded / search ms)",
            {n: [round(v / 1e6, 2) for v in c["median_ns"][n]] for n in c["brackets"]},
            "plain",
            round(c["plain_ns"] / 1e6, 2),
            "cert queries",
            c["queries"],
            "distinct search winners",
            c["unique_random_winners"],
        )
        for domain, p in t["cells"].items():
            a = p["absolute"]["seeded"]
            failed = {
                k: [key for key, ok in r["gates"].items() if not ok] for k, r in p["paired"].items()
            }
            print(
                domain,
                "PASS" if p["passed"] else "FAIL",
                "NMSE%, p99%, max%",
                [round(100 * a[k], 5) for k in ("nmse", "p99", "maximum")],
                "SSE / plain",
                round(p["paired"]["plain"]["sse_ratio"], 5),
                "failures",
                {k: f for k, f in failed.items() if f},
            )
    if args.shift:
        print(
            "Two-table prediction",
            "PASS" if all(results[t]["useful"] for t in ("walsh", "paley")) else "FAIL",
        )
    print("All three tables", "PASS" if all(t["useful"] for t in results.values()) else "FAIL")


if __name__ == "__main__":
    main()
