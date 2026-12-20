"""Recompute the frozen H2 gates from the archived token scores, with the standard library."""
import argparse
import gzip
from hashlib import sha256
import json
from math import ceil, fsum, inf, isfinite, log
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / "scripts"
BANKS = {"mlp": (1, 3), "attention": (0, 2)}
SEEDS = [104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081]
DOMAINS = {"prose": 576, "code": 637}
PLAIN = "+" * 128
ROWS = 12
CAL = 48 * ROWS
TEST = sum(DOMAINS.values()) * ROWS
PHASES = ["prepare_ns", "construct_ns", "score_ns", "verify_ns"]
PLAN = "aad9a2693413dd5f945d3423897332fa7902aa00dbe498318dc2b5da2f1d44fd"
CAPTURE = "f9321a49b32885bb2ffd0f3b551a7286c8d926a852e8027d6902ed70cb888da3"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(2**20), b""):
            h.update(buf)
    return h.hexdigest()


def inputs():
    meta = json.loads((HERE / "capture.json").read_text())
    fit = json.loads((HERE / "fit.json").read_text())
    require(digest(HERE / "capture.json") == CAPTURE == fit["capture"], "capture pin")
    require(meta["sources"]["plan.md"] == PLAN == fit["sources"]["plan.md"], "plan")
    for stamp in (meta, fit):
        for name, expected in stamp["sources"].items():
            path = (SCRIPTS if name.startswith(("capture_hadamard_", "replay_")) else HERE) / name
            require(digest(path) == expected, name)
    require(meta["smoke"] is False and meta["rows_per_parent"] == ROWS, "window size")
    parents = meta["parents"]
    counts = [("cal", x, 24) for x in DOMAINS] + [("test", x, n) for x, n in DOMAINS.items()]
    require([(s, d) for s, d, _, _ in parents] ==
            [(s, d) for s, d, n in counts for _ in range(n)], "parent order")
    for j in (2, 3):
        require(len({row[j] for row in parents}) == len(parents), "repeated parent or token input")
    require(meta["pools"] == {"code": 662, "prose": 600}, "parent pools")
    require(meta["projections"] == [f"model.layers.{layer}.{proj}" for layer in (12, 4)
                                    for proj in ("self_attn.o_proj", "mlp.down_proj")], "projections")
    for i, width in enumerate((1536, 8960, 1536, 8960)):
        for kind, n in (("w", 1536), ("cal", CAL), ("test", TEST)):
            require(meta["arrays"][f"{kind}{i}"]["shape"] == [n, width], "array shape")
    require(fit["seeds"] == SEEDS and fit["width"] == 128 and fit["alpha"] == 0.9, "protocol")
    require(set(fit["banks"]) == set(BANKS), "bank coverage")
    require(all(fit[k] == meta[k] for k in ("python", "numpy")), "environment")
    return meta, fit


def timing(runs):
    times = [r["total_ns"] for r in runs]
    return dict(median_ms=median(times)/1e6, range_ms=[min(times)/1e6, max(times)/1e6],
                phase_medians_ms=[median(r[k] for r in runs)/1e6 for k in PHASES])


def calibration(name, bank):
    sites = BANKS[name]
    groups = 2 * CAL * (70 if name == "mlp" else 12)
    limit = ceil(2 * log(2 * groups * 128))
    require(bank["sites"] == list(sites) and bank["setup_ns"] > 0, "site order")
    brackets = bank["brackets"]
    require(brackets == [1] or (len(brackets) == 2 and brackets[0] >= 1
            and brackets[0] + 1 == brackets[1]), "not adjacent brackets")
    observed = {}
    elapsed = bank["setup_ns"]

    def check(r, arm, seed=None, n=0):
        nonlocal elapsed
        require((r["arm"], r["seed"], r["draws"]) == (arm, seed, n), "arm/seed budget")
        require(r["crest_limit"] == limit and r["group_count"] == groups, "crest geometry")
        require(type(r["crest_pass"]) is bool, "missing crest decision")
        scores = r["scores"]
        require(len(scores) == 1+n and all(isfinite(x) and x >= 0 for x in scores), "scores")
        require(r["winner"] == scores.index(min(scores)), "calibration winner")
        mask = r["mask"]
        require(len(mask) == 128 and set(mask) <= set("+-"), "mask")
        if arm != "dyadic":
            require(scores[0] == bank["plain"][0]["scores"][0], "different plain score")
            if r["winner"] == 0:
                require(mask == PLAIN, "plain mask")
        require(sum(r[k] for k in PHASES) == r["total_ns"] and min(r[k] for k in PHASES) > 0, "cost")
        elapsed += r["total_ns"]
        receipt = (mask, scores, r["crest_pass"])
        require(observed.setdefault((arm, seed, n), receipt) == receipt, "inconsistent repeated fit")

    require(len(bank["pilots"]) == 3 and len(bank["plain"]) == len(SEEDS), "fit coverage")
    for row, args in zip(bank["pilots"], [("plain",), ("search", SEEDS[0], 2), ("dyadic",)]):
        check(row, *args)
    for row in bank["plain"]:
        check(row, "plain")

    methods = {"dyadic": bank["pilots"][2]["mask"], "plain": PLAIN}
    clocks = {}
    for key, runs in bank["trials"].items():
        draws = int(key)
        require(len(runs) == 2 * len(SEEDS), "trial coverage")
        for i, seed in enumerate(SEEDS):
            a, b = runs[2*i:2*i+2]
            dyadic, search = (a, b) if i % 2 == 0 else (b, a)
            check(dyadic, "dyadic")
            check(search, "search", seed, draws)
            if draws in brackets:
                methods[f"{draws}/{seed}"] = search["mask"]
        arms = {x: [r for r in runs if r["arm"] == x] for x in ("dyadic", "search")}
        clocks[key] = {x: timing(rows) for x, rows in arms.items()}
        clocks[key]["search_crest_pass"] = sum(r["crest_pass"] for r in arms["search"])
        if draws in brackets:
            above = clocks[key]["search"]["median_ms"] > clocks[key]["dyadic"]["median_ms"]
            require(above == (draws == brackets[-1]), "unmatched cost bracket")
    require(set(map(str, brackets)) <= set(clocks), "missing bracket")
    if len(brackets) == 2:
        for seed in SEEDS:
            lo, hi = [observed["search", seed, n][1] for n in brackets]
            require(lo == hi[:-1], "inconsistent random prefix scores")
    require(elapsed <= bank["experiment_ns"], "experiment accounting")
    info = dict(setup_ms=bank["setup_ns"]/1e6, experiment_s=bank["experiment_ns"]/1e9,
                brackets=brackets, trials=clocks, plain=timing(bank["plain"]), groups=groups,
                crest_limit=limit, dyadic_crest=bank["pilots"][2]["crest_pass"],
                plain_crest=bank["pilots"][0]["crest_pass"], distinct_masks=len(set(methods.values())))
    return info, methods


def read_site(stream, site, masks):
    reference = []
    out = {s: [] for s in masks}
    for i in range(0, TEST, CAL):
        block = json.loads(next(stream))
        require(block["site"] == site and block["first"] == i, "missing or reordered block")
        require(set(block["sse"]) == masks, "unexpected or missing masks")
        count = min(CAL, TEST-i)
        for src, dst in [(block["reference"], reference)] + [(block["sse"][k], out[k]) for k in out]:
            require(len(src) == count and all(isfinite(x) and x >= 0 for x in src), "token receipt")
            dst.extend(src)
    return reference, out


def ratio(x, ref):
    return x / ref if ref else (inf if x else 0)


def metrics(scores, reference):
    n = len(scores)
    rel = [ratio(x, y) for x, y in zip(scores, reference)]
    doc = [fsum(scores[i:i+ROWS]) for i in range(0, n, ROWS)]
    total = fsum(scores)
    energy = fsum(reference)
    excess = sum(x > 0.03 * y for x, y in zip(scores, reference))
    p99 = sorted(rel)[(99*n+99)//100-1]
    peak = max(rel)
    return dict(sse=total, reference=energy, nmse=ratio(total, energy), p99=p99,
                maximum=peak, worst_token=rel.index(peak), above_3pct=excess), doc


def compare(our, other):
    a, x = our
    b, y = other
    count = sum(u > 1.10*v for u, v in zip(x, y))
    ratios = [ratio(u, v) for u, v in zip(x, y)]
    failures = []
    if a["sse"] > 1.01*b["sse"]:
        failures.append("SSE")
    if a["p99"] > 1.02*b["p99"]:
        failures.append("p99")
    if 20*count > len(x):
        failures.append("parents")
    return dict(sse_ratio=ratio(a["sse"], b["sse"]), p99_ratio=ratio(a["p99"], b["p99"]),
                parents_above_10pct=count, worst_parent_ratio=max(ratios),
                worst_parent=ratios.index(max(ratios)), failed=failures)


def cell(reference, scores, methods):
    by_mask = {s: metrics(vals, reference) for s, vals in scores.items()}
    dyadic = by_mask[methods["dyadic"]]
    a, docs = dyadic
    failed = []
    if a["sse"] > 0.015*a["reference"]:
        failed.append("NMSE")
    if a["p99"] > 0.02:
        failed.append("p99")
    if 1000*a["above_3pct"] > len(reference):
        failed.append("tokens")
    pairs = {k: compare(dyadic, by_mask[s]) for k, s in methods.items() if k != "dyadic"}
    return dict(tokens=len(reference), parents=len(docs), failed_absolute=failed,
                absolute={k: by_mask[s][0] for k, s in methods.items()}, paired=pairs,
                passed=not failed and not any(p["failed"] for p in pairs.values()))


def report():
    meta, fit = inputs()
    scores_path = HERE / "scores.jsonl.gz"
    results = {}
    with gzip.open(scores_path, "rb") as f:
        for name, sites in BANKS.items():
            costs, methods = calibration(name, fit["banks"][name])
            panels = {}
            for site in sites:
                reference, scores = read_site(f, site, set(methods.values()))
                start = 0
                layer = meta["projections"][site].split(".")[2]
                for domain, size in DOMAINS.items():
                    end = start+size*ROWS
                    panels[f"{layer}/{domain}"] = cell(reference[start:end],
                                                      {s: v[start:end] for s, v in scores.items()}, methods)
                    start = end
            passed = costs["dyadic_crest"] and all(p["passed"] for p in panels.values())
            results[name] = dict(costs=costs, cells=panels, passed=passed)
        require(not f.read(1), "trailing records")
    return dict(fit=digest(HERE / "fit.json"), scores=digest(scores_path), banks=results)


def brief(receipt):
    for name, bank in receipt["banks"].items():
        costs = bank["costs"]
        print(name, "PASS" if bank["passed"] else "FAIL", "brackets", costs["brackets"],
              "dyadic crest", costs["dyadic_crest"], "plain crest", costs["plain_crest"])
        for key, trial in costs["trials"].items():
            print(key, "dyadic, search ms", *(trial[a]["median_ms"] for a in ("dyadic", "search")),
                  "search crest passes", trial["search_crest_pass"])
        for key, panel in bank["cells"].items():
            a = panel["absolute"]["dyadic"]
            pairs = list(panel["paired"].values())
            print(key, "PASS" if panel["passed"] else "FAIL", "absolute failures", panel["failed_absolute"],
                  "NMSE, p99, max, >3%", *(a[k] for k in ("nmse", "p99", "maximum", "above_3pct")))
            for k in ("sse_ratio", "p99_ratio", "parents_above_10pct", "worst_parent_ratio"):
                who = max(panel["paired"], key=lambda x: panel["paired"][x][k])
                print("  ", k, panel["paired"][who][k], "against", who)
            print("   failing comparisons", sum(bool(p["failed"]) for p in pairs), "of", len(pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="show every reference and comparison")
    args = parser.parse_args()
    receipt = report()
    if args.json:
        print(json.dumps(receipt, indent=2, allow_nan=False))
    else:
        brief(receipt)
