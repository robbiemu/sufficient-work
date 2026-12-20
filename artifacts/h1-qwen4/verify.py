"""Lightweight checks of the archived receipts. No numerical packages or model files."""

from collections import Counter
import gzip
import json
import math
from pathlib import Path
from statistics import median

import full_product_check as both
import heldout_check as first
import mixture_check as mixture
from heldout_check import DOMAINS, digest, require

HERE = Path(__file__).resolve().parent
DATA = HERE / "evidence"
NAMES = (*both.TABLES, "aligned")
ARMS = ("bf16", "fp8")


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def binding(values, root=DATA):
    for k, pin in values.items():
        folder = HERE.parents[1] / "scripts" if k.startswith("replay_hadamard_") else root
        require(digest(folder / k) == pin, "changed file " + k)


def inventory():
    files = set()
    for line in (HERE / "checksums.sha256").read_text().splitlines():
        sha, rel = line.split("  ")
        require(rel not in files, "duplicate pin")
        require(digest(HERE / rel) == sha, rel)
        files.add(rel)
    actual = {str(p.relative_to(HERE)) for p in DATA.iterdir() if not p.name.startswith(".")}
    require(actual == {p for p in files if p.startswith("evidence/")}, "evidence inventory")
    print(len(files), "files match checksums.sha256")


def inputs():
    audit = read("prefixaudit")
    require(not audit["sample"] and not audit["parents"]["cross_window_16_token_overlaps"], "split")
    parents = []
    for prefix, n in zip(("", "extra_"), (480, 384)):
        meta, source = read(prefix + "capture"), read(prefix + "parents")
        receipt = audit["extra" if prefix else "capture"]
        require(meta["inputs_sha256"] == source["inputs_sha256"], "prefix inputs")
        require(meta["tensors_sha256"] == digest(DATA / "tensors.json"), "weights")
        require(meta["capture_py_sha256"] == digest(HERE / "capture.py"), "prefix code")
        for field in ("hidden", "shared", "normalized_top8"):
            require(receipt[f"exact_{field}_tokens"] == n * 12, "prefix replay")

        require(len(source["parents"]) == n, "split count")
        parents.extend(source["parents"])
    for k in ("parent", "normalized", "input_sha256"):
        require(len({r[k] for r in parents}) == 864, "repeated " + k)
    for name, value in audit["receipts"].items():
        prefix = "extra_" if name.startswith("extra") else ""
        require(value == digest(DATA / (prefix + Path(name).name)), "manifest pin")
    print("Prefix checks cover 864 windows and 10,368 positions")


def peak():
    pairs = []
    controls = read("controls")
    require(controls["forced"]["fallback"] and controls["forced"]["passed"], "forced fallback")
    require([r["failures"] for r in controls["boundary"]["attempts"]] == [1, 0], "boundary")
    audit = read("bankcheck")
    binding({"capture.json": audit["capture"]})
    counts = Counter()
    for key in NAMES:
        panel = read(key)
        binding(panel["sources"], HERE)
        require(digest(DATA / f"{key}.json") == audit[key]["evidence"], "table audit pin")
        require(panel["info"]["rank"] == controls["ranks"][key], "rank")
        require(panel["capture"] == audit["capture"], "capture pin")
        require(set(panel["banks"]) == {"cal", "one", *DOMAINS}, "known banks")
        for name, b in panel["banks"].items():
            run = b["selected"]
            expected = {"cal": 2624, "one": 2049}.get(name, 3776)
            require(run["m"] == expected and run["d"] == 512, "bank size")
            last = run["attempts"][-1]
            require(not run["fallback"] and run["passed"] and not last["failures"], "peak pass")
            pairs.append(("shared", name, key, len(run["attempts"]) - 1))
            require(last["peak"] + 512 <= run["limit"], "rounded bound")
            unrounded = b["products"]["selected"]
            v = max(unrounded["peak_x"], unrounded["peak_w"])
            require(v <= math.sqrt(2 * math.log(4 * 512 * expected)), "unrounded bound")

            record = audit[key]["checks"][name]
            require(not b["above_cal_limit"] and record["frozen_misses"] == 0, "frozen transfer")
            require(abs(v - record["selected_peak"]) < 1e-11, "replayed crest")
            require(max(z["rel_l2"] for z in b["products"].values()) < 1e-11, "application")
            counts["plain" if len(run["attempts"]) == 1 else "repaired"] += 1
            counts["draws_passing"] += b["random"]["passed"]
        require(all(z["selected"]["passed"] for z in panel["activations"].values()), "activation probes")
        timing = panel["timing"]
        medians = timing["median_ns"]
        for k in medians:
            times = [r["total_ns"] for rnd in timing["trials"] for r in rnd if r["method"] == k]
            require(
                len(times) == 5 and median(times) == medians[k] == audit[key]["warm_median_ns"][k],
                "clock",
            )
        require(medians["packed"] < medians["greedy"] or key == "aligned", "first plan")
        print(key, "warm ms", {k: round(ns / 1e6, 3) for k, ns in medians.items()})
    require(counts == dict(plain=15, repaired=5, draws_passing=20), "known banks")
    print("Shared 512-wide table–bank pairs", dict(counts))
    return pairs


def route():
    pairs = []
    check = read("routeaudit")
    wide = read("wideaudit")
    binding({key + ".py": wide[key] for key in ("check_routed", "check_banks")}, HERE)
    binding(wide["inputs"])
    binding({key: value["receipt"] for key, value in wide["results"].items()})
    require(
        len(wide["results"]) == 4 and all(r["passed"] for r in wide["results"].values()), "wide audit"
    )
    binding(check["receipts"])
    binding(check["inputs"])
    binding({"check_banks.py": check["check_banks"]}, HERE)
    allrows = []
    for start in range(0, 256, 32):
        page = read("expert" + str(start))
        binding(page["sources"], HERE)
        require(page["inputs"] == check["inputs"] and page["max_router_delta"] == 0, "routing")
        allrows += page["runs"]
    require([row["expert"] for row in allrows] == list(range(256)), "expert coverage")
    require(
        [i for i, r in enumerate(allrows) if not r["token_counts"][0]] == check["weight_only"],
        "exposure",
    )

    total = Counter()
    for kind in ARMS:
        for name in mixture.TABLES:
            counted = Counter()
            for r in allrows:
                rec = r[kind]["tests"][name]
                attempts = rec["attempts"]
                m = 2048 + r["token_counts"][0]
                group = "weight-only" if m == 2048 else "routed joint"
                pairs.append((group, r[kind]["bank"], name, len(attempts) - 1))
                require(rec["peak"] <= math.sqrt(2 * math.log(4 * m * 512)), "routed limit")
                require(attempts[-1]["peak"] + 512 <= rec["limit"], "routed certificate")
                require(len(attempts) <= 2 and not rec["fallback"], "routed repair")
                require(all(i >= m - 2048 for i in attempts[-1]["active"]), "weight repairs only")
                counted.update(
                    banks=1,
                    attempts=len(attempts),
                    repairs=len(attempts) - 1,
                    initial_raw_misses=rec["initial_raw_misses"],
                    final_rejected=attempts[-1]["failures"],
                    later=sum(r["token_counts"][1:]),
                    later_raw_misses=rec["later_misses"],
                )
            expected = check["results"][kind][name]["counts"]
            require(all(expected[k] == v for k, v in counted.items()), "routed audit")
            require(not expected["later_rejected"] and counted["later"] == 41472, "later exposure")
            total.update(counted)
        for name in mixture.TABLES:
            run = read(f"wide-{kind}-{name}")
            binding(run["sources"], HERE)
            binding(run["inputs"])
            require(run["shape"] == [8193, 2048] and len(set(run["ids"])) == 8, "gate/up geometry")
            require(run["packed"]["attempts"] == run["dense"]["attempts"], "wide checks")
            pairs.append(("wide", run["bank"], name, len(run["packed"]["attempts"]) - 1))
            require(
                run["packed"]["passed"] and run["peak2"] <= run["limit2"] and run["relative_l2"] < 1e-11,
                "gate/up",
            )
    require(
        total["banks"] == 1024 and total["initial_raw_misses"] == 17 and total["repairs"] == 18,
        "route counts",
    )
    require(not total["later_raw_misses"] and not total["final_rejected"], "route misses")
    return pairs


def qwen_counts():
    # Shared banks are identified by input panel. Routed and wide runs store bank digests.
    pairs = peak() + route()
    require(len({(g, b, t) for g, b, t, _ in pairs}) == len(pairs), "duplicate table–bank pair")
    expected = {
        "shared": (5, 20, 5),
        "routed joint": (484, 968, 18),
        "weight-only": (28, 56, 0),
        "wide": (2, 4, 0),
    }
    require({g for g, *_ in pairs} == set(expected), "projection groups")
    for group, counts in expected.items():
        subset = [(b, repairs) for g, b, _, repairs in pairs if g == group]
        actual = len({b for b, _ in subset}), len(subset), sum(n for _, n in subset)
        require(actual == counts, f"{group} banks, pairs and repairs")
    joint = sum(g != "weight-only" for g, *_ in pairs)
    print(f"Qwen4 passed {len(pairs)} table–bank pairs, {joint} joint and {len(pairs) - joint} weight-only.")


def benchmark():
    data = read("sao")
    audit = read("saoaudit")
    binding(audit["sources"], HERE)
    binding({"sao.json": audit["receipt"]})
    require(audit["passed"] == {"walsh": 199, "other": 199}, "benchmark replay")
    binding(data["sources"], HERE)
    require(len(data["runs"]) == 199 and len({r["stream"] for r in data["runs"]}) == 199, "benchmark")
    count = Counter()
    for row in data["runs"]:
        require(row["max_reference_relative_change"] < 5e-11, "reference drift")
        m, d, n = row["shape"]
        require(m + n >= d and d == row["d"], "size condition")
        limit2 = 2 * math.log(4 * (m + n) * d)
        require(abs(row["limit2"] - limit2) < 1e-11, "benchmark limit")
        if row["published"]["coherence"] > limit2:
            require(row["family"] == "sweep", "deterministic reference exceeded bound")
            count["single_draw_misses"] += 1
        require(set(row["measured"]) == {"walsh", "other"}, "tables")
        for t, a in row["measured"].items():
            log = a["run"]
            require(log["passed"] and a["coherence"] <= limit2 and a["error"] < 1e-10, "product")
            require(log["attempts"][-1]["peak"] + d <= log["params"]["limit"], "rounded decision")
            require(data["tables"][str(d)][t]["rank"] >= d.bit_length() - 1 + (t == "other"), "rank")
            count["passed"] += 1
            count["repairs"] += len(log["attempts"]) - 1
            if len(log["attempts"]) > 1:
                detail = audit["repairs"][row["stream"] + "/" + t]
                before, after = detail["attempts"]
                require(before["peak2"] > limit2 >= after["peak2"], "genuine violation")
                require(before["bad"] == before["missed"] == log["attempts"][0]["bad"], "repair")
    dense = [r for r in data["runs"] if r["family"] in ("general_gauge", "dense_diagonal")]
    for table in ("walsh", "other"):
        ratios = [r["measured"][table]["objective"] / r["baseline"]["objective"] for r in dense]
        require(len(ratios) == 100 and sum(x < 1 for x in ratios) == 1, "objective")
        print(
            "Dense square cases", table, "median objective / released routine", round(median(ratios), 6)
        )
    for k, v in data["timing"]["median_ns"].items():
        ts = [r["total_ns"] for g in data["timing"]["rounds"] for r in g if r["method"] == k]
        require(len(ts) == 8 and median(ts) == v, "benchmark timing")
    require(count == dict(passed=398, repairs=2, single_draw_misses=2), "benchmark counts")
    print("Published panel", dict(count))


def layers():
    audit = read("audit")
    fit = DATA / "fit.json"
    binding(
        {"capture.json": audit["capture"], "fit.json": audit["fit"], "scores.jsonl.gz": audit["scores"]}
    )

    masks, cost = first.verify_fit(read("fit"), DATA / "capture.json")
    require(cost["matched"] and cost["crest_pass"]["dyadic"] and audit["scores_verified"], "first fit")
    with gzip.open(DATA / "scores.jsonl.gz", "rt") as f:
        cells = {d: first.panel(f, 48 + 144 * i, d, masks, digest(fit)) for i, d in enumerate(DOMAINS)}
        require(not f.read(1), "excess scores")
    failures = [
        (d, k)
        for d, v in cells.items()
        for k, p in v["paired"].items()
        if k not in ("single", "identity") and not all(p["gates"].values())
    ]
    require(failures == [("news", "2/282661")], "first gate")
    require(all(all(v["absolute"]["dyadic"]["gates"].values()) for v in cells.values()), "absolute A4")
    print("Shared A4 failed comparisons", failures)
    for kind in ARMS:
        result = mixture.report(DATA, kind)
        receipt = read("audit-" + kind)
        binding(receipt["helpers"], HERE)
        require(result["fit"] == receipt["fit"] and result["scores"] == receipt["scores"], "routed fit")
        require([k for k, v in result["a4"].items() if not v["passed"]] == ["docs"], "routed verdict")

        changed = [r["ratio"] for w in result["w4"].values() for r in w["changes"].values()]
        require(
            len(changed) == 9 and sum(q < 1 for q in changed) == (5 if kind == "bf16" else 3),
            "local effects",
        )
        for w in result["w4"].values():
            require(all(abs(c["sse_ratio"] - 1) < 0.0014 for c in w["vs_plain"].values()), "routed SSE")
        ratio = result["a4"]["docs"]["paired"]["plain"]["p99_ratio"]
        require(ratio > 1.02, "tail failure")
        print("Routed A4 failed on docs", kind, "p99/plain", round(ratio, 6))


def transfer():
    original = read("seedaudit")
    binding({"check_banks.py": original["check_banks"]}, HERE)
    binding({"capture.json": original["capture"], "extra_capture.json": original["extra"]})
    audit = read("shiftaudit")
    binding(audit["helpers"], HERE)
    binding(
        {
            "shift_parents.json": audit["receipts"]["shift_data/parents.json"],
            "shift_capture.json": audit["receipts"]["shift/capture.json"],
        }
    )
    rows = [r for p in ("parents", "extra_parents", "shift_parents") for r in read(p)["parents"]]
    for k in ("parent", "normalized", "input_sha256"):
        require(len(rows) == len({r[k] for r in rows}) == 1248, "repeated document or window")
    require(audit["prefix"]["exact_shared_tokens"] == 4608, "shift prefix")
    require(audit["prediction_passed"], "two-table prediction")
    # Strict wins over plain, minimum parent saving, and domain range vs best matched search.
    post_hoc = {
        "walsh": (768, 9202, 19.36, 1.52, 5.84),
        "paley": (768, 9064, 9.85, 1.53, 3.18),
        "mixed": (694, 6407, -4.93, -7.71, -4.00),
    }
    for name in both.TABLES:
        good = name != "mixed"
        reduced, failures, wins = [], [], 0
        parents = tokens = 0
        least_parent, vs_best = [], []
        for shift, report in [(False, original[name]), (True, audit[name])]:
            log = both.report(DATA, name, shift=shift)
            require(log["fit"] == report["fit"] and log["archive"] == report["scores"], "W4A4 archive")
            require(log["passed"] == log["useful"] == report["passed"] == good, "W4A4 verdict")
            cost = log["cost"]
            require(cost["matched"] and cost["brackets"] == [7, 8] and cost["seeded_audit"], "W4A4 fit")
            for domain, v in log["cells"].items():
                test = report["cells"][domain]
                require(
                    v["passed"] == good and v["improved"] and test["strict_gain"], "transfer verdict"
                )
                require(
                    not v["misses"] and all(v["absolute"]["seeded"]["gates"].values()), "absolute checks"
                )
                require(
                    test["energy_checked"] == 1536 and not test["above_limit"], "transfer observations"
                )
                ratios = v["paired"]
                require(
                    math.isclose(ratios["plain"]["sse_ratio"], test["sse_vs_plain"], rel_tol=1e-11),
                    "plain ratio",
                )
                reduced.append(100 * (1 - ratios["plain"]["sse_ratio"]))
                parents += v["post_hoc"]["parent_wins"]
                tokens += v["post_hoc"]["token_wins"]
                least_parent.append(100 * (1 - ratios["plain"]["worst_parent_ratio"]))
                vs_best.append(v["post_hoc"]["savings_vs_best"])
                bad = {k for k, r in ratios.items() if not all(r["gates"].values())}
                require(bad == {label.split()[0] for label in test["failed"]}, "failed comparisons")
                failures.append(len(bad))
                wins += sum(r["sse_ratio"] < 1 for k, r in ratios.items() if k != "plain")
        require(failures == ([0] * 6 if good else [11, 8, 6, 8, 7, 3]), "search failures")
        require(wins == (108 if good else 56), "strict SSE wins")
        low, high = round(min(vs_best), 2), round(max(vs_best), 2)
        worst = round(min(least_parent), 2)
        require((parents, tokens, worst, low, high) == post_hoc[name], "post hoc W4A4 summary")
        print(
            "Frozen W4A4",
            name,
            "passed" if good else "failed",
            "SSE savings over plain (%)",
            round(min(reduced), 2),
            "to",
            round(max(reduced), 2),
            "lower SSE than",
            wins,
            "/ 108 search labels",
        )
        print(
            f"  {parents}/768 parents and {tokens}/9216 positions beat plain, "
            f"minimum parent saving {worst:.2f}%, vs best search by domain {low:.2f}% to {high:.2f}%."
        )


def main():
    inventory()
    checks = {
        "shiftaudit": "shift",
        "wideaudit": "wide",
        "bankcheck": "banks",
        "routeaudit": "routed",
        "audit": "outputs",
        "seedaudit": "seeded",
        "audit-bf16": "mixture",
        "audit-fp8": "mixture",
        "prefixaudit": "prefix",
    }
    for receipt, code in checks.items():
        binding({f"check_{code}.py": read(receipt)["checker"]}, HERE)
    for check in (inputs, qwen_counts, benchmark, layers, transfer):
        check()
    print("Archived results verified, including the negative outcomes.")


if __name__ == "__main__":
    main()
