"""Retabulate the saved selection summaries. No model, retiming or new draws."""
from collections import Counter
from gzip import decompress
from json import loads
from math import isclose
from pathlib import Path

X = Path(__file__).resolve().parents[1]
R = X / "selection" / "results"
N = X.parent / "tc-overnight" / "reports"
MODELS = ("70", "160")
QUERIES = ("single", "average")
METHODS = ("head", "attention", "suffix", "chosen")


def read(stem, directory=R):
    return loads((directory / (stem + ".json")).read_bytes())


def passes(v):
    assert v["perfect"] == (v["overlap"] == 16)
    assert 0 <= v["m"] <= 2016 and v["tau"] == 1 - v["m"] / 1008
    return (v["m"] <= 504, v["overlap"] >= 12, v["perfect"],
            *(v[k] is not None and v[k] >= .8 for k in ("cos", "raw")))


def counts(rows, miss=False):
    return "/".join(str(sum(passes(t)[i] != miss for t in rows)) for i in range(5))


def tabulate(label, rows):
    # rows contains (name, target, observed discordances, original-threshold pass)
    tried = [t for _, t, k, _ in rows if k is not None]
    assert all(ok == (k is not None and k <= 48) for _, _, k, ok in rows)
    assert all(k is None or 0 <= k <= min(t["m"], 496) for _, t, k, _ in rows)
    original = [t for _, t, _, ok in rows if ok]
    extra = [(i, t, k) for i, t, k, _ in rows if k is not None and 48 < k <= 51]
    later = original + [t for _, t, _ in extra]
    n = len(rows)
    def stats(a):
        return f"{len(a):2} {n-len(a):2} {64*n-32*len(a):4} {counts(a, True):>14}"
    print(f"{label:31} {n:2} {n-len(tried):2} {counts(tried):>14}", stats(original), stats(later))
    for i, t, k in extra:
        print(f"  + {i} sample={k} total={t['m']} hits={t['overlap']} centered={t['cos']:.6f}")


def original():
    q = read("selection", N)
    saved = read("energy-qwen")["rows"]["single"]
    rows = []
    for r in q["rows"]["final"]:
        name = f"final-{r['idx']:02}"
        s = r["ranking"]
        v = dict(m=s["inversions"], tau=s["tau"], overlap=s["overlap"],
                 perfect=s["exact_set"], cos=r["centered"], raw=r["raw"])
        assert passes(v) == passes(saved[name]["methods"]["head"]["target"])
        u = r["gates"]["uniform"]
        rows.append((name, v, u["discordant"], u["approve"]))
    tabulate("Qwen final original head", rows)


def panels():
    for name in ("energy-qwen", "energy-primary", "energy-70", "energy-160",
                 "fresh-70", "fresh-160"):
        d = read(name)
        for q in QUERIES:
            bank = d["rows"][q]
            sizes = Counter(r["info"]["selected_depth"] for r in bank.values())
            print(name, q, "chosen depth frequencies", dict(sorted(sizes.items())))
            for method in METHODS:
                rows = []
                for i, r in bank.items():
                    u = r["methods"][method]
                    t = u["target"]
                    assert len(set(u["selected"])) == len(set(u["reference"])) == 16
                    assert len(set(u["selected"]) & set(u["reference"])) == t["overlap"]
                    assert (u["inversions"] is None) == (u["pre"] is not None)
                    assert u["pre"] is None or method == "chosen" and u["pre"] == "query"
                    rows.append((i, t, u["inversions"], u["pilot"]))
                tabulate(f"{name} {q} {method}", rows)
                if name == "energy-primary" and method in ("attention", "head"):
                    held = [w for w in rows if int(w[0].split("-")[0][-1]) >= 2]
                    assert len(held) == 48
                    tabulate(f"  held 2-7 {q} {method}", held)


def derived():
    d = loads(decompress((R / "depth-report.json.gz").read_bytes()))
    for q in QUERIES:
        for method in ("head", "control", "last2", "all", "choice"):
            rows = []
            for model in MODELS:
                for bank in ("transfer", "fresh"):
                    for i, r in d[model][bank]["rows"].items():
                        v = r["queries"][q]["test"][method]
                        rows.append((model+"-"+i, v, v["sub"] if v["pilot"] else None, v["approved"]))
            assert len(rows) == 32
            tabulate(f"key lines {q} {method}", rows)
            if method == "all":
                for i, v, _, ok in rows:
                    if not passes(v)[3]:
                        print(f"  centered miss {i} cosine={v['cos']:.6f} released={int(ok)}")


def other_gates():
    """Separate stratified checks. Each has its own attempted target."""
    def show(label, groups):
        for k in ("recall", "exact", "direction", "thinned"):
            sums = [sum(g[k][a] for g in groups) for a in ("good", "approved", "wrong", "fallback", "full")]
            n = sum(g["n"] for g in groups)
            b = dict(recall=31, exact=62, direction=62, thinned=32)[k]
            assert sums[1]+sums[3] == n and sums[4] == 64*n-(64-b)*sums[1]
            print(f"{label:27} {k:10} {n:2}", *sums)
    for q in QUERIES:
        show("primary "+q+" head", [read("summary")[k+"-"+q] for k in ("letter", "text")])
        show("held "+q+" attention", [read("attention-summary")["held-"+k+"-"+q]["attention45"]
                                    for k in ("letter", "text")])
        for model in MODELS:
            d = read("transfer-"+model)["summary"]["all"][q]
            for m in METHODS[:3]:
                show(model+" "+q+" "+m, [d[m]])
            z = d["adaptive"]
            print(model, q, "adaptive", z["count"], "wrong", z["wrong"], "full", z["full"])


def clocks():
    def show(label, seconds, n, passed, full=None):
        for k, t in seconds.items():
            if k != "full":
                assert 0 <= passed[k] <= n
                paid = 64*n-32*passed[k]
                if full is not None:
                    assert paid == full[k]
                print(f"{label:14} {k:9} {n:2} {passed[k]:2} {paid:4} "
                      f"{seconds['full']:10.6f} {t:10.6f} {100*(1-t/seconds['full']):+.2f}%")
    q = read("timing", N)["rows"]
    seconds = {k:sum(r["elapsed"] for r in q if r["name"] == k) for k in ("full", "uniform")}
    pilot = [r for r in q if r["name"] == "uniform"]
    assert len(pilot) == 16 and len({r["idx"] for r in pilot}) == 8
    show("Qwen audit", seconds, len(pilot), {"uniform":sum(r["using"] == "head" for r in pilot)},
         {"uniform":sum(r["physical"]["full_evaluations"]-1 for r in pilot)})
    for stem in ("clocks", "proxy-clocks"):
        data = read(stem)
        w = data["totals"]["both-both"]
        sec = {k:w["seconds"][k] for k in ("full", "kendall")}
        rows = [r for r in data["rows"] if r["rotation"] and r["policy"] in sec]
        for k in sec:
            assert isclose(sum(r["seconds"] for r in rows if r["policy"] == k), sec[k])
        show(stem, sec, w["n"], {"kendall":sum(bool(r["approved"]) for r in rows)})
        if stem == "clocks":
            print("  other resident seconds", {k:round(v, 6) for k,v in w["seconds"].items() if k not in sec})
    for model in MODELS:
        w = read("transfer-"+model)["clocks"]["all"]
        show("transfer "+model, {k:r["seconds"] for k,r in w.items()}, w["full"]["n"],
             {k:r["n"]-r["depths"].get("full", 0) for k,r in w.items()})
        w = read("fresh-"+model)["clocks"]["all"]
        show("fresh "+model, {k:w[k]["seconds"] for k in ("policy", "full")},
             w["n"], {"policy":w["approved"]}, {"policy":w["policy"]["full"]})
    bank = read("selection", N)
    print("Qwen audit plus final, direct full, ratio",
          *[round(x, 6) for x in (bank["bank"]["direction"]["audit_and_final_seconds"],
                                 bank["full_52_seconds"], bank["bank"]["direction"]["audit_and_final_vs_full"])])


if __name__ == "__main__":
    assert __debug__
    print("Five endpoints in order: Kendall, recall, exact, centered, raw.")
    print("All counts. N, direct before pilot, good among tried. Then for cutoff 48 and 51")
    print("each: released, all refused, full candidates incl fallback, misses among releases.")
    original()
    panels()
    derived()
    print("Stratified policies. N, good, released, wrong, refused, full candidates.")
    other_gates()
    print("Resident ranking. Calls, released, full candidates, direct s, method s, fraction saved.")
    clocks()
