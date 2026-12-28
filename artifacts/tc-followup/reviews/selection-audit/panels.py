"""Match first-query labels across the line and metric reports."""
import gzip
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]


def rows(name):
    with gzip.open(ROOT / "selection/results" / (name+"-report.json.gz"), "rt") as stream:
        return json.load(stream)


def main():
    lines, depth = rows("lines"), rows("depth")
    tasks = {}
    for model in ("70", "160"):
        svd = [r["energy"]["projected"]["svd"] for r in lines[model]["data"]]
        assert len(svd) == 4
        display = [f"{100*median(row[k][0] for row in svd):.2f}" for k in ("of_key", "of_full")]
        assert display == (["99.63", "76.20"] if model == "70" else ["99.73", "18.14"])
        print(model, "last two layers, median key and whole percentages", *display)
        for bank in depth[model].values():
            for panel, record in bank["rows"].items():
                tasks[model+"-"+panel] = record["queries"]["single"]["test"]
    path = json.loads((ROOT/"scales/path.json").read_bytes())
    balance = json.loads((ROOT/"scales/balance.json").read_bytes())
    assert len(tasks) == 32 and tasks.keys() == path["rows"].keys() == balance.keys()
    assert path["metrics"] == ["kendall", "recall", "exact", "centered", "raw"]
    ranking = [sum(r[k]["m"] <= 504 for r in tasks.values()) for k in ("head", "control", "all")]
    assert ranking == [3, 17, 32]
    all_lines = [r["all"] for r in tasks.values()]
    assert all((r["sub"] <= 48) == r["approved"] for r in all_lines)
    counts = [sum(r["overlap"] >= k for r in all_lines) for k in (12, 16)]
    counts.extend((sum(r["cos"] >= .8 for r in all_lines), sum(r["approved"] for r in all_lines)))
    assert counts == [32, 13, 29, 30]
    miss = [key for key, r in tasks.items() if r["all"]["approved"] and r["all"]["cos"] < .8]
    assert miss == ["160-common1"]
    r = tasks[miss[0]]["all"]
    print("Kendall head/control/all", ranking, "all hits/exact/centered/releases", counts)
    print("Released direction miss", miss[0], f"{r['raw']:.6f}", f"{r['cos']:.6f}")
    flags = {}
    for key, test in tasks.items():
        p = path["rows"][key]["single"]
        flags[key] = [p["initial"]]+[v[1] for v in p["events"]]
        for scale, proxy in (("1", "head"), ("16", "scale")):
            control = p["controls"][scale]
            assert test[proxy]["first"] == p["first"]
            assert test[proxy]["reference"] == control["reference"]
            assert test[proxy]["m"] == control["m"]
            assert abs(test[proxy]["cos"]-control["cos"]) < 1e-10
        assert any(f[0] == "1" for f in flags[key]) == (test["scale"]["m"] <= 504)
    sweep = [sum(any(f[0] == "1" for f in seq) for seq in flags.values())]
    sweep.extend(sum(op(f[3] == "1" for f in seq) for seq in flags.values()) for op in (any, all))
    sweep.extend(sum(v["single"]["layer"]["flags"][k] == "1" for v in balance.values()) for k in (0, 3))
    assert sweep == [17, 14, 1, 18, 14]
    print("Readout, Kendall possible, centered possible/always, layerwise Kendall/centered", sweep)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
