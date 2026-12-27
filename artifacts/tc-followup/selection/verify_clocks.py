"""Cross-check measured decisions against independently assembled all-pairs metrics."""
import argparse
from collections import defaultdict
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import policy as p
from attention import indices
from evaluate import emit, poll


def verify(rec, g, draw, alternative=False):
    measured = rec["measurement"]
    full = p.score(g.sum(0), "single")
    proxy = g[indices("attention45")].sum(0) if alternative else g[0]
    head = p.score(proxy, "single")
    h, f = p.order(head), p.order(full)
    method = measured["policy"]
    diag = {}
    for metric, z in (("head", head), ("full", full)):
        subset = {int(i): v for i, v in measured[metric].items()}
        assert p.order(subset, subset) == p.order(z, subset)
        diag[metric] = max((abs(v-z[i]) for i, v in subset.items()), default=0.0)
    if method in ("full", "head"):
        assert measured["approved"] is None and measured["probe"] == []
        assert measured["result"] == (f if method == "full" else h)
        assert len(measured[method]) == 64
        assert len(measured["head" if method == "full" else "full"]) == 0
    else:
        selected = p.probes(method, draw, h)
        w = p.vector(h)
        visible = bool(w @ proxy[:64, :64] @ w > 0)
        if method == "direction":
            assert measured["visible"] == visible
        ref = p.gate(method, selected, full, head, draw, visible)
        assert ref == measured["approved"] and selected == measured["probe"]
        assert measured["result"] == (h if ref else f)
        probes = set(selected)
        for k, rows in (("head", probes if method == "kendall" and not ref else set(range(64))),
                        ("full", probes if ref else set(range(64)))):
            assert {int(i) for i in measured[k]} == rows
    assert max(diag.values()) < 1e-8
    return max(diag.values())


def check(files, folder, draw, rotation, alternative, offset=0):
    tasks = (p.tasks(4)[16:] if alternative else p.tasks(2)) if rotation else [
        ("dev0", l) for l in p.LOSSES]
    rows = []
    for j, (key, loss) in enumerate(tasks):
        poll()
        path = folder/f"{key}-{loss}.json.gz"
        base, g = p.read(path)
        assert base["key"] == key and base["loss"] == loss
        name = key+"-"+loss+"-single"
        methods = ["full", "head", "kendall"] if alternative else list(p.METHODS)
        k = j % len(methods)
        methods = methods[k:]+methods[:k]
        if rotation == 2:
            methods.reverse()
        for method in methods:
            item = files / f"{rotation}-{j+offset:02}-{method}.json"
            rec = json.loads(item.read_bytes())
            assert rec["name"] == name and rec["order"] == methods and rec["rotation"] == rotation
            assert rec["measurement"]["policy"] == method
            err = verify(rec, g, draw[name], alternative)
            m = rec["measurement"]
            rows.append(dict(name=name, policy=method, max_abs_key_diff=err, seconds=m["seconds"],
                             draw_s=m["draw_s"], approved=m["approved"], rotation=rotation,
                             peak_kib=m["peak_kib"], sha256=sha256(item.read_bytes()).hexdigest()))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("draws", type=Path)
    ap.add_argument("files", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--alternative", action="store_true")
    ap.add_argument("--rotations", nargs="+", type=int, default=[0, 1, 2])
    a = ap.parse_args()
    draw = json.loads(a.draws.read_bytes())
    rows = []
    for r in a.rotations:
        rows.extend(check(a.files, a.folder, draw, r, a.alternative))
    totals = {}
    for subset in ("both", *p.LOSSES):
        for rot in ("both", 1, 2):
            sample = [v for v in rows if v["rotation"] and (rot == "both" or rot == v["rotation"])
                      and (subset == "both" or f"-{subset}-" in v["name"])]
            if not sample:
                continue
            times = defaultdict(float)
            ref = {}
            for v in sample:
                times[v["policy"]] += v["seconds"]
                if v["policy"] == "full":
                    ref[v["name"], v["rotation"]] = v["seconds"]
            paired = {method: sum(v["seconds"] < ref[v["name"], v["rotation"]]
                                   for v in sample if v["policy"] == method) for method in times}
            totals[f"{subset}-{rot}"] = dict(seconds=times, faster=paired, n=len(ref))
    emit(a.out, dict(rows=rows, totals=totals, max_abs_key_diff=max(x["max_abs_key_diff"] for x in rows)))
    print(len(rows), "timed calls matched", max(x["max_abs_key_diff"] for x in rows))
    if totals:
        print(totals["both-both"])


if __name__ == "__main__":
    assert __debug__
    main()
