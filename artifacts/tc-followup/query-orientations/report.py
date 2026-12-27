"""Scores of the fixed empirical tests. Full fallbacks reuse partial observations."""
import csv
from pathlib import Path
from statistics import mean

rows = list(csv.DictReader(Path(__file__).with_name("prices.csv").open()))
assert len(rows) == 480
methods = ("box", "center64", "signal64", "center1024", "signal1024")
for q in (1, 4):
    for proxy in ("head", "suffix", "key"):
        group = [r for r in rows if r["method"] == proxy and int(r["query"]) == q]
        assert len(group) == (32 if proxy == "key" else 104) == len({r["task"] for r in group})
        n, full = len(group), 64*sum(int(r["blocks"]) for r in group)
        paid = 64*sum(int(r["depth"]) for r in group)
        print(q, proxy, n, "full / partial", full, paid, "good",
              sum(int(r["disc"]) <= 504 for r in group), sum(int(r["hits"]) >= 12 for r in group),
              sum(float(r["cosine"]) >= .8 for r in group))
        for m in methods:
            def cols(j):
                left = [r for r in group if r[m][j] == "-"]
                more = 64*sum(int(r["blocks"]) for r in left)
                overlap = 64*sum(int(r["depth"]) for r in left)
                return "/".join(map(str, (n-len(left), sum(r[m][j] == "!" for r in group),
                                           len(left)*64, paid+more-overlap, paid+more)))
            print(" ", m, *(cols(j) for j in range(3)))
        for metric in ("energy", "profiled"):
            avg = mean(float(r[metric]) for r in group)
            print(" ", metric, "avg", f"{avg:.8f}", "bounds at 64, 1024",
                  *(f"{min(1,1/(d*avg)):.8f}" for d in (64, 1024)))
        print("    extra releases at 1024 vs box",
              [sum(r["signal1024"][j] != "-" and r["box"][j] == "-" for r in group) for j in range(3)])
