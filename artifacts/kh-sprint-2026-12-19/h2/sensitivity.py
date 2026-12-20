"""Exclude the older fixed-clip parents and find the worst single-token ratio."""

import gzip
import json
import math
from pathlib import Path

p = Path("artifacts/kh-sprint-2026-12-19/h2")
c, f = [json.loads((p / n).read_text()) for n in ("capture.json", "fit.json")]
old = json.loads(Path("artifacts/hadamard_qwen_comparison_model.json").read_text())
study = json.loads(Path("artifacts/hadamard_qwen_fixed90_matched.json").read_text())
assert old["fresh_sha256"] == study["fresh_sha256"]
old_ids = {x["doc_id"] for x in old["documents"]}
assert len(old_ids) == 192
tests = [(d, i) for s, d, i, _ in c["parents"] if s == "test"]
assert old_ids.isdisjoint(i for s, d, i, h in c["parents"] if s == "cal")
assert old_ids <= {i for d, i in tests}
print("0.5B matched fixed90 fresh ids in H2 test", len(old_ids))
for dom in ["prose", "code"]:
    nums = [j for j, i in enumerate(i for d, i in tests if d == dom) if i in old_ids]
    print(dom, len(nums), min(nums), max(nums))


def summarize(m, ix, ref):
    vals = [m[i] for i in ix]
    rel = sorted(m[i] / ref[i] for i in ix)
    return [math.fsum(vals), rel[-(len(ix) // 100 + 1)], sum(v > 0.03 for v in rel), rel[-1]]


with gzip.open(p / "scores.jsonl.gz", "rt") as rows:
    for name in ["mlp", "attention"]:
        b = f["banks"][name]
        ours = b["pilots"][2]["mask"]
        for site in b["sites"]:
            ref = []
            ms = {}
            while len(ref) < 14556:
                row = json.loads(next(rows))
                assert row["site"] == site and len(ref) == row["first"]
                ref.extend(row["reference"])
                for k, v in row["sse"].items():
                    ms.setdefault(k, []).extend(v)
            for dom in ["prose", "code"]:
                ix = [
                    j * 12 + t
                    for j, (d, i) in enumerate(tests)
                    if d == dom and i not in old_ids
                    for t in range(12)
                ]
                x, t, n, u = summarize(ms[ours], ix, ref)
                vs = [summarize(v, ix, ref) for k, v in ms.items() if k != ours]
                print(
                    "Without previous fresh sample",
                    name,
                    site,
                    dom,
                    len(ix),
                    "NMSE p99 >3% max SSE ratio p99 ratio",
                    x / math.fsum(ref[i] for i in ix),
                    t,
                    n,
                    u,
                    max(x / y for y, *_ in vs),
                    max(t / v for y, v, *_ in vs),
                )

                def totals(scores):
                    return [
                        math.fsum(scores[j] for j in ix[k : k + 12]) for k in range(0, len(ix), 12)
                    ]

                docs = totals(ms[ours])
                worst = max(
                    sum(a > 1.1 * b for a, b in zip(docs, totals(v)))
                    for k, v in ms.items()
                    if k != ours
                )
                print("Maximum parents above 10 percent after exclusion", worst)
                ix = [j * 12 + t for j, (d, i) in enumerate(tests) if d == dom for t in range(12)]
                high = max(
                    (ms[ours][j] / v[j], j, k) for k, v in ms.items() if k != ours for j in ix
                )
                ratio, j, k = high
                comp = (
                    ["plain"]
                    if k == "+" * 128
                    else [
                        (n, r["seed"])
                        for n, rr in b["trials"].items()
                        for r in rr
                        if r["mask"] == k
                    ]
                )
                print(
                    "All windows, worst single token ratio",
                    ratio,
                    tests[j // 12][1],
                    48 + j % 12,
                    "ours,other NMSE",
                    ms[ours][j] / ref[j],
                    ms[k][j] / ref[j],
                    comp,
                )
