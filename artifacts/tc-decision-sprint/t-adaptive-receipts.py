"""Independent structural checks of the adaptive diagnostic. No trace access."""
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from math import isfinite
from pathlib import Path
from struct import pack, unpack

if not __debug__:
    raise RuntimeError("enable assertions")

A, S = Path("artifacts"), Path("scripts")
D = A / "tc-decision-sprint"


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def read(label):
    return json.loads((D / ("t-" + label + ".json")).read_text())


test = read("adaptive-test")
assert test["self_test"] == dict(seed=8061, boxes=826, random_pairs=25, single_row_radius=2)
assert test["script_sha256"] == sha(S / "audit_tc_t2_adaptive.py") == "ceb1eefa45c6ea1c8335ae1c4b5c5044ca84f89901b4936cf64221b782b58c42"
assert len(test["sources"]) == 6
for name, h in test["sources"].items():
    assert sha(S / name) == h
print("auditor", test["script_sha256"])
print("test", sha(D / "t-adaptive-test.json"), test["self_test"])
pins = json.loads((A / "tc_spark_public_trace_manifest.json").read_text())["files"]
with gzip.open(A / "tc_t_precision_spark.json.gz") as f:
    dense = json.load(f)["dense"]
total = count = 0
for panel in ("code", "prose"):
    now, old, prior = [read(n + "-" + panel) for n in ("adaptive", "bounded", "extrema")]
    print(panel, sha(D / ("t-adaptive-" + panel + ".json")))
    for key in ("script_sha256", "sources", "lib_sha256", "numpy", "python"):
        assert now[key] == test[key]
    for key in ("trace", "input_sha256", "classes", "width", "candidates", "query_ids",
                "cutoff_bits32", "thresholds", "lib_sha256", "numpy", "python"):
        assert now[key] == old[key] == prior[key]
    assert now["bounded_sha256"] == sha(D / ("t-bounded-" + panel + ".json"))
    assert now["extrema_sha256"] == old["earlier_sha256"] == sha(D / ("t-extrema-" + panel + ".json"))
    assert old["script_sha256"] == sha(S / "audit_tc_t2_bounded.py")
    assert old["geometry_sha256"] == sha(S / "tc_t2_geometry.py")
    assert prior["script_sha256"] == sha(S / "audit_tc_t2_extrema.py")
    assert now["trace"] == "head_public_" + panel + ".npz"
    assert now["input_sha256"] == pins[now["trace"]]["sha256"]
    thresholds = {tuple(r["thresholds"]) for r in dense["qwen_" + panel]
                  if r["trace"] == now["trace"] and r.get("q") == 4 and r.get("offset") == 0
                  and r.get("cut") == ".90"}
    assert len(thresholds) == 1 and now["thresholds"] == [[0., t] for t in thresholds.pop()]
    for pair, words in zip(now["thresholds"], now["cutoff_bits32"], strict=True):
        assert all(isfinite(z) and z == unpack("<f", pack("<I", b))[0] for z, b in zip(pair, words, strict=True))
    n, c, m = now["candidates"], now["classes"], len(now["query_ids"])
    assert (n, c, now["width"], now["query_ids"]) == (1152, 151936, 896, [0, 12, 24, 36])
    assert now["work"] == dict(head_certified_dots=(n+m)*c, feature_dots=n*m, movement_norm_rows=n+c,
                               maximum_norm_rows=c, groups=21, orientations=2, trial_radii=256,
                               pair_cuts=n*m*2, class_classifications=n*m*2*c)
    assert now["max_id"] == old["max_id"] == 77741
    g = now["maximum"]
    assert all(old["geometry"][k] == v for k, v in g.items())
    assert F(16, 25) < F(g["max_norm_lower"])**2 <= F(g["max_norm_squared_exact"]) <= F(g["max_norm_upper"])**2
    assert 0 <= now["original_abs_upper"] <= 32 and now["original_abs_upper"] <= old["original_abs_upper"] <= 128
    pool = prior["screen"]["pooled"]
    assert now["inspected"] == old["inspected"] == pool["ids"] + 1
    b = now["budget"]
    hist = b["counts"]
    assert len(hist) == 11 and all(type(i) is int and i >= 0 for i in hist)
    assert hist[0] >= now["inspected"] and sum(hist) == c
    s = max(i for i, v in enumerate(hist) if v)
    assert F(s, 32) * F(b["x_norm_upper"]) <= F(b["logit_change_upper"]) <= 96
    assert F(s, 32) <= F(b["changed_norm_upper"]) <= F(4, 5)
    print("max step", s, "hidden fixed", hist[0] - now["inspected"], "norm upper", b["changed_norm_upper"],
          "abs original and change", now["original_abs_upper"], b["logit_change_upper"])
    assert len(now["by_cut"]) == 2
    for k, (case, bounded, ext) in enumerate(zip(now["by_cut"], old["by_cut"], pool["by_cut"], strict=True)):
        rr = case["pair_radii"]
        assert len(rr) == n and all(len(row) == m for row in rr)
        assert all(type(v) is int and 0 <= v <= 256 for row in rr for v in row)
        minima = {i: min(v for v in row if v) for i, row in enumerate(rr) if any(row)}
        pairs = sum(bool(v) for row in rr for v in row)
        assert len(minima) == case["rows"] == bounded["forced"] == ext["forced"]
        assert list(minima) == ext["forced_rows"] and not ext["unresolved_pairs"]
        mask = sha256(bytes(i in minima for i in range(n))).hexdigest()
        assert mask == bounded["forced_sha256"] == ext["forced_sha256"]
        assert pairs == case["pairs"] == bounded["forced_pairs"] == ext["forced_pairs"]
        e = case["example"]
        i, j = e["candidate"], e["query"]
        assert i in minima and 0 <= j < m and rr[i][j] == e["radius"] > 0
        assert e["tau"] == now["thresholds"][j][k]
        (a, u), (l, z) = sorted(e["boxes"])
        assert all(map(isfinite, (a, u, l, z))) and a <= u < e["tau"] < l <= z
        print(("zero", "positive")[k], "pairs", pairs, "rows", len(minima), "radii",
              min(minima.values()), max(minima.values()), "squared sum", sum(v*v for v in minima.values()))
        print("example", (i, j), "R", e["radius"], u, "<", e["tau"], "<", l)
        print("subset cap, rows, squared sum", [(r, sum(v <= r for v in minima.values()),
              sum(v*v for v in minima.values() if v <= r)) for r in (8, 16, 24, 32, 48, 64, 96, 128)])
        total += n*m
        count += pairs
assert (count, total) == (8384, 18432)
print("pair radii checked", total, "nonzero", count)
