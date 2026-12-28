"""Check saved bounded-audit receipts and cross-references without loading raw traces."""
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import struct

if not __debug__:
    raise RuntimeError("enable assertions")

A = Path("artifacts")
D = A / "tc-decision-sprint"
S = Path("scripts")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((D / f"t-{name}.json").read_text())


test = read("bounded-test")
assert test["script_sha256"] == digest(S / "audit_tc_t2_bounded.py") == "2666517da1a606acede11abbd48612ad1de0c822ece5008ba43465bec08ca4c0"
geometry = digest(S / "tc_t2_geometry.py")
assert geometry == "b10d5e300c32ca88a091cbebdb761cbc2104462073b94524deb790f7ba01a914"
assert test["self_test"] == dict(boxes=1224, ambiguous=83, seed=64592)
inputs = json.loads((A / "tc_spark_public_trace_manifest.json").read_text())["files"]
with gzip.open(A / "tc_t_precision_spark.json.gz") as f:
    baseline = json.load(f)["dense"]
print("auditor", test["script_sha256"])
print("geometry", geometry)
checked = ambiguous = 0
common = set()
for side in ("code", "prose"):
    path = D / f"t-bounded-{side}.json"
    print(side, digest(path))
    cur, prev, floor = (read(f"{name}-{side}") for name in ("bounded", "extrema", "floor"))
    assert cur["earlier_sha256"] == digest(D / f"t-extrema-{side}.json")
    assert prev["earlier_sha256"] == digest(D / f"t-floor-{side}.json")
    assert cur["script_sha256"] == test["script_sha256"] and cur["geometry_sha256"] == geometry
    assert prev["script_sha256"] == digest(S / "audit_tc_t2_extrema.py")
    assert prev["pooled_sha256"] == floor["script_sha256"] == digest(S / "audit_tc_t2_pooled.py")
    for name, pin in floor["sources"].items():
        assert digest(S / name) == pin
    for key in ("numpy", "python", "lib_sha256"):
        assert cur[key] == prev[key] == floor[key] == test[key]
    for key in ("input_sha256", "trace", "width", "classes", "candidates", "query_ids", "thresholds", "cutoff_bits32"):
        assert cur[key] == prev[key] == floor[key]
    assert cur["trace"] == f"head_public_{side}.npz"
    assert inputs[cur["trace"]]["sha256"] == cur["input_sha256"]
    assert cur["query_ids"] == [0, 12, 24, 36]
    tau = {tuple(row["thresholds"]) for row in baseline["qwen_"+side]
           if row["trace"] == cur["trace"] and row.get("q") == 4
           and row.get("offset") == 0 and row.get("cut") == ".90"}
    assert len(tau) == 1
    assert cur["thresholds"] == [[0., v] for v in tau.pop()]
    for cuts, words in zip(cur["thresholds"], cur["cutoff_bits32"], strict=True):
        assert all(isfinite(v) and struct.unpack("<f", struct.pack("<I", u))[0] == v
                   for v, u in zip(cuts, words, strict=True))
    n, c, d, m = cur["candidates"], cur["classes"], cur["width"], len(cur["query_ids"])
    assert (n, c, d, m) == (1152, 151936, 896, 4)
    pool = prev["screen"]["pooled"]
    assert pool["physical_ids_sha256"] == floor["screen"]["pooled"]["physical_ids_sha256"]
    assert cur["old_ids"] == pool["ids"] == cur["inspected"]-1 < c-1
    g, lev = cur["geometry"], cur["levels"]
    assert len(lev) == n and all(type(z) is int and 0 < z <= 100 for z in lev)
    assert g["min_level"] == min(lev) and g["max_level"] == max(lev)
    assert g["level_counts"] == dict(Counter(map(str, lev)))
    assert g["max_id"] == cur["max_id"] == 77741 and g["exact_rows"] == 1
    square = F(g["max_norm_squared_exact"])
    assert F(16, 25) < F(g["max_norm_lower"])**2 <= square <= F(g["max_norm_upper"])**2
    common.add((g["max_id"], square))
    assert 0 < F(g["projected_head_norm_upper"]) < F(1,10)
    assert 0 < F(g["replacement_norm_upper"]) < F(4,5)
    assert 0 < g["residual_norm_lower"] and 0 < g["projected_candidate_norm_upper"]
    assert max(lev) <= g["replacement_abs_logit_upper"] <= 128
    assert 0 < cur["original_abs_upper"] <= 128
    assert g["work"] == dict(head_norm_rows=c, exact_head_norm_rows=1, head_validation_row_dots=m*c,
                             exact_validation_gram_dots=m*m, candidate_norm_rows=2*n, validation_norm_rows=2*m,
                             candidate_validation_dots=n*m, candidate_pair_dots=n*n,
                             projection_quadratic_forms=c+n, residual_pair_bounds=n*n, level_pair_tests=8*n*n)
    assert cur["extra_norm_scans"] == 1
    assert cur["head_products_outside_geometry"] == dict(original=(n+m)*c, validation=m*c,
                                                        candidate=n*cur["inspected"])
    print("inspected", cur["inspected"], "levels", min(lev), max(lev), "max replacement norm and logit bounds",
          g["replacement_norm_upper"], g["replacement_abs_logit_upper"])
    assert len(cur["by_cut"]) == 2
    for b, (old, new) in enumerate(zip(pool["by_cut"], cur["by_cut"], strict=True)):
        assert old["unresolved_pairs"] == old["unresolved"] == 0
        assert old["forced_pairs"] + old["yes"] + old["no"] == n*m
        rows = set(old["forced_rows"])
        assert old["forced_rows"] == sorted(rows) and rows <= set(range(n))
        mask = bytes(i in rows for i in range(n))
        assert sha256(mask).hexdigest() == old["forced_sha256"] == new["forced_sha256"]
        assert not new["missing"]
        assert len(rows) == old["forced"] == new["prior"] == new["forced"]
        assert old["forced_pairs"] == new["prior_pairs"] == new["forced_pairs"]
        assert len(rows) <= new["forced_pairs"] <= len(rows)*m
        assert all(lev[i] > 0 for i in rows)
        w = new["witness"]
        i, j = w["candidate"], w["query"]
        assert i in rows and 0 <= j < m and 0 <= w["first_group"] <= c-cur["inspected"]
        assert w["level"] == lev[i] and w["tau"] == cur["thresholds"][j][b]
        (aa, ab), (ba, bb) = sorted(w["boxes"])
        assert all(map(isfinite, (aa, ab, ba, bb)))
        assert aa <= ab < w["tau"] < ba <= bb
        print(("zero", ".90")[b], len(rows), "candidates", new["forced_pairs"], "pairs",
              "witness", (i, j), "strict gap", ab, "<", w["tau"], "<", ba)
        checked += n*m
        ambiguous += new["forced_pairs"]
assert len(common) == 1
print("ambiguity counts", ambiguous, "of", checked, "pair-cut incidences")
