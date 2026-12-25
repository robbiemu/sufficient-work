"""Check the two archived T2 probe audits from the repository root, without raw traces."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct


if not __debug__:
    raise RuntimeError("enable assertions")
A = Path("artifacts")
D = A / "tc-decision-sprint"
S = Path("scripts")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipt(name):
    return json.loads((D / (name + ".json")).read_text())


pins = json.loads((A / "tc_spark_public_trace_manifest.json").read_text())["files"]
with gzip.open(A / "tc_t_precision_spark.json.gz") as source:
    historical = json.load(source)["dense"]
test = receipt("t-floor-test")
revision = "99b7aeef85f2fa9b620fbcf4b98a025681fba8bc91a040cbb33e9c7fe26c558d"
assert digest(S / "audit_tc_t2_pooled.py") == test["script_sha256"] == revision
assert len(test["sources"]) == 11
for file, pin in test["sources"].items():
    assert digest(S / file) == pin
print("script", revision)
for side in ("code", "prose"):
    r = receipt("t-floor-" + side)
    m = receipt("t-means-" + side)
    counts = receipt("t-means-counts-" + side)
    f = receipt("t-final-public_" + side)
    zero = receipt("t-ranked-public_" + side + "-0")
    print(side, digest(D / f"t-floor-{side}.json"))
    for key in ("sources", "numpy", "python", "lib_sha256", "script_sha256"):
        assert r[key] == test[key]
    assert r["lib_sha256"] == f["binary_sha256"] == zero["binary_sha256"] == m["lib_sha256"] == counts["lib_sha256"]
    assert r["sources"]["replay_tc_t2_certified.py"] == f["script_sha256"] == zero["dense_sha256"]
    assert r["sources"]["tc_strict_dot.cpp"] == f["kernel_sha256"] == zero["kernel_sha256"]
    assert r["sources"]["replay_tc_t2_ranked.py"] == zero["script_sha256"]
    assert m["sources"] == counts["sources"] and m["sources"].items() <= r["sources"].items()
    assert m["screen"] == counts["unchecked_screen"]
    for key in ("trace", "input_sha256", "width", "classes", "candidates", "query_ids", "python", "numpy"):
        assert r[key] == m[key] == counts[key] == f[key] == zero[key]
    assert r["trace"] == f"head_public_{side}.npz" and r["input_sha256"] == pins[r["trace"]]["sha256"]
    assert r["query_ids"] == [0, 12, 24, 36] and zero["offset"] == 0
    assert r["top_per_query"] == m["cap"] == counts["cap"] == 512
    assert (r["cap"], r["uniform_seed"], r["tile"]) == (4096, 48261, 16)
    n, c, d, q, cap = r["candidates"], r["classes"], r["width"], len(r["query_ids"]), r["cap"]
    assert (n, c, d, q) == (1152, 151936, 896, 4)
    for key in ("thresholds", "cutoff_bits32"):
        assert r[key] == m[key] == f[key] == counts[key]
        assert zero[key] == [[0]] * q
    for cut, bits in zip(r["thresholds"], r["cutoff_bits32"], strict=True):
        assert cut[0] == bits[0] == 0 and cut[1] > 0
        assert list(struct.unpack("<ff", struct.pack("<II", *bits))) == cut
    ref = f["methods"]["fp64"]["audit"]
    fp32 = f["methods"]["fp32"]["audit"]
    assert r["reference_sha256"] == m["reference_sha256"] == f["flags_sha256"] == ref["flags_sha256"]
    assert r["reference_pending"] == m["reference_pending"] == f["reference_uncertain"] == zero["reference_pending"] == 0
    assert r["accepts_by_query"] == ref["accepted"] == f["reference_cut_counts"]
    previous = m["positive_only"]
    truth = [zero["flags_sha256"], previous["dense"]["ledger"]["flags_sha256"]]
    screens = r["screen"]
    names = ("probe", "pooled", "uniform", "validation")
    assert set(screens) == set(names) | {"others_only", "own_only"}
    p = screens["pooled"]["ids"]
    base = screens["probe"]["ids"]
    assert base <= p <= cap and 0 < r["added_ids"] == p-base <= r["candidates_with_own_extra"] <= n
    assert len({screens[key]["physical_ids_sha256"] for key in names}) == 4
    for key in ("own_only", "others_only"):
        assert screens[key]["physical_ids_sha256"] == screens["pooled"]["physical_ids_sha256"]
    for key in ("probe", "pooled"):
        assert m["screen"][key].items() >= {k:v for k,v in screens[key].items()
                                              if k not in ("physical_ids_sha256", "by_cut")}.items()
        old = previous[key]["ledger"]
        now = screens[key]["by_cut"][1]
        for item in ("flags_sha256", "full32_sha256", "full64_sha256", "full32", "full64", "row_products",
                     "candidate_probes", "repeated_probes"):
            assert now[item] == old[item]
        assert sum(old["exact"].values()) == now["exact"] == 0
    for key in ("pending_sha256", "early_sha256"):
        assert screens["uniform"][key] == screens["probe"][key]
    a = r["audit"]
    products = a["products"]
    assert a["norm_scans"] == 2 and sum(products.values()) == a["row_products"]
    assert products["reference_fp64"] == c*(n+q) and products["reference_exact"] == 0
    assert products["validation_fp64"] == q*c and products["screens_fp32"] == n*(base + 3*p)
    assert products["union_full32"] == c*max(max(v["pending_rows"]) for v in screens.values())
    print("audit row products", a["row_products"], "shared FP32 rows", products["union_full32"]//c)
    assert len(r["floor_by_cut"]) == 2
    for k, tag in enumerate(("zero", ".90")):
        entries = [x for x in historical["qwen_"+side] if x["trace"] == r["trace"]
                   and x.get("q") == q and x.get("offset") == 0 and x["cut"] == tag]
        accepts = [x[k] for x in r["accepts_by_query"]]
        assert entries and all(x["accepted_fp64"] == accepts and x["thresholds"] == [t[k] for t in r["thresholds"]]
                               for x in entries)
        if k == 0:
            assert zero["accepts"] == sum(accepts)
        else:
            assert previous["dense"]["ledger"]["accepts"] == [[b] for b in accepts]
        pool = screens["pooled"]["by_cut"][k]
        for key, screen in screens.items():
            size = screen["ids"]
            assert size == (base if key == "probe" else p) and screen["omitted"] == c-size
            assert screen["mean_rows"] == screen["mean_bytes"] == 0 and screen["gathered_bytes"] == 4*d*size
            assert screen["payload_bytes"] == (4*d+8)*size + 4*c + 8*q
            cost = screen["by_cut"][k]
            rows, wide = cost["full32"], cost["full64"]
            assert rows == screen["pending_rows"][k] and wide == fp32["pending_rows_by_cut"][k]
            assert rows <= screen["pending_pairs"][k] <= rows*q
            yes, no = screen["early_yes"][k], screen["early_no"][k]
            assert yes + no + screen["pending_pairs"][k] == n*q and yes <= sum(accepts) <= n*q-no
            assert cost["flags_sha256"] == truth[k] and cost["full64_sha256"] == pool["full64_sha256"]
            assert cost["candidate_probes"] == size*n and cost["repeated_probes"] == size*rows
            assert cost["exact"] == 0 and cost["validation_charged"] == c*q
            assert cost["candidate_distinct"] == c*rows + (n-rows)*size
            assert cost["candidate_charged"] == cost["candidate_distinct"] + rows*size + wide*c
            assert cost["row_products"] == c*q + cost["candidate_charged"]
        for kind in ("pair", "row"):
            gains = r["pooled_gains_by_"+kind]
            before, after, own, other = [screens[key]["pending_"+kind+"s"][k]
                                         for key in ("probe", "pooled", "own_only", "others_only")]
            mine, rest, both, neither = [gains[key][k] for key in
                ("only_own_suffices", "only_others_suffice", "either_suffices", "neither_suffices")]
            assert gains["lost"][k] == m["screen"]["pooled"]["lost_"+kind+"s"][k] == 0
            assert gains["gain"][k] == m["screen"]["pooled"]["new_"+kind+"s"][k] == before-after
            assert min(mine, rest, both, neither) >= 0 and mine + rest + both + neither == before-after
            assert before-own == mine+both and before-other == rest+both
        z = r["floor_by_cut"][k]
        required, missing = z["mandatory_by_candidate"], z["outside_pool_by_candidate"]
        assert len(required) == len(missing) == n
        for total, out in zip(required, missing, strict=True):
            assert 0 <= total <= c-int(k == 0) and 0 <= out <= c-p and 0 <= total-out <= p
        assert z["known_zero_y"] == (n*q if k == 0 else 0)
        assert z["unresolved_other"] == 0 and z["negative"] + z["positive"] + z["known_zero_y"] == n*q*c
        assert sum(required) == z["mandatory_distinct"] <= z["adverse_before_union"] <= q*sum(required)
        assert sum(missing) == z["mandatory_beyond_pool"]
        forced = sum(x > cap for x in required)
        fixed = sum(x > 0 for x in missing)
        assert forced == z["forced_at_cap"] == z["pooled_pending_forced_at_cap"]
        assert forced == z["forced_with_accept"] + z["forced_without_accept"]
        accepted = z["candidates_with_accept"]
        assert max(accepts) <= accepted <= min(n, sum(accepts))
        assert 0 <= z["forced_by_accepts_alone"] <= z["forced_with_accept"] <= accepted
        assert 0 <= z["forced_without_accept"] <= n-accepted
        assert forced <= fixed == z["pooled_pending_forced_by_ids"] <= z["pooled_pending"] == pool["full32"]
        capped = sum(c if x > cap else x for x in required)
        pooled = fixed*c + (n-fixed)*p
        assert z["cap_distinct_floor"] == capped <= pooled == z["pooled_fixed_ids_distinct_floor"]
        assert pooled <= pool["candidate_distinct"]
        for metric in ("charged", "distinct"):
            for unit, amount in (("cold", sum(required)), ("cap", capped)):
                assert z[f"pooled_{metric}_above_{unit}"] == pool["candidate_"+metric] - amount
        print(tag, "historical matches", len(entries), "accepted", accepts,
              "forced cap/fixed/pending", (forced, fixed, pool["full32"]),
              "distinct cold/cap/fixed/pooled", (sum(required), capped, pooled, pool["candidate_distinct"]))
        print("FP32 rows", {key: screen["pending_rows"][k] for key, screen in screens.items()},
              "gained rows own/others/either/neither", (mine, rest, both, neither))
