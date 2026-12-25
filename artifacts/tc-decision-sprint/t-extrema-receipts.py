"""Check the T2 fixed-bank receipts against prior decisions and adverse-probe costs."""
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")
D = Path("artifacts/tc-decision-sprint")
S = Path("scripts")


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def read(name):
    return json.loads((D / (name + ".json")).read_text())


test = read("t-extrema-test")
assert digest(S / "audit_tc_t2_extrema.py") == test["script_sha256"] == "fa1933db9174003b1a0a631a75b333da049904c38817d6bd5a15f48c91752f4b"
assert digest(S / "audit_tc_t2_pooled.py") == test["pooled_sha256"]
assert test["self_test"] == dict(limit_enclosures=765, missing_favorable=1, tie_cases=2)
print("script", test["script_sha256"])
for side in ("code", "prose"):
    e = read("t-extrema-" + side)
    f = read("t-floor-" + side)
    means = read("t-means-" + side)
    print(side, digest(D / f"t-extrema-{side}.json"))
    assert e["earlier_sha256"] == digest(D / f"t-floor-{side}.json")
    for key in ("script_sha256", "pooled_sha256", "lib_sha256", "numpy", "python"):
        assert e[key] == test[key]
    assert e["pooled_sha256"] == f["script_sha256"]
    for name, pin in f["sources"].items():
        assert digest(S / name) == pin
    for key in ("input_sha256", "width", "trace", "classes", "candidates", "query_ids", "thresholds",
                "cutoff_bits32", "numpy", "python", "lib_sha256"):
        assert e[key] == f[key] == means[key]
    n, c, d, q = e["candidates"], e["classes"], e["width"], len(e["query_ids"])
    assert (n, c, d, q) == (1152, 151936, 896, 4)
    pool, large = (e["screen"][key] for key in ("pooled", "enlarged"))
    assert large["ids"] == f["cap"] == 4096 and pool["ids"] < large["ids"] < c
    assert large["physical_ids_sha256"] != pool["physical_ids_sha256"]
    for key, value in pool.items():
        if key != "by_cut":
            assert value == f["screen"]["pooled"][key]
            if key != "physical_ids_sha256":
                assert value == means["screen"]["pooled"][key]
    assert e["norm_scans"] == 1 and e["audit_rows"] == q*c + 2*n*(large["ids"]+pool["ids"])
    print("audit row products", e["audit_rows"])
    for k, tag in enumerate(("zero", ".90")):
        accepted = sum(row[k] for row in f["accepts_by_query"])
        old = f["floor_by_cut"][k]
        cap = {i for i, r in enumerate(old["mandatory_by_candidate"]) if r > large["ids"]}
        fixed = {i for i, r in enumerate(old["outside_pool_by_candidate"]) if r > 0}
        records = []
        for screen in (pool, large):
            p, row = screen["ids"], screen["by_cut"][k]
            assert screen["omitted"] == c-p and screen["gathered_bytes"] == 4*d*p
            assert screen["payload_bytes"] == (4*d+8)*p + 4*c + 8*q
            assert screen["mean_bytes"] == screen["mean_rows"] == 0
            assert row["unresolved"] == row["unresolved_pairs"] == 0
            forced = set(row["forced_rows"])
            assert row["forced_rows"] == sorted(forced) and len(forced) == row["forced"]
            assert forced <= set(range(n)) and cap <= forced
            assert sha256(bytes(i in forced for i in range(n))).hexdigest() == row["forced_sha256"]
            assert row["forced"] <= row["forced_pairs"] <= q*row["forced"]
            assert row["yes"] + row["no"] + row["forced_pairs"] == n*q
            assert screen["early_yes"][k] <= row["yes"] <= accepted
            assert screen["early_no"][k] <= row["no"] <= n*q-accepted
            assert screen["early_yes"][k] + screen["early_no"][k] + screen["pending_pairs"][k] == n*q
            assert row["forced_pairs"] <= screen["pending_pairs"][k]
            assert 0 <= row["avoidable"] == screen["pending_rows"][k] - len(forced)
            assert row["avoidable"] <= screen["pending_pairs"][k] - row["forced_pairs"]
            assert row["bank_reads"] == n*p
            assert row["distinct_floor"] == (n-len(forced))*p + len(forced)*c
            assert row["rereading_floor"] == row["distinct_floor"] + len(forced)*p
            records.append(row)
        small, big = records
        assert fixed <= set(small["forced_rows"])
        assert set(big["forced_rows"]) <= set(small["forced_rows"])
        assert big["yes"] >= small["yes"] and big["no"] >= small["no"]
        assert old["pooled_fixed_ids_distinct_floor"] <= small["distinct_floor"]
        ledger = f["screen"]["pooled"]["by_cut"][k]
        assert ledger["candidate_distinct"] - small["distinct_floor"] == small["avoidable"]*(c-pool["ids"])
        assert ledger["candidate_charged"] - small["rereading_floor"] == c*(small["avoidable"] + ledger["full64"])
        delta = big["rereading_floor"] - small["rereading_floor"]
        print(tag, "adverse only", len(fixed), "forced pool/large", [x["forced"] for x in records],
              "avoidable", [x["avoidable"] for x in records],
              "distinct", [x["distinct_floor"] for x in records],
              "rereading", [x["rereading_floor"] for x in records], "delta", delta)
