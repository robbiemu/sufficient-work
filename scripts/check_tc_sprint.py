#!/usr/bin/env python3
"""Check the frozen T/C receipts and source hashes without model, NPZ, or BLAS.

Run from the repository root with Python 3.11+. A successful audit establishes
consistency of the stored claims. Run the listed experiments to regenerate them.
"""
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import median
from struct import pack, unpack

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "scripts"
DATA = ROOT / "artifacts/tc-decision-sprint"
BASE = ROOT / "artifacts/tc_spark_trace_manifest.json"
PUBLIC = ROOT / "artifacts/tc_spark_public_trace_manifest.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def entries(name):
    return list(map(json.loads, (DATA / (name + ".jsonl")).read_text().splitlines()))


def bank(name):
    rows = entries(name)
    result = {r["source"]["sha256"]: r for r in rows}
    assert len(rows) == len(result), name
    return result


def check_revision(name, expected):
    current = digest(SRC / name)
    if current == expected:
        return
    # Reconstruct the exact source for earlier runs. Deltas cover the
    # empty-prefix repair, split verification and complete FP32 cache.
    delta = read(DATA / "source-deltas.json")[name]
    assert delta["before"] == expected and current == delta["current"]
    assert sha256(earlier_source(name, delta)).hexdigest() == expected, name


def sources(receipt, script):
    check_revision(script, receipt["script_sha256"])
    for name, expected in receipt.get("dependencies_sha256", {}).items():
        check_revision(name, expected)


def earlier_source(name, delta):
    src = (SRC / name).read_bytes()
    for edit in delta["edits"]:
        new = edit["current"].encode()
        assert src.count(new) == 1
        src = src.replace(new, edit["old"].encode())
    return src


def same(actual, expected):
    assert isclose(actual, expected, abs_tol=1e-5, rel_tol=1e-10), (actual, expected)


def times(rec, count=3, *, parts=(), omit=(), partial=False):
    samples = rec.get("samples_ms", rec.get("repeats_ms"))
    assert len(samples) == count
    med = rec["median_ms"]
    for sample in samples:
        assert sample.keys() == med.keys()
        assert all(isfinite(v) and v >= 0 for v in sample.values())
        keys = parts or (sample.keys() - {"total", *omit})
        cost = sum(sample[k] for k in keys)
        if partial:
            # Includes loop overhead, concatenation and row selection.
            assert cost <= sample["total"] + 1e-5
        else:
            same(sample["total"], cost)
    for key, value in med.items():
        assert value == median(s[key] for s in samples)
    return samples


def size(k):
    return 16 + 2*k*(k-1) + 8*(k-1)


def check_capture(name, base):
    capture = read(DATA / name)
    script = (SRC / "capture_tc_c2_holdout.py").read_bytes()
    if "fresh" in name:
        script = script.replace(b"[12, 4, 20]", b"[12, 8, 16]")
    elif "matched" in name:
        script = script.replace(b"[12, 4, 20]", b"[12, 1, 22]")
    assert sha256(script).hexdigest() == capture["script_sha256"]
    assert digest(SRC / "capture_hadamard_layers.py") == capture["helper_sha256"]
    for split in ("in", "shift"):
        comp = capture["comparison"][split]
        assert comp["original_sha256"] == base[f"calibration_{split}_p0.npz"]["sha256"]
        assert comp["weight_match"] and comp["changed"] == comp["max_abs"] == 0
    return capture["files"]


def check_bank(data, pins, tag):
    base, audit, packed, fast, full, moments, rank = data
    src = audit["source"]
    key = src["sha256"]
    item = pins[src["file"]]
    assert item["sha256"] == key and src["pin_verified"] and src["shapes"] == item["shapes"]
    for rec in data:
        assert all(rec["source"][k] == v for k, v in src.items())
    for rec, script in zip(data, ("replay_tc_c2_directional", "audit_tc_c2_directional",
                                  "replay_tc_c2_packed", "replay_tc_c2_fast", "replay_tc_c2_complete",
                                  "replay_tc_c2_moments", "audit_tc_c2_rank"), strict=True):
        sources(rec, script + ".py")
    for rec in (base, packed, fast, full, moments):
        assert rec["warmups"] == rec["threads"] == 1
        assert rec["torch"] == base["torch"] and rec["numpy"] == base["numpy"]
    for rec in (base, full, moments):
        assert rec["block"] == 128 and rec["repeats"] == 3
    for rec in (packed, fast, full, moments):
        assert rec["audit_sha256"] == digest(DATA / ("c-" + tag + "-audit.jsonl"))
    codes = audit["codes_sha256"]
    assert codes == base["codes_sha256"] == packed["codes_sha256"] == fast["codes_sha256"]
    assert any(t["match"] and t["codes_sha256"] == codes
               and t["sha256"] == digest(DATA / ("c-" + tag + ".jsonl")) for t in audit["replay_checks"])
    n, d, m = 248, 896, 16
    for rec in (base, audit, full):
        assert (rec["n"], rec["d"], rec["outputs"]) == (n, d, m)
    assert audit["complete"] and not audit["unresolved"] and audit["prefix_lengths"] == [d]*m
    assert audit["min_strict_slack_floor"] > 2_890_000_000_000 and audit["bounds_unit"] == "1e-18 grid steps"
    assert audit["certified_codes"] == base["verified_codes_per_return"] == m*d
    assert not base["final_errors"] and not base["prefix_errors"]
    assert rank["exact_damping"] == audit["exact_damping"]
    same(base["damping"], float(Fraction(audit["exact_damping"])))
    assert rank["rows"] == [i*(n-1)//16 for i in range(17)]
    tests = rank["strict_tests"]
    assert list(tests) == ["2/19", "1", "2", "10", "25", "50", "100"]
    assert list(tests.values()) == sorted(tests.values(), reverse=True)
    ratio = max(Fraction(r) for r, passed in tests.items() if passed)
    assert Fraction(rank["certified_ratio"]) == ratio
    assert Fraction(rank["strict_eta_lower_bound"]) == ratio/(ratio+2)

    cap = 8*(15*d+2)
    cases = {(r["method"], r["k"]): r for r in base["methods"]}
    assert len(cases) == len(base["methods"]) == 11
    assert base["fd16_cap_bytes"] == fast["fd16_cap_bytes"] == full["fd16_cap_bytes"] == cap
    assert size(230) <= cap < size(231)
    for (mode, k), rec in cases.items():
        times(rec)
        assert rec["activation_operand_bytes"] == 8*n*sum(rec["activation_columns"].values())
        if "prefix" in rec:
            cut = min(rec["prefix"])
            assert cut == rec["shortest"] and len(rec["prefix"]) == m
            assert rec["retained_bytes"] <= cap and rec["prefix_codes"] == sum(rec["prefix"])
            assert rec["fallback_codes"] == (d-cut)*sum(v < d for v in rec["prefix"])
            if k:
                assert max(rec["prefix"]) <= k
            if mode == "direct":
                assert k == cut
    fd = cases["fd16", None]
    assert fd["shortest"] == 1 and fd["retained_bytes"] == cap
    assert fd["activation_operand_bytes"] == 8*n*(5*d-2)
    for mode in ("dense", "sample", "feature"):
        assert cases[mode, None]["activation_operand_bytes"] == 8*n*3*d

    k = 230
    for rec in (packed, fast):
        assert rec["k"] == rec["stored"] == rec["shortest"] == k
        assert rec["bits"] == 27 and rec["prefix"] == [k]*m
        assert rec["retained_bytes"] == rec["distinct_read_bytes"] == size(k)
        assert rec["fallback_rows"] == m and rec["fallback_width"] == d-k
    times(packed)
    for sample in times(fast, parts=("build", "screen", "fallback")):
        same(sample["build"], sample["common"] + sample["trial"] + sample["verify_pack"])
    assert fast["native"] and fast["max_radius_ticks"] <= 2**20
    assert fast["summary_operand_bytes"] == 16+m*(size(k)-16)
    assert fast["activation_operand_bytes_upper"] == 8*n*(d+2*d+3*d+k-1+3*(d-k)+k)
    assert fast["verifier_dot_terms"] == 2*n*d*k

    assert full["library_sha256"] == fast["library_sha256"]
    assert full["max_exact_work"] == moments["max_exact_work"] == 1_000_000
    assert [r["k"] for r in full["methods"]] == [1, k]
    for r in full["methods"]:
        width = r["k"]
        for s in times(r, omit=("fallback",)):
            same(s["fallback"], s["suffix_trial"] + s["suffix_verify_pack"] + s["rescreen"] + s["exact"])
        assert r["codes_sha256"] == codes and r["total_codes"] == d*m
        assert r["retained_bytes"] == size(width)
        if width > 1:
            assert r["initial"]["sha256"] == fast["packed_sha256"]
        for stage, length in (("initial", width), ("repair", d)):
            z = r[stage]
            assert z["stored"] == z["shortest"] == length and z["prefix"] == [length]*m
            assert z["packet_bytes"] == z["distinct_read_bytes"] == size(length)
            assert z["readout_operand_bytes"] == 16+m*(size(length)-16)
        assert r["exact"]["solves"] == 0
        assert r["activation_operand_bytes_upper"] == 8*n*sum(r["activation_columns_fp64_upper"].values())
        assert r["verifier_dot_terms"] == 2*n*d*(d-width+(width if width > 1 else 0))

    assert moments["verification_block"] == 32
    for name, width, checked in (("direct", 1, True), ("prefix", k, True), ("control", 1, False)):
        r = moments["methods"][name]
        for s in times(r, omit=("fallback",)):
            same(s["fallback"], s["suffix_proposal"] + s["sweep"] + s["exact"])
        z = r["ledger"]
        assert z["checked"] is checked and z["shortest"] == z["k"] == width
        assert z["first_prefix"] == [width]*m and z["retained_bytes"] == size(width)
        assert z["matches_audit"] and z["codes_sha256"] == codes
        assert z["sweep_stop"] == d and not z["exact_solves"]
        w = d-width
        blocks = [min(32, j) for j in range(w, 0, -32)]
        terms = n*n*(2*w-blocks[-1]) + 2*n*sum(b*b for b in blocks)
        assert z["verifier_matrix_terms"] == (terms if checked else 0)
        assert z["prefix_verifier_terms"] == (2*n*d*width if width > 1 else 0)
        assert z["suffix_keys_bytes"] == 8*n*w
        assert z["activation_operand_bytes_upper"] == 8*n*sum(z["activation_columns_fp64_upper"].values())
    return audit["audit_seconds"]


def calibration():
    base = read(BASE)["files"]
    rank = bank("c-rank")
    checked = set()
    seconds = 0.
    schedule = (("dev", "dev", "dev", base, 2),
                ("holdout", "held", "reuse", check_capture("c-capture.json", base), 4),
                ("fresh", "fresh", "fresh", check_capture("c-fresh-capture.json", base), 4))
    for tag, slot, pack_tag, pins, count in schedule:
        tables = [bank("c-" + suffix) for suffix in (tag, tag + "-audit", "packed-" + pack_tag,
                                                    "fast-" + slot, "complete-" + slot, "moments-" + slot)]
        keys = tables[0].keys()
        assert len(keys) == count and not checked.intersection(keys)
        assert all(t.keys() == keys for t in tables)
        for key in keys:
            seconds += check_bank([t[key] for t in tables] + [rank[key]], pins, tag)
        checked.update(keys)
    assert rank.keys() == checked
    assert [sum(rec["strict_tests"][t] for rec in rank.values()) for t in ("2", "10", "25", "50")] == [10, 7, 6, 2]
    print(f"C · {len(checked)} trained banks, {len(checked)*16*896:,} codes, integer audit {seconds:.3f} s")

    synthetic = entries("c-row-bench")
    assert [r["d"] for r in synthetic] == [63, 255, 511, 1023]
    for r in synthetic:
        assert r["n"] == r["d"]+1 and r["seed"] == 18029 and r["outputs"] == 16
        assert r["warmups"] == r["threads"] == 1 and r["repeats"] == 5
        for name, h in r["sources"].items():
            assert digest(SRC / name) == h, name
        for rec in r["methods"].values():
            times(rec, 5)
        cert = r["methods"]["row"]
        assert cert["retained_bytes"] == r["d"] and cert["certified_codes"] == 16*r["d"]
        assert not cert["fallback_codes"] and cert["matrix_test"]
        assert r["last_ones"] == r["direct_misses"]
    print(f"C · {sum(r['d']*16 for r in synthetic):,} synthetic codes, "
          f"{sum(r['direct_misses'] for r in synthetic)} changes from uncorrected rounding")


def matched_banks():
    pins = check_capture("c-matched-capture.json", read(BASE)["files"])
    audit = bank("c-matched-audit")
    timed = bank("c-matched")
    assert timed.keys() == audit.keys() and len(audit) == 4
    assert {r["source"]["file"] for r in timed.values()} == {
        f"calibration_{split}_layer{i}.npz" for split in ("in", "shift") for i in (1, 22)}
    methods = {"dense", "feature", "sample", "fd16", "adjacent", "direct", "control", "checked", "prefix"}
    matrix = {"control": (1, False, 0, 5329024), "checked": (1, True, 122375600, 8882368),
              "prefix": (230, True, 193033280, 17316352)}
    for key, r in timed.items():
        a = audit[key]
        pin = pins[r["source"]["file"]]
        assert r["source"] == a["source"] and a["source"]["pin_verified"]
        assert key == pin["sha256"] and a["source"]["shapes"] == pin["shapes"]
        sources(r, "replay_tc_c2_matched.py")
        sources(a, "audit_tc_c2_directional.py")
        assert r["audit_sha256"] == digest(DATA / "c-matched-audit.jsonl")
        assert a["complete"] and not a["unresolved"] and a["certified_codes"] == 14336
        assert a["prefix_lengths"] == [896]*16 and a["codes_sha256"] == r["codes_sha256"]
        same(r["damping"], float(Fraction(a["exact_damping"])))
        assert (r["n"], r["d"], r["outputs"]) == (248, 896, 16)
        assert r["threads"] == r["warmups"] == 1 and r["repeats"] == 9
        assert r["block"] == 128 and r["verification_block"] == 32 and r["max_exact_work"] == 1_000_000
        assert r["packet_cap"] == 230 and r["two_form_cap"] == 115
        assert not r["failures"] and r["methods"].keys() == methods
        for name, z in r["methods"].items():
            if name in matrix:
                k, checked, terms, traffic = matrix[name]
                for s in times(z, 9, omit=("fallback",)):
                    same(s["fallback"], s["suffix_proposal"] + s["sweep"] + s["exact"])
                assert z["checked"] == checked and z["k"] == z["shortest"] == k
                assert z["retained_bytes"] == z["distinct_bytes"] == size(k) <= r["fd16_cap_bytes"]
                assert z["first_prefix"] == [k]*16 and z["sweep_stop"] == 896
                assert not z["exact_solves"] and z["codes_sha256"] == r["codes_sha256"]
                assert z["prefix_verifier_terms"] + z["verifier_matrix_terms"] == terms
                assert z["suffix_keys_bytes"] == 8*248*(896-k)
                assert z["activation_operand_bytes_upper"] == traffic == 8*248*sum(z["activation_columns_fp64_upper"].values())
            else:
                times(z, 9)
                assert z["activation_operand_bytes"] == 8*248*sum(z["activation_columns"].values())
                if name in ("fd16", "adjacent", "direct"):
                    assert z["shortest"] == min(z["prefix"]) == (115 if name == "direct" else 1)
                    assert z["fallback_codes"] == (896-z["shortest"])*z["fallback_rows"]
                    assert z["retained_bytes"] <= r["fd16_cap_bytes"] == 107536
    print(f"C · four new banks, {4*14336:,} codes, 9 methods × 9 returns per bank, "
          f"integer audit {sum(a['audit_seconds'] for a in audit.values()):.3f} s")


def alignment(pins, binary):
    errors = {}
    paths = {}
    compared = bad_accept = bad_reject = packed_rows = narrow_rows = 0
    for kind in ("shift", "public_code", "public_prose"):
        path = DATA / f"t-final-{kind}.json"
        r = read(path)
        paths[r["trace"]] = path
        sources(r, "replay_tc_t2_certified.py")
        assert r["kernel_sha256"] == digest(SRC / "tc_strict_dot.cpp")
        assert r["binary_sha256"] == binary and r["input_sha256"] == pins[r["trace"]]["sha256"]
        assert r["warmups"] == 1 and r["repeats"] == 3 and r["chunk"] == 64
        assert r["classes"] == 151936 and r["width"] == 896 and not r["reference_uncertain"]
        public = kind != "shift"
        assert r["candidates"] == (1152 if public else 248)
        assert r["query_ids"] == ([0, 12, 24, 36] if public else [0, 1, 2, 3])
        words = [[0, i] for i in (1062732650, 1117079574, 1099327842, 1142990400)] if public else [[0]]*4
        assert words == r["cutoff_bits32"]
        assert r["thresholds"] == [[unpack("!f", pack("!I", i))[0] for i in row] for row in words]
        compared += r["candidates"]*sum(map(len, words))
        assert set(r["methods"]) == {"bf16", "fp32", "fp64", "library32", "library64"}
        for mode, rec in r["methods"].items():
            times(rec, partial=True)
            a = rec["audit"]
            assert a["flags_sha256"] == r["flags_sha256"] and a["accepted"] == r["reference_cut_counts"]
            assert not a["final_errors"] and not any(a["exact_repairs"].values())
            assert len(a["raw_errors"]) == a["raw_false_accept"] + a["raw_false_reject"]
            assert max(a["pending_rows_by_cut"]) <= a["pending_rows"] <= sum(a["pending_rows_by_cut"])
            if mode == "bf16":
                packed_rows += a["pending_rows"]
                bad_accept += a["raw_false_accept"]
                bad_reject += a["raw_false_reject"]
                for i, j, k in a["raw_errors"]:
                    w, = [z for z in r["witnesses"] if (z["candidate"], z["query_slot"], z["cut_slot"]) == (i, j, k)]
                    errors[r["trace"], i, r["query_ids"][j], words[j][k]] = w
            else:
                assert not a["raw_errors"]
                if mode == "fp32":
                    narrow_rows += a["pending_rows"]
                else:
                    assert not a["pending_rows"]
    assert (compared, bad_accept, bad_reject, packed_rows, narrow_rows) == (19424, 5, 4, 1883, 21)
    for a in entries("t-directed"):
        name = a["trace"]
        assert a["input_sha256"] == pins[name]["sha256"] and a["receipt_sha256"] == digest(paths[name])
        word = a["cutoff_bits32"]
        cut = Decimal.from_float(unpack("!f", pack("!I", word))[0])
        assert Decimal(a["cutoff"]) == cut
        w = errors.pop((name, a["candidate"], a["query"], word))
        lo, hi = map(Decimal, a["score_interval"])
        assert lo <= hi and (lo > cut if w["decision"] else hi <= cut)
        assert w["decision"] == (a["decision"] == "accept")
        left, right = map(Decimal.from_float, w["interval"])
        assert left <= hi and lo <= right
    assert not errors
    assert digest(DATA / "cli-witness.json") == digest(ROOT / "artifacts/tc_t2_cutoff_interval.json")
    print(f"T · {compared:,} comparisons, {bad_accept} false accepts and {bad_reject} false rejects repaired")


def anchor(pins, binary):
    rows = entries("t-anchor-limits")
    assert len({r["trace"] for r in rows}) == len(rows) == 4
    for r in rows:
        sources(r, "audit_tc_t2_anchors.py")
        assert r["kernel_binary"] == binary and pins[r["trace"]]["sha256"] == r["input_sha256"]
        n = r["candidates"]
        assert r["pairs"] == n*(n-1)//2
        assert r["max_logit_radius"]*r["scale"] <= 1 and r["probes"] == 128
        assert r["min_certified_separation_units"] > r["scale"] == 2**20
        assert not r["possible_pairs"] and r["max_group_lower"] == r["max_group_upper"] == 1
        if r["exact_refinements"]:
            assert r["trace"] == "head_public_code.npz" and r["exact_refinements"] == 6
            assert r["min_distance_units"] > 27*r["distance_scale"] and r["distance_scale"] == 2**110
    assert sum(r["pairs"] for r in rows) == 1_387_208
    print("T · four panels, no feature pair could share the stated anchor")


def coverage(a, n, q):
    assert a["early_pairs"] == a["early_accept"] + a["early_reject"] == sum(a["early_by_query"])
    assert 0 <= q*a["early_rows"] <= a["early_pairs"] <= n*q
    assert a["early_rows"] <= min(a["early_by_query"]) <= max(a["early_by_query"]) <= n


def panel(r, pins, binary, ranked=False):
    n, c, q = 1152, 151936, 4
    meta = pins[r["trace"]]
    assert r["input_sha256"] == meta["sha256"] and r["binary_sha256"] == binary
    assert r["dense_sha256"] == digest(SRC / "replay_tc_t2_certified.py")
    assert r["pairs"] == n*q == r["accepts"]+r["rejects"]
    assert r["width"] == 896 and r["candidates"] == n and r["classes"] == c
    assert r["cutoff_bits32"] == [[0]]*4 and r["thresholds"] == [[0.]]*4
    assert r["query_ids"] == [j+r.get("offset", 0) for j in (0, 12, 24, 36)]
    assert r["repeats"] == 3 and r["warmups"] == 1
    if ranked:
        sources(r, "replay_tc_t2_ranked.py")
        assert r["kernel_sha256"] == digest(SRC / "tc_strict_dot.cpp")
        assert r["signs_sha256"] == digest(SRC / "replay_tc_t2_signs.py")
        assert set(r["records"]) == {"ranked_0", "ranked_512"}
    else:
        sources(r, "replay_tc_t2_signs.py")
        assert set(r["records"]) == {"dense_0"} | {f"{k}_{i}" for k in ("cold", "cached") for i in (8, 64, 512)}
    for label, rec in r["records"].items():
        a = rec["ledger"]
        coverage(a, n, q)
        method, limit = a["method"], a["cap"]
        assert label == f"{method}_{limit}"
        assert a["beyond_shortcuts"] == a["early_pairs"] - a.get("direct_shortcuts", 0)
        b, wide = a["fallback_rows"], a["wide_rows"]
        assert 0 <= wide <= b == n-a["early_rows"]
        assert a["full_pairs_skipped"] == q*(n-b) and a["fallback_pairs_computed"] == q*b
        assert a["candidate_products"] == a["probes"]+(b+wide)*c
        assert a["validation_fallback"] == (q*c if b else 0)
        paid = a.get("cache_rows", 0)
        assert paid == (n*c if method in ("cached", "ranked") else 0)
        assert a["all_head_products"] == (paid + a["candidate_products"] + a["validation_fallback"]
                                           + a.get("validation_rows", 0))
        if method == "cold":
            assert a["validation_rows"] == q*c+a["validation_refinements"]
            assert a["packed_bytes"] == 24*a["table_entries"] == 24*q*(limit+1)
        elif method != "dense":
            assert a["validation_rows"] == q*c and a["probes"] == n*a["ids"]
            assert a["gathered_weight_bytes"] == 4*896*a["ids"] and a["reread_probes"] == b*a["ids"]
        if ranked:
            assert not any(a["exact_repairs"].values()) and a["k"] == 512
            assert a["cache_bytes"] == (32+12*a["k"]+16*c.bit_length())*n
            assert a["resident_head_products"] == a["all_head_products"]-paid
            single = a["single_block"]
            coverage(single, n, q)
            assert a["early_pairs"] - single["early_pairs"] == a["dyadic_only"] - a["single_only"]
            assert a["fallback_demand_by_query"] == [n-i for i in a["early_by_query"]]
            for s in times(rec, parts=("cache", "screen_norm", "reader", "fallback")):
                same(s["total_with_input_check"], s["total"]+r["common_validation_ms"])
                same(s["reader"], s["screen"]+s["validation"])
                same(s["resident"], s["total"]-s["cache"]-s["screen_norm"]-s["fallback_norm"])
        else:
            if method == "cached":
                assert a["cache_bytes"] == 24*n
            for s in times(rec, omit=("resident",), partial=True):
                assert s["resident"] <= s["total"] - s["screen_norm"] - s["partition"] + 1e-5


def request_plan(r, kind):
    domain = kind.replace("public", "qwen")
    with gzip.open(ROOT / "artifacts/tc_t_shared_spark.json.gz") as stream:
        staged = json.load(stream)["staged"][domain]
    with gzip.open(ROOT / "artifacts/tc_t_precision_spark.json.gz") as stream:
        raw = json.load(stream)["dense"][domain]
    assert staged[0]["kind"] == "setup" and staged[0]["trace"] == r["trace"]
    acceptance = []
    for plan, offset in zip(r["panels"], (0, 48), strict=True):
        ids = [i + offset//12 for i in (0, 12, 24, 36)]
        assert plan["offset"] == offset and plan["query_ids"] == ids
        columns = []
        for j, cut in enumerate(("zero", ".90")):
            match, = [s for s in staged if s.get("method") == "dense" and s["q"] == 4
                      and s["offset"] == offset and s["cut"] == cut]
            t = [row[j] for row in plan["thresholds"]]
            assert ids == match["query_ids"] and t == match["thresholds"]
            assert all(unpack("!f", pack("!I", row[j]))[0] == z
                       for row, z in zip(plan["cutoff_bits32"], t, strict=True))
            if not j:
                assert [row[0] for row in plan["cutoff_bits32"]] == [0]*4
            controls = [z for z in raw if z.get("q") == 4 and z["trace"] == r["trace"]
                        and z["cut"] == cut and z["offset"] == offset]
            assert len(controls) == 13
            for z in controls:
                assert z["thresholds"] == t and z["accepted_fp64"] == match["accepted64"]
            columns.append(match["accepted64"])
        acceptance.append(list(map(list, zip(*columns, strict=True))))
    return acceptance


def online(kind, pins, binary, precision):
    r = read(DATA / f"t-reuse-{kind}.json")
    sources(r, "replay_tc_t2_reuse.py")
    n, c, d, k = 1152, 151936, 896, 512
    assert (r["candidates"], r["classes"], r["width"], r["k"]) == (n, c, d, k)
    assert r["trace"] == precision["trace"] and r["binary_sha256"] == binary
    assert pins[r["trace"]]["sha256"] == r["input_sha256"]
    assert r["warmups"] == 1 and r["repeats"] == 3 and r["common_validation_ms"] > 0
    assert r["comparisons"] == 18432 and r["pairs_per_call"] == [n*4]*2
    assert r["flags_sha256"][0] == precision["flags_sha256"]
    accepted = request_plan(r, kind)
    assert accepted[0] == precision["reference_cut_counts"]
    records = r["records"]
    cache = {"fresh": 0, "compact": n*(12*k+48), "full": n*(8*c+16), "joint": 0}
    assert set(records) == set(cache)
    for label, rec in records.items():
        joint = label == "joint"
        work = rec["ledger"]
        calls = work["calls"]
        assert len(calls) == (1 if joint else 2)
        assert work["norm_scans"] == 1 and work["norm_bytes"] == 8
        assert work["cache_bytes"] == cache[label]
        expected = 0
        for i, a in enumerate(calls):
            compact = label == "compact" and i == 1
            q = 8 if joint else 4
            assert a["accepts"] == (accepted[0]+accepted[1] if joint else accepted[i])
            if not joint:
                assert r["flags_sha256"][i] == a["flags_sha256"]
                if not i:
                    assert a["initial_pending_sha256"] == precision["methods"]["fp32"]["audit"]["pending_sha256"]
            assert not any(a["repair"].values()) and not a["exact_calls"]
            assert a["retained_bytes"] == (0 if i else cache[label])
            pending = [0, 0]
            for yes, no, final in zip(a["initial_accept"], a["initial_reject"], a["accepts"], strict=True):
                for j in (0, 1):
                    assert 0 <= yes[j] <= final[j] <= n-no[j] <= n
                    pending[j] += n-yes[j]-no[j]
            assert pending == a["pending_by_cut"]
            bycut, missing = a["pending_rows_by_cut"], a["initial_missing_rows"]
            assert max(bycut) <= missing <= sum(bycut)
            for j in (0, 1):
                assert bycut[j] <= pending[j] <= q*bycut[j]
            b, w = a["full32_rereads"], a["wide_rereads"]
            assert b == (missing if compact else 0) and 0 <= w <= missing
            assert compact or w == missing
            assert a["ids"] == (1796 if compact else 0)
            assert a["probes"] == n*a["ids"] and a["duplicate_probes"] == b*a["ids"]
            assert a["candidate_head"] == a["probes"] + ((n if not i or label == "fresh" else 0)+b+w)*c
            assert a["validation_head"] == q*c
            gathered = 4*d*a["ids"]
            extra = 16*q + 4*c + 8*a["ids"] + gathered if compact else 0
            assert a["gathered_bytes"] == gathered and a["validation_bytes"] == q*(8*c+16)+extra
            expected += a["candidate_head"] + a["validation_head"]
        assert work["head_products"] == expected
        samples = times(rec, parts=["setup"] + [f"call{i}_total" for i in range(len(calls))])
        for s in samples:
            assert s["wall"] >= s["total"]
            for i in range(len(calls)):
                same(s[f"call{i}_total"], sum(s[f"call{i}_{key}"] for key in
                     ("validation", "initial", "extra_cache", "narrow", "wide")))
    low = records["compact"]
    for other in ("full", "joint"):
        assert max(s["total"] for s in records[other]["samples_ms"]) < min(s["total"] for s in low["samples_ms"])
    assert max(s["total"] for s in low["samples_ms"]) < min(s["total"] for s in records["fresh"]["samples_ms"])
    assert low["ledger"]["cache_bytes"] == 7133184 and records["full"]["ledger"]["cache_bytes"] == 1400260608
    print(f"T · {kind}, {r['comparisons']:,} comparisons, four two-request controls, "
          f"{low['ledger']['head_products']:,} compact head products")


def projected():
    edges = read(DATA / "c-projection-boundaries.json")
    sources(edges, "replay_tc_c2_projection.py")
    assert edges["full_fp32"] and edges["narrowed_retry"] and edges["retry_cap"] == 12
    test = read(DATA / "c-projection-test.json")
    for key in ("key_checks", "certificates", "treatments", "retry", "original", "changed", "exact_tie"):
        assert edges[key] == test[key]
    sources(test, "replay_tc_c2_projection.py")
    assert test["key_checks"] == 1182 and test["certificates"] == 591 and test["treatments"] == 30
    assert test["original"] == [[0, 1]] and test["changed"] == [[0, 0]]
    assert test["cap_stop"] and test["exact_tie"] == [3, 2] and test["retry"] == 2
    panels = bank("c-projection")
    earlier = bank("c-matched-audit")
    assert panels.keys() == earlier.keys() and len(panels) == 4
    n, d, m, k, cap = 248, 896, 16, 230, 107536
    counts = {"fp64": (cap-32)//(8*n+16), "fp32": (cap-32)//(4*n+16)}
    size_by_method = {"fresh": 8, "joint": 8, "projection": 8+size(k),
                      "full": 32+(d-1)*(8*n+16), "fp64": 32+counts["fp64"]*(8*n+16),
                      "fp32": 32+counts["fp32"]*(4*n+16)}
    for key, r in panels.items():
        sources(r, "replay_tc_c2_projection.py")
        assert r["library_sha256"] == test["library_sha256"]
        assert r["threads"] == 1 and r["warmups"] == 1 and r["repeats"] == 6
        assert r["batch"] == m and r["calls"] == 5 and r["prefix_cap"] == k
        assert r["proposal_block"] == 128 and r["verifier_block"] == 32 and r["repair_limit"] == 1_000_000
        assert r["cap_bytes"] == cap and r["capacities"] == counts
        assert r["manifest_sha256"] == digest(DATA / "c-matched-capture.json")
        assert r["previous_sha256"] == digest(DATA / "c-matched-audit.jsonl")
        assert r["source"] == earlier[key]["source"] and r["batch_sha256"][0] == earlier[key]["codes_sha256"]
        audit = r["audit"]
        assert audit["exact_damping"] == earlier[key]["exact_damping"]
        assert r["codes_sha256"] == audit["codes_sha256"] and audit["complete"] and not audit["unresolved"]
        assert audit["prefix_lengths"] == [d]*(m*5) and audit["certified_codes"] == d*m*5
        assert audit["min_strict_slack_floor"] > 1_100_000_000_000
        assert len(set(r["batch_sha256"])) == 5 and r["methods"].keys() == size_by_method.keys()
        for name, rec in r["methods"].items():
            ledger = rec["ledger"]
            assert ledger["retained_bytes"] == size_by_method[name]
            assert (ledger["retained_bytes"] > cap) == (name == "full")
            assert bool(ledger["cache_sha256"]) == (name not in ("fresh", "joint"))
            calls = ledger["calls"]
            joint = name == "joint"
            assert len(calls) == (1 if joint else 5)
            for i, a in enumerate(calls):
                p = k if i and name == "projection" else 1
                used = (d-1 if name == "full" else counts.get(name, 0)) if i else 0
                w = d-p-used
                proj = k-1 if not i and name == "projection" else 0
                slices = [min(32, j) for j in range(w, 0, -32)]
                assert a["rows"] == (m*5 if joint else m) and a["native"]
                assert a["prefix"] == [p]*a["rows"] and a["shortest"] == p
                assert a["distinct_bytes"] == size(p)
                assert a["packet_operand_bytes"] == 16 + a["rows"]*(size(p)-16)
                assert a["reused_keys"] == used and a["new_keys"] == w
                assert a["first_stop"] == d and not a["retry_keys"] and not a["exact_solves"]
                assert a["codes_sha256"] == (r["codes_sha256"] if joint else r["batch_sha256"][i])
                assert a["activation_columns"] == (d+2*w if w else 0) + d-1 + 2*proj
                assert a["projection_terms"] == n*proj**2
                verify = n*n*(2*w-slices[-1])+2*n*sum(b*b for b in slices) if slices else 0
                assert a["verifier_terms"] == verify
            for field in ("activation_columns", "verifier_terms", "projection_terms"):
                assert ledger[field] == sum(a[field] for a in calls) + (d if field == "activation_columns" else 0)
            samples = times(rec, 6, parts=["damping"]+[f"call{i}_total" for i in range(len(calls))])
            for s in samples:
                assert s["wall"] >= s["total"]
                cumulative = s["damping"]
                for i in range(len(calls)):
                    cost = sum(s[f"call{i}_{j}"] for j in ("scan", "solve", "sweep", "retry", "repair", "retain"))
                    same(s[f"call{i}_total"], cost)
                    cumulative += cost
                    same(s[f"through{i+1}"], cumulative)
        methods = r["methods"]
        for comp in ("fresh", "fp32", "fp64"):
            assert min(s["through1"] for s in methods["projection"]["samples_ms"]) > max(
                s["through1"] for s in methods[comp]["samples_ms"])
            for field in ("through2", "through3", "through4", "through5", "total"):
                assert max(s[field] for s in methods["projection"]["samples_ms"]) < min(
                    s[field] for s in methods[comp]["samples_ms"])
    print(f"C · {len(panels)*5*m*d:,} codes including the earlier four banks, "
          f"6 treatments × 6 returns per panel, audit {sum(r['audit_seconds'] for r in panels.values()):.3f} s")


def selection():
    pins = {**read(BASE)["files"], **read(PUBLIC)["files"]}
    test = read(DATA / "t-final-controls.json")
    sources(test, "replay_tc_t2_certified.py")
    binary = test["binary_sha256"]
    assert test["self_test"] == "passed" and test["wide_negative_tie"] == [[[True, False, False]]]
    reuse_test = read(DATA / "t-reuse-test.json")
    sources(reuse_test, "replay_tc_t2_reuse.py")
    assert reuse_test["binary_sha256"] == binary
    assert [reuse_test[key] for key in ("score_intervals", "exact_comparisons", "compact_reread_rows",
                                        "compact_rational_repairs")] == [1182, 2376, 36, 9]
    edges = read(DATA / "t-cache-boundaries.json")
    sources(edges, "check_tc_t2_cache.py")
    assert edges["bits"] == 896 and edges["feature_sign_counts"] == {"-1": 108, "0": 48, "1": 132}
    assert list(map(Fraction, edges["flat6"])) == [Fraction(-1, 2**54), Fraction(3, 2**55), Fraction(1, 2**55)]
    assert edges["stale"] == edges["before"] and edges["stale"][1] < 0 < edges["after"][0]
    lo, hi = edges["new_score_1e18"]
    assert edges["after"][0] < lo / 1e18 < hi / 1e18 < edges["after"][1]
    band = read(DATA / "t-bands.json")
    assert band["guards"]*2 == band["feature_dots"] == 290
    assert sum(band[k] for k in ("band", "ties", "same_label", "exact_scores")) == 290
    assert band["exact_scores"] == 2 and band["accepts"] == 96
    assert sum(band[k] for k in ("setup_products", "candidate_products", "rebuild_products")) == 96
    alignment(pins, binary)
    anchor(pins, binary)
    for kind in ("public_code", "public_prose"):
        control = read(DATA / f"t-sign-final-{kind}-4.json")
        panel(control, pins, binary)
        precision = read(DATA / f"t-final-{kind}.json")
        online(kind, pins, binary, precision)
        assert control["accepts"] == sum(a[0] for a in precision["reference_cut_counts"])
        builds = set()
        for offset in (0, 1):
            r = read(DATA / f"t-ranked-{kind}-{offset}.json")
            panel(r, pins, binary, ranked=True)
            assert r["offset"] == offset and r["trace"] == control["trace"]
            if not offset:
                assert r["flags_sha256"] == control["flags_sha256"]
                assert r["records"]["ranked_512"]["ledger"]["ids"] == control["records"]["cached_512"]["ledger"]["ids"]
            builds.add(r["cache_sha256"])
        assert len(builds) == 1
    print("T · strict decisions, retained state, probe and shared fallback ledgers checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    calibration()
    matched_banks()
    projected()
    selection()
