"""Independent exact-integer accounting checks for the repeated-seal comparison."""
import argparse
from collections import defaultdict
import gzip
import json
from math import ceil
from pathlib import Path


def load(path):
    if not path.exists() and path.suffix == ".json":
        path = path.with_suffix(".json.gz")
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def p95(items):
    return sorted(items)[ceil(0.95 * len(items)) - 1]


def align(n):
    return 128 * ceil(n / 128)


def recompute(declaration, original, screen):
    fixed = declaration.get("fixed_prefix", False)
    calls = declaration["calls"]
    name = "large" if declaration["slots"] == 16384 else "capped"
    native = original["results"][declaration["case"]]
    assert declaration["inputs_sha256"] == native["input_file_sha256"]
    raw = native["totals"][name]
    counts = defaultdict(int, raw["full_writer_counts"])
    writer_read = (128 * counts["table_line_reads"]
                   + sum(counts[x] for x in ("seal_pending_read_bytes", "seal_raw_value_read_bytes",
                         "prototype_compare_reads", "tokenbook_read_bytes", "spill_key_read_bytes")))
    writer_write = (128 * counts["table_line_writes"]
                    + sum(counts[x] for x in ("table_initialize_bytes", "prototype_write_bytes",
                          "ids_write_bytes", "tokenbook_write_bytes", "pending_write_bytes",
                          "raw_append_write_bytes", "header_write_bytes", "spill_write_bytes")))
    assert raw["total_writer"] == {"read_bytes": writer_read, "written_bytes": writer_write}
    writer = sum(raw["prefill_writer"].values()) + len(calls)*(128+1024) if fixed else writer_read+writer_write
    common_writes = writer
    writes_complete = writes_staged = removable_values = 0
    active = []
    ext = {r["visible"]: r for r in screen["cases"][str(declaration["slots"])]["epochs"]}
    for w in declaration["writes"]:
        e = ext[w["visible"]]
        assert w["classes"] == e["new"]
        assert w["source_read"] == 1024*w["classes"]
        assert w["descriptor"] == 128 and w["norms"] == 4*align(8*w["classes"])
        formats = {}
        for group in ("group0", "group1"):
            g = e[group]
            protected = g["stage_coarse"] + g["stage_residual"]
            formats[group] = min(protected, *g["exact"].values())
            assert formats[group] <= e["new"] * 256
        assert w["exact_key_bank"] == sum(formats.values())
        full_staged = e["group1"]["stage_coarse"] + e["group1"]["stage_residual"]
        assert w["staged_key_bank"] == formats["group0"] + full_staged
        writes_complete += sum(formats.values())
        writes_staged += formats["group0"] + full_staged + w.get("extra_group1_eager_traffic", 0)
        common_writes += 1024*w["classes"] + w["norms"] + 128
        removable_values += w["packed_values"]
        active.append((w["visible"], w["norms"], formats))
    cst, sst = common_writes + writes_complete, common_writes + writes_staged
    pairs, pair_by_pool = [], defaultdict(list)
    kcost, vcost, hybrid = [], [], []
    largest_error = largest_bound = 0.0
    strict_losers = []
    for c, native_call in zip(calls, native["calls"], strict=True):
        n, off, pool = c["n"], c["offset"], c["pool"]
        g_native = native_call["dictionary"][name]
        assert off == n - native["prefill_rows"] - 1
        assert c["position"] == n-1 == native_call["position"]
        assert c["exact_kv"] == min(native_call["exact_bytes"].values())
        assert pool == (calls[0]["pool"] if fixed else max(0, n-64)//128*128)
        if not fixed:
            assert 1024*(n-pool) == g_native["raw_tail_bytes"]
            assert 1024*c["spill"] == g_native["spill_query_bytes"]
        live = [(na, bank) for t, na, bank in active if t <= n]
        common = 2*pool + 1024*(n-pool+c["spill"]) + 128*(1 + len(live))
        assert c["common"] == common
        shared = common + sum(na for na, _ in live)
        groups = c["groups"]
        stage, exact, legacy = shared, shared, shared
        hybrid_gain = 0
        for i, g in enumerate(groups):
            keys = sum(bank[f"group{i}"] for _, bank in live)
            assert g["centered"]["key_bytes"] == keys
            for arm in g.values():
                assert arm.get("fallback", False) is False and arm["fallback_bytes"] == 0
                for b, o in zip(arm["bound"], arm["observed"], strict=True):
                    assert 0 <= o <= b + 1e-13 and 0 <= b <= 0.05
                    largest_error, largest_bound = max(largest_error, o), max(largest_bound, b)
            assert g["legacy"]["value_policy"] in ("sparse_raw", "all_raw_iterative")
            ec = keys + g["centered"]["v_bytes"]
            lg = keys + g["legacy"]["v_bytes"]
            exact += ec
            legacy += lg
            hybrid_gain += ec - min(ec,lg)
            if i == 0:
                stage += ec
                continue
            s = g["staged"]
            coarses = sum(ext[t]["group1"]["stage_coarse"] for t, _, _ in active if t<=n)
            residual = sum(ext[t]["group1"]["stage_residual"] for t, _, _ in active if t<=n)
            if declaration["rebuilt_group1"]:
                e = ext[max(t for t in ext if t <= n)]["global_reprice"]
                coarses, residual = e["stage_coarse"], e["stage_residual"]
            assert (s["coarse"], s["pages"]*128, s["residual"]) == (coarses, residual, s["opened"]*128)
            assert s["key_bytes"] == coarses+s["residual"]
            kcost.append(s["key_bytes"]-keys)
            vcost.append(s["v_bytes"]-g["centered"]["v_bytes"])
            stage += s["key_bytes"] + s["v_bytes"]
        assert (exact, legacy, min(exact, legacy)) == (c["exact_centered"], c["exact_legacy"], c["best_complete_keys"])
        assert exact <= legacy and stage == c["staged_centered"]
        delta = stage-exact
        assert kcost[-1]+vcost[-1] == delta
        pairs.append(delta)
        pair_by_pool[pool].append(delta)
        hybrid.append(hybrid_gain)
        cst, sst = cst+exact, sst+stage
        if delta >= 0:
            strict_losers.append([off, delta, kcost[-1], vcost[-1]])
    saved = cst-sst
    r = declaration["results"]
    assert r["lifetime"] == {"complete": cst+removable_values, "staged": sst+removable_values}
    assert r["wins"] == sum(x < 0 for x in pairs)
    assert r["p95_delta_bytes"] == p95(pairs)
    assert r["lifetime_delta_bytes"] == -saved
    return dict(wins=r["wins"], ties=pairs.count(0), pairs_p95=p95(pairs),
                lifetime_saved=saved, complete_lifetime=cst, staged_lifetime=sst, raw_writer=writer,
                write_gap=writes_staged-writes_complete, sum_k=sum(kcost), sum_v=sum(vcost),
                max_key_delta=max(kcost), by_pool={p:p95(a) for p,a in pair_by_pool.items()},
                worst_error=largest_error, worst_bound=largest_bound, nonwinning_calls=strict_losers,
                hybrid_complete_saves=sum(hybrid), hybrid_p95=p95([d+h for d,h in zip(pairs,hybrid)]))


def calibrate(pressures):
    prior = {}
    cal = {}
    for t in ("0.0025", "0.005", "0.01", "0.02"):
        d = load(pressures / f"stage-centered-{t}.json.gz")
        grouped = defaultdict(list)
        charges = {}
        for h in d["histories"]:
            for c in h["calls"]:
                arms = c["methods"]
                full, staged = arms["full"]["layer_bytes"], arms["staged"]["layer_bytes"]
                charges[(h["id"], c["offset"])] = staged
                grouped[h["workload"]].append(staged-full)
        assert len(charges) == 66
        if t == "0.005":
            prior = charges
        if t == "0.02":
            assert charges.keys() == prior.keys() and all(v < prior[k] for k,v in charges.items())
        cal[t] = {k:p95(v) for k,v in grouped.items()}
    assert all(cal["0.02"][k] == min(v[k] for v in cal.values()) for k in ("pg19", "ruler"))
    return cal


def main(args):
    native = load(args.repo / "artifacts/kv-cache-reuse/growing-layer0/evidence.json.gz")
    out = {}
    for label, path in (("pg", "pg-full"), ("ruler", "ruler-full"), ("archive", "archive-full"),
                        ("pg", "pg-fixed"), ("pg", "pg-rebuild"), ("ruler", "ruler-rebuild"),
                        ("archive", "archive-rebuild"), ("archive", "archive-capped")):
        doc = load(args.packet / f"trial-{path}.json")
        screen = load(args.packet / f"screen-{label}.json")
        out[path] = recompute(doc, native, screen)
        if path.endswith("full") and args.pressures:
            alt = load(args.pressures / f"sealed-{label}-0.02.json")
            assert alt["key_pressure_budget"] == 0.02
            assert all(alt[k] == doc[k] for k in ("inputs_sha256", "fixture_q_sha256", "seals", "writes"))
            for changed, c in zip(alt["calls"], doc["calls"], strict=True):
                assert all(changed[k] == c[k] for k in ("n","offset","classes","common","spill","pool",
                           "exact_kv","exact_centered","exact_legacy","best_complete_keys"))
                assert changed["groups"][0] == c["groups"][0]
                old_g, new_g = c["groups"][1], changed["groups"][1]
                assert old_g["centered"] == new_g["centered"] and old_g["legacy"] == new_g["legacy"]
                assert new_g["staged"]["opened"] <= old_g["staged"]["opened"]
            out[f"{path}-0.02"] = recompute(alt, native, screen)
    if args.pressures:
        out["calibration_p95"] = calibrate(args.pressures)
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("repo", type=Path)
    cli.add_argument("packet", type=Path)
    cli.add_argument("pressures", type=Path, nargs="?")
    main(cli.parse_args())
