"""Validate every call and recompute query percentiles and lifetime line totals.

Run without arguments to check the deposited walks, or supply a directory of
fresh lifecycle.py outputs. --export writes a new deposit outside the source.
Uses the standard library. Numerical replay is a separate, stronger check.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json
import math


PACK = Path(__file__).resolve().parent
EVIDENCE = PACK / "evidence"
SIZES = (16384, 32768, 65536)
CASES = tuple(f"{name}-{n}" for name in ("pg19", "ruler") for n in SIZES)
CHECKPOINTS = (0, 127, 255, 383)
BANK = sha256((PACK / "prefill-bank.bin").read_bytes()).hexdigest()
PERCENTILES = ("K_B", "V_B", "joint_B", "coarse_B", "prefix_1_B", "prefix_2_B", "raw_K_B",
               "split_K_B", "split_joint_B", "dense_K_B", "K3_completion_K_B",
               "with_source_B", "random_bits", "proposals", "missed_mass_bound",
               "missed_mass_observed", "error", "guard")


def line(n):
    return ((n + 127) // 128) * 128


def nearest_rank(rows, key, percent):
    return sorted(r[key] for r in rows)[(len(rows)*percent + 99)//100 - 1]


def describe(rows):
    sparse = [r for r in rows if r["issued"]]
    total = lambda key: sum(row[key] for row in rows)
    def comparison(field):
        delta = [r["split_joint_B"] - r[field] for r in rows]
        return dict(wins=sum(d > 0 for d in delta), ties=delta.count(0),
                    total_saving_B=sum(delta), smallest_saving_B=min(delta))
    return dict(calls=len(rows), sparse=len(sparse), dense=len(rows)-len(sparse),
                reasons=dict(Counter(r["reason"] for r in rows if not r["issued"])),
                checked_head_levels=total("reached"), candidate_words=128*total("reached"),
                output_words=512*len(rows), against_split=comparison("joint_B"),
                with_source_against_split=comparison("with_source_B"),
                calls_below_raw_dense_K=sum(r["K_B"] < r["dense_K_B"] for r in rows),
                sparse_skipping=sum(r["skipped"] > 0 for r in sparse),
                sparse_skipped_regions=sum(r["skipped"] for r in sparse),
                sparse_regions=sum(r["regions"] for r in sparse),
                sparse_k3_passes=sum(r["k3_passed"] for r in sparse),
                sparse_observed_at_most_2p5pct=sum(r["missed_mass_observed"] <= .025 for r in sparse),
                all_k3_passes=total("k3_passed"),
                largest_guard=max(r["guard"] for r in rows), largest_error=max(r["error"] for r in rows),
                max_missed_mass_observed=max(r["missed_mass_observed"] for r in rows),
                query_totals={k: total(k) for k in ("K_B", "V_B", "joint_B", "norm_B", "split_K_B",
                              "split_joint_B", "with_source_B", "random_bits", "proposals", "dense_K_B")},
                p50={k: nearest_rank(rows, k, 50) for k in PERCENTILES},
                p95={k: nearest_rank(rows, k, 95) for k in PERCENTILES})


def check_row(r, nominal, offset):
    n = nominal - 447 + offset
    m = (n - 64)//128*128
    w = 4 if nominal == SIZES[0] else 8
    pages, regions = m//128, m//w
    phase = min(CHECKPOINTS, key=lambda t: abs(offset-t)) + nominal-448
    assert (r["nominal"], r["offset"], r["visible"], r["pool"]) == (nominal, offset, n, m)
    assert r["regions"] == regions and r["phase"] == phase
    assert r["issued"] in (0, 1) and r["k3_passed"] in (0, 1)
    assert r["issued"] == int(not r["reason"])
    stops = r["levels"].split("/")
    assert len(stops) == 4 and ("-" in stops) == (not r["issued"])
    assert all(s in ("-", "0", "1", "2", "3", "4") for s in stops)
    assert r["reached"] == sum(5 if s == "-" else int(s)+1 for s in stops)
    assert all(len(bytes.fromhex(r[k])) == 32 for k in
               ("output_sha256", "transcript_sha256", "mark_sha256"))
    assert r["norm_B"] == r["split_norm_B"] == 128
    assert r["V_B"] == r["split_V_B"] and r["dense_K_B"] == 256*n
    assert r["V_B"] % 256 == r["raw_K_B"] % 256 == 0
    assert 256*(n-m+1) <= r["V_B"] <= r["raw_K_B"] <= 256*n
    assert r["joint_B"] == r["K_B"] + r["V_B"]
    assert r["split_joint_B"] == r["split_K_B"] + r["V_B"]
    coarse = 128 + 33024 + 2688 + 512*pages + line(4*pages) + line(16*regions)
    assert r["coarse_B"] == coarse
    p1, p2 = r["prefix_1_B"], r["prefix_2_B"]
    assert p1 % 128 == p2 % 128 == r["split_K_B"] % 128 == 0
    assert 0 <= p2 <= p1 <= 32*m
    assert r["K_B"] == coarse + p1 + p2 + r["raw_K_B"]
    assert 0 <= r["skipped"] <= regions and 0 <= r["proposals"] <= m-1
    touched = regions - r["skipped"]
    assert touched <= p1//128 <= min(r["proposals"], touched*w//4)
    assert 32*r["proposals"] <= p1
    assert r["random_bits"] >= 0 and r["random_bits"] % 64 == 0
    assert r["with_source_B"] == r["joint_B"] + line(r["random_bits"]//8)
    assert 0 <= r["missed_mass_observed"] <= r["missed_mass_bound"] <= 1
    assert bool(r["k3_passed"]) == (r["missed_mass_bound"] <= .025)
    missing = 0 if r["k3_passed"] else 256*n-r["raw_K_B"]
    assert r["K3_completion_K_B"] == r["K_B"] + missing
    assert 0 <= r["guard"] <= .05 and 0 <= r["error"] <= .05
    if r["issued"]:
        assert r["raw_K_B"] <= 256*(n-m+1) + 8*p2
    else:
        assert r["reason"] == "grid exhaustion"
        assert r["V_B"] == r["raw_K_B"] == n*256 and r["k3_passed"]
        assert r["error"] <= r["guard"] <= math.nextafter(.00541, math.inf)


def check_checkpoint(r, case):
    """Bind compact rows to detailed receipts, including dense and wide-dot regressions."""
    full = json.loads((EVIDENCE / f"{case}-{r['offset']}.json").read_bytes())
    a, b, pop = full["reader"], full["split"], full["population"]
    assert full["case"] == case and full["bank_sha256"] == BANK
    assert full["offset"] == r["offset"] and a["phase"] == r["phase"]
    assert a["seed"] == 2026121117 + r["visible"] - 65216
    assert a["output_sha256"] == r["output_sha256"]
    assert sha256(bytes.fromhex("".join(a["output_hex"]))).hexdigest() == a["output_sha256"]
    assert pop["complete_mark_sha256"] == r["mark_sha256"] and pop["mpfr_bits"] == 192
    assert pop["reached_head_levels"] == r["reached"]
    assert pop["verified_candidate_words"] == 128*r["reached"] and pop["verified_output_words"] == 512
    assert r["guard"] == max(a["rms_upper"]) and r["error"] == max(pop["realized_rms_upper"])
    assert a["random"]["proposals"] == r["proposals"] and a["random"]["random_bits"] == r["random_bits"]
    assert bool(r["issued"]) == a["issued"] == (not b["fallback"]["taken"])
    assert r["levels"] == "/".join(str(i) if i is not None else "-" for i in a["stops"])
    for field in ("K_B", "V_B", "norm_B", "joint_B"):
        assert r[field] == a["traffic"][field] and r["split_"+field] == b[field]
    seq = [(stage["level"], c["head"], c["hit_sha256"], c["heavy_sha256"])
           for stage in a["attempts"] for c in stage["checks"]]
    body = [seq, a["traffic"]["address_sha256"], b["sparse"]["line_ids_sha256"]]
    assert sha256(json.dumps(body, sort_keys=True).encode()).hexdigest() == r["transcript_sha256"]
    return full["layer_sha256"]


def lifecycle(meta, rows):
    """Reconstruct projection writes, boundary reads, merge and residency from geometry."""
    first, last = rows[0], rows[-1]
    n, m = last["visible"], last["pool"]
    cold = first["pool"]
    pools = list(range(cold, m+1, 128))
    phases = 12 if meta["case"] == "nested" else 4
    bank = 33024 + phases*2688
    old = previous = merge = 0
    read, write, merged = 0, bank, []
    for pool in pools:
        w = 4 if pool < 16384 else 8
        read += bank + 128*(old > 0)
        write += 128 + 512*((pool-old)//128) + (pool-old)*64
        read += 128*bool((old//128*4) % 128)
        write += line(pool//128*4) - 128*((old//128*4)//128)
        if old and previous != w:
            merged.append(pool)
            merge += phases*line(old//previous*16)
            write += phases*line(pool//w*16)
        else:
            read += phases*128*bool((old//w*16) % 128)
            write += phases*(line(pool//w*16) - 128*((old//w*16)//128))
        old, previous = pool, w
    read += merge
    a, b = meta["dyadic"], meta["split"]
    assert a["index_write_B"] == write and a["index_read_B"] == read
    assert a["old_node_merge_B"] == merge and a["merged_at"] == merged and not a["reindexed_at"]
    assert a["seals"] == b["seals"] == len(pools) == (388 if phases == 12 else 4)
    assert a["raw_K_append_B"] == a["raw_V_append_B"] == b["raw_V_append_B"] == 256*n
    assert b["raw_K_append_B"] == (n-cold)*256
    norm = (len(pools)*2-1)*128
    assert a["common_norm_B"] == b["common_norm_B"] == norm
    assert a["fused_B"] == n*512 + read + write + norm
    assert b["fused_B"] == (2*n-cold)*256 + b["directory_read_B"] + b["codec_write_B"] + norm
    assert b["sealed_resident_B"] + b["directory_read_B"] == b["codec_write_B"]
    assert a["unfused_B"]-a["fused_B"] == b["unfused_B"]-b["fused_B"] == m*512
    # Physical serialized extents exclude workspace, uninitialized reserves and the unused phases.
    index = (bank + 128 + m*64 + m//128*512 + line(m//128*4)
             + phases*line(m//previous*16))
    reserved = (bank + 128 + n*64 + n//128*512 + line(n//128*4)
                + phases*line(n//4*16))
    dyadic_q = sum(r["joint_B"]+r["norm_B"] for r in rows)
    split_q = sum(r["split_joint_B"]+r["split_norm_B"] for r in rows)
    source = sum(r["with_source_B"]-r["joint_B"] for r in rows)
    dense_q = 2*sum(r["dense_K_B"] for r in rows)
    falls = [r for r in rows if not r["issued"]]
    return dict(cold_visible=first["visible"], final_visible=n, cold_sealed=cold, final_sealed=m,
                appended_after_cold=n-first["visible"], seals=len(pools), phases=phases,
                dyadic_resident_B=n*512+index+128, dyadic_reserve_B=n*512+reserved+128,
                split_resident_B=b["sealed_resident_B"]+(n-m)*256+n*256+128,
                raw_dense_resident_B=n*512, query_incl_norm_B=dyadic_q,
                split_query_incl_norm_B=split_q, raw_dense_query_B=dense_q, source_lines_B=source,
                fallback_query_B=sum(r["joint_B"]+r["norm_B"] for r in falls),
                split_fallback_query_B=sum(r["split_joint_B"]+r["split_norm_B"] for r in falls),
                writer_fused_B=a["fused_B"], split_writer_fused_B=b["fused_B"],
                writer_unfused_B=a["unfused_B"], split_writer_unfused_B=b["unfused_B"],
                fused_B=a["fused_B"]+dyadic_q, split_fused_B=b["fused_B"]+split_q,
                fused_with_source_B=a["fused_B"]+dyadic_q+source,
                unfused_B=a["unfused_B"]+dyadic_q, split_unfused_B=b["unfused_B"]+split_q,
                raw_dense_lifetime_B=dense_q+n*512)


def stream(source, stem):
    path = source / (stem+".jsonl")
    return path.read_bytes() if path.is_file() else gzip.decompress(path.with_suffix(".jsonl.gz").read_bytes())


def pretty(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def collect(source, export=None):
    history, life, hashes, episodes = {}, {}, {}, {}
    native, scheduled, exits = [], [], []
    if export:
        export.mkdir(parents=True, exist_ok=True)
    for case in (*CASES, "nested"):
        is_nested = case == "nested"
        sizes = SIZES if is_nested else (int(case.split("-")[1]),)
        count = 384*len(sizes)
        stem = f"{case}-0-{count}"
        body = stream(source, stem)
        meta_file = stem+".json"
        meta = json.loads((source/meta_file).read_bytes())
        assert meta["case"] == case and meta["bank"] == BANK
        assert not meta["scheduled"] and meta["start"] == 0 and meta["end"] == count
        hashes[case] = sha256(body).hexdigest()
        rows = [json.loads(row) for row in body.splitlines()]
        assert len(rows) == count
        if is_nested:
            receipt = json.loads((EVIDENCE / "nested.json").read_bytes())
            assert meta["source"] == receipt["archive_sha256"]
        for i, r in enumerate(rows):
            offset = i%384
            check_row(r, sizes[i//384], offset)
            if not r["issued"]:
                exits.append(dict(case=case, nominal=r["nominal"], offset=offset,
                                  reason=r["reason"], joint_B=r["joint_B"], split_joint_B=r["split_joint_B"]))
            if not is_nested and offset in CHECKPOINTS:
                assert check_checkpoint(r, case) == meta["source"]
                scheduled.append(r)
            elif (case, offset) in (("ruler-65536", 65), ("ruler-32768", 354)):
                assert check_checkpoint(r, case) == meta["source"]
            elif is_nested and i == 969:
                assert r == json.loads((EVIDENCE / "nested-969-970.jsonl").read_bytes())
        if is_nested:
            episodes = {str(n): describe(rows[384*i:384*(i+1)]) for i, n in enumerate(sizes)}
        else:
            native.extend(rows)
        history[case] = describe(rows)
        life[case] = lifecycle(meta, rows)
        if export:
            (export/meta_file).write_bytes(pretty(meta))
            (export/(stem+".jsonl.gz")).write_bytes(gzip.compress(body, compresslevel=9, mtime=0))
    assert len(scheduled) == 24 and len(native) == 2304
    life["six_separate"] = {key: sum(life[case][key] for case in CASES)
                            for key in life[CASES[0]] if key.endswith("_B") or key == "seals"}
    return dict(bank_sha256=BANK, jsonl_sha256=hashes, histories=history, nested_windows=episodes,
                six_separate=describe(native), scheduled=describe(scheduled), lifecycle=life,
                fallbacks=exits)


def report(result):
    print("case             calls   dense  cheaper  skipped    p95 K    p95 joint   split p95    fused total    split total")
    for case, stats in [*result["histories"].items(), ("six_separate", result["six_separate"])]:
        life, p = result["lifecycle"][case], stats["p95"]
        print(f"{case:16} {stats['calls']:5} {stats['dense']:7} {stats['against_split']['wins']:8}"
              f" {stats['sparse_skipping']:8} {p['K_B']:8} {p['joint_B']:12} {p['split_joint_B']:11}"
              f" {life['fused_B']:14} {life['split_fused_B']:14}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("source", nargs="?", type=Path, default=EVIDENCE/"walk")
    p.add_argument("--export", type=Path, help="write compressed walks and summary into an empty folder")
    args = p.parse_args()
    if args.export and args.export.exists() and any(args.export.iterdir()):
        p.error("export requires a new or empty directory")
    result = collect(args.source, args.export)
    if args.export:
        (args.export/"summary.json").write_bytes(pretty(result))
    else:
        assert result == json.loads((EVIDENCE/"walk/summary.json").read_bytes()), "changed summary or replay hashes"
    report(result)
