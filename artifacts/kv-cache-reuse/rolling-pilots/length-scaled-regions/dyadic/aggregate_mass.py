"""Validate the ordinary-mass extension against the frozen main walk.

The bundled JSONL rows are sufficient for these counts. Revalidating the
numerical bounds from the original operands requires mass_walk.py.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import gzip
import json

from aggregate import BANK, CASES, CHECKPOINTS, EVIDENCE, SIZES, line, nearest_rank, pretty, stream


def compare_row(core, mass):
    for k in ("visible", "nominal", "offset", "output_sha256"):
        assert mass[k] == core[k]
    assert mass["source_bits"] == core["random_bits"]
    assert mass["primary_K_B"] == core["K_B"] and mass["primary_proposals"] == core["proposals"]
    assert mass["mark_stop"] == [None if x == "-" else int(x) for x in core["levels"].split("/")]
    assert mass["K_B"] == core["K_B"] + mass["extra_K_B"] and mass["extra_K_B"] >= 0
    n, m = core["visible"], core["pool"]
    assert mass["original_rows"] + mass["unopened"] == n
    assert 0 <= mass["extra_rows"] <= mass["original_rows"] <= n
    assert mass["original_rows"] == core["raw_K_B"]//256 + mass["extra_rows"]
    u, v = mass["prefix_B"]
    assert u % 128 == v % 128 == 0
    assert core["prefix_1_B"] <= u <= 32*m and core["prefix_2_B"] <= v <= u
    assert mass["K_B"] == core["coarse_B"] + u + v + mass["original_rows"]*256
    assert len(bytes.fromhex(mass["raw_digest"])) == 32
    assert 0 <= mass["whole_skips"] <= core["skipped"]
    assert mass["whole_skips"]*(m//core["regions"]) <= mass["unopened"]
    assert len(mass["upper"]) == len(mass["observed"]) == 4
    for observed, upper in zip(mass["observed"], mass["upper"]):
        assert 0 <= observed <= upper and Fraction(upper) <= Fraction(1,40)
    if not core["issued"]:
        assert mass["reason"] == "primary dense" and mass["unopened"] == mass["extra_K_B"] == 0
    elif core["k3_passed"]:
        assert mass["reason"] == "initial" and mass["extra_K_B"] == 0
    elif mass["reason"] == "mass scan":
        assert mass["original_rows"] == n
    else:
        assert mass["reason"] == "refined" and len(mass["ticks"]) == 4
        assert all(0 <= x < 2**40 for x in mass["ticks"])
        assert len(mass["stage_skips"]) == 3 and min(mass["stage_skips"]) >= 0
        assert sum(mass["stage_skips"]) == mass["unopened"]
    return dict(**mass, dense_K_B=n*256, incl_norm_B=mass["K_B"]+core["norm_B"],
                incl_norm_source_B=mass["K_B"]+core["norm_B"]+line(mass["source_bits"]//8),
                primary_plus_raw_scan_B=core["K3_completion_K_B"])


def describe(rows):
    keys = ("K_B", "extra_K_B", "dense_K_B", "incl_norm_B", "incl_norm_source_B",
            "primary_K_B", "primary_plus_raw_scan_B", "original_rows", "unopened", "whole_skips")
    return dict(calls=len(rows), reasons=dict(Counter(r["reason"] for r in rows)),
                below_dense=sum(r["K_B"] < r["dense_K_B"] for r in rows),
                below_dense_incl_norm_source=sum(r["incl_norm_source_B"] < r["dense_K_B"] for r in rows),
                calls_with_whole_skips=sum(r["whole_skips"] > 0 for r in rows),
                skipped_whole_regions=sum(r["whole_skips"] for r in rows),
                open_all=sum(r["unopened"] == 0 for r in rows),
                largest_upper=max(max(r["upper"]) for r in rows),
                largest_observed=max(max(r["observed"]) for r in rows),
                total={k: sum(r[k] for r in rows) for k in keys},
                p50={k: nearest_rank(rows, k, 50) for k in keys},
                p95={k: nearest_rank(rows, k, 95) for k in keys})


def collect(source, primary, export=None):
    cases, windows, native, hashes, scheduled = {}, {}, [], {}, []
    if export:
        export.mkdir(parents=True, exist_ok=True)
    for case in (*CASES, "nested"):
        size = 1152 if case == "nested" else 384
        stem = f"{case}-0-{size}"
        original = stream(primary, stem).splitlines()
        meta = json.loads((primary / (stem+".json")).read_bytes())
        body = stream(source, case+"-mass")
        hashes[case] = sha256(body).hexdigest()
        records = body.splitlines()
        assert len(original) == len(records) == size
        rows = []
        for old, fresh in zip(original, records):
            core, mass = json.loads(old), json.loads(fresh)
            r = compare_row(core, mass)
            rows.append(r)
            if r["offset"] in CHECKPOINTS:
                name = f"{case}-{r['nominal']}-{r['offset']}-mass.json"
                data = (source/name).read_bytes()
                check = json.loads(data)
                assert check["source"] == meta["source"] and check["bank"] == meta["bank"] == BANK
                assert check["row"] == mass
                t = check["detail"]["traffic"]
                assert t["K_B"] == r["K_B"] and t["V_B"] == core["V_B"] and t["norm_B"] == core["norm_B"]
                assert t["address_sha256"]["K_rows"] == r["raw_digest"]
                assert check["detail"]["upper"] == r["upper"]
                if case != "nested":
                    scheduled.append(r)
                if export:
                    (export/name).write_bytes(data)
        if case == "nested":
            for j, n in enumerate(SIZES):
                windows[str(n)] = describe(rows[j*384:(j+1)*384])
        else:
            native.extend(rows)
        cases[case] = describe(rows)
        if export:
            (export/(case+"-mass.jsonl.gz")).write_bytes(gzip.compress(body, compresslevel=9, mtime=0))
    assert len(scheduled) == 24 and len(native) == 2304
    return dict(histories=cases, nested_windows=windows, six_separate=describe(native),
                scheduled=describe(scheduled), jsonl_sha256=hashes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument("source", nargs="?", type=Path, default=EVIDENCE/"mass")
    p.add_argument("--primary", type=Path, default=EVIDENCE/"walk")
    p.add_argument("--export", type=Path, help="deposit in a new or empty folder")
    args = p.parse_args()
    if args.export and args.export.exists() and any(args.export.iterdir()):
        p.error("export requires a new or empty directory")
    summary = collect(args.source, args.primary, args.export)
    if args.export:
        (args.export/"summary.json").write_bytes(pretty(summary))
    else:
        assert summary == json.loads((EVIDENCE/"mass/summary.json").read_bytes()), "mass replay differs"
    print("case             calls  all-open   cheaper     p95 K     dense K    p95 + source & norm")
    for name, h in summary["histories"].items():
        a = h["p95"]
        print(f"{name:16} {h['calls']:5} {h['open_all']:9} {h['below_dense']:9} {a['K_B']:9}"
              f" {a['dense_K_B']:11} {a['incl_norm_source_B']:22}")
