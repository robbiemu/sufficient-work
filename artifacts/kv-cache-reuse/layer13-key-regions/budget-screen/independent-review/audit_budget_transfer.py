#!/usr/bin/env python3
"""Recompute budget-transfer receipts from literal byte bills and verify native spot checks."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

KEY_LINES = {
    "key_read", "synopsis_read", "router_order", "regional_aggregates",
    "regional_priority_and_mask", "nominal_mass_tape", "route_sort_tape",
    "streaming_accumulators",
}
RUNNER_SHA = "c3aa03eba9ab9757cdd983a0279ee3137faa6895fb517467436620655025c6c3"
READER_SHA = "3519282ecec3d6987b76f71c652dc9a2217ed66ee172ce2391448014d3776428"
MARGIN_SHA = "40032bc2ad762a6adc826d12a7944b02d0025c682bae7ec9b1033925e8c9c6a1"
HYBRID_SHA = "b8c70e60c0f8cedbb2228144ca9eb8cdd94914d411dc4590884e89f9eee85f68"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load(path):
    content = path.read_bytes()
    return json.loads(gzip.decompress(content) if path.suffix == ".gz" else content)


def p95(xs):
    xs = sorted(xs)
    return xs[math.ceil(Fraction(95 * len(xs), 100)) - 1]


def aligned(n):
    return 128 * ((n + 127) // 128)


def stats(rows):
    deltas = [r["paid"] - r["static"] for r in rows]
    warm = [r for r in rows if r["phase"] == "warm"]
    by_history = Counter()
    for r, delta in zip(rows, deltas):
        by_history[r["id"]] += delta
    return {
        "invocations": len(rows), "phases": dict(Counter(r["phase"] for r in rows)),
        "wins": sum(x < 0 for x in deltas), "ties": sum(x == 0 for x in deltas),
        "net_delta_B": sum(deltas), "histories_with_lower_bills": sum(x < 0 for x in by_history.values()),
        "history_deltas_B": dict(by_history),
        "paired_p95_delta_B": p95(deltas),
        "paired_p95_delta_pp": 100 * float(p95(Fraction(d, r["raw"]) for d, r in zip(deltas, rows))),
        "warm_paired_p95_delta_pp": 100 * float(p95(Fraction(r["paid"]-r["static"], r["raw"]) for r in warm)),
        "paid_joint_p95_pct": 100 * float(p95(Fraction(r["paid"], r["raw"]) for r in rows)),
        "static_joint_p95_pct": 100 * float(p95(Fraction(r["static"], r["raw"]) for r in rows)),
        "key_p95_pct": 100 * float(p95(Fraction(2*r["key"], r["raw"]) for r in rows)),
        "packed_key_p95_pct": 100 * float(p95(Fraction(2*r["static_key"], r["raw"]) for r in rows)),
        "key_p95_with_publication_pct": 100 * float(p95(Fraction(2*(r["key"]+r["pub"]), r["raw"]) for r in rows)),
        "max_certified_output_error": max(r["bound"] for r in rows),
        "max_observed_output_error": max(r["observed"] for r in rows),
        "max_certified_ordinary_missed_mass": max(r["missed"] for r in rows),
        "closed_tile_lanes": sum(r["closed"] for r in rows),
        "synopsis_publication_B": sum(r["pub"] for r in rows),
    }


def audit_run(directory, specs, archives, manifest_digest, budget, reader_sha):
    run = load(directory / "run.json")
    assert run["cases"] == sorted(specs)
    assert set(p.stem for p in directory.glob("*.json")) == set(specs) | {"run"}
    assert run["regional_budget"] == budget and run["mass_limit"] == .025
    assert run["paid_bits"] == 4 and run["adaptive"] and run["route_fraction"] == .125
    assert run["trust_archive"]
    assert (run["manifest_sha256"], run["replay_sha256"], run["paid_source_sha256"], run["hybrid_sha256"]) == (
        manifest_digest, RUNNER_SHA, reader_sha, HYBRID_SHA,
    )
    assert sha(directory / "hybrid_engine.py") == HYBRID_SHA
    out, cases = [], {}
    for id_, spec in specs.items():
        doc = cases[id_] = load(directory / (id_ + ".json"))
        baseline, baseline_sha = archives[id_]
        controls = {(r["offset"], r["group"]): r for r in baseline["rows"]}
        lookup = {(r["offset"], r["group"]): r for r in doc["rows"]}
        assert len(lookup) == len(doc["rows"])
        valid = set(range(len(spec["query_positions"])))
        selected = set(run["offsets"]) & valid
        for c in baseline["rows"]:
            if c["phase"] == "seal":
                selected |= {c["offset"]-1, c["offset"]}
        assert set(lookup) == {(i, g) for i in selected for g in (0, 1)}
        source = doc["source"]
        assert source["capture_npz_sha256"] == spec["layer_file_sha256"]["layer_13.npz"]
        assert source["operand_sha256_le_u16"] == spec["operand_sha256_le_u16"]["13"]
        assert source["published_receipt_sha256"] == baseline_sha
        assert source["published_source_sha256"] == baseline["source_sha256"]
        assert doc["id"] == id_ and doc["context"] == spec["nominal_context"] and doc["workload"] == spec["workload"]
        for i in sorted(selected):
            one = [lookup[i, g] for g in (0, 1)]
            n = spec["query_positions"][i] + 1
            sealed = ((n - 64) // 128) * 128
            predicted_phase = "cold" if i == 0 else "seal" if sealed > ((n - 65) // 128) * 128 else "warm"
            for g, r in enumerate(one):
                ctl = controls[i, g]
                static = ctl["arms"]["static"]
                paid = r["paid"]
                assert (r["rows"], r["sealed"], r["phase"]) == (ctl["rows"], ctl["sealed"], ctl["phase"]) == (n, sealed, predicted_phase)
                assert sum(static["bill"].values()) == static["bytes"] == r["static_bytes"]
                assert static["bill"]["key_read"] == r["static_key_bytes"]
                assert static["bill"]["value_read"] == r["static_v_bytes"]
                assert (static["mask_sha256"], static["output_sha256"]) == (r["base_mask_sha256"], r["base_output_sha256"])
                assert all(isinstance(x, int) and x >= 0 for x in paid["bill"].values())
                assert sum(paid["bill"].values()) == paid["bytes"]
                assert not paid["fallback"] and "static_retry" not in paid["bill"]
                assert 0 <= paid["observed_max"] <= paid["bound_max"] <= .05
                assert len(paid["ignored_mass"]) == len(paid["missed_mass_upper"]) == 6
                for observed, endpoint in zip(paid["ignored_mass"], paid["missed_mass_upper"]):
                    assert 0 <= observed <= endpoint <= .025
                if g == 0:
                    assert paid["used_static"] and paid["bill"] == static["bill"] and paid["synopsis_write"] == 0
                elif predicted_phase != "warm":
                    bill = dict(static["bill"])
                    bill.update(synopsis_write=paid["synopsis_write"], router_order=aligned(2 * (sealed//128)))
                    assert paid["used_static"] and paid["bill"] == bill
                    assert paid["synopsis_write"] > 0 and paid["closed_pages"] == 0
                else:
                    assert not paid["used_static"] and paid["mass_reopened_pages"] == 0
                    assert not paid["attempt_bound_max"] > .05 and max(paid["attempt_missed_mass_upper"]) <= .025
                    assert paid["attempt_missed_mass_upper"] == paid["missed_mass_upper"]
                    assert "synopsis_write" not in paid["bill"]
                    assert paid["candidates"] == (sealed//128+7)//8
                    assert int.from_bytes(bytes.fromhex(paid["closed_mask_hex"]), "little").bit_count() == paid["closed_pages"] <= paid["candidates"]
                    assert paid["bill"]["key_read"] + paid["key_avoided"] == static["bill"]["key_read"]
                    assert paid["bill"]["append_raw_pair_write"] == static["bill"]["append_raw_pair_write"] == 512
                    for hi, lo, endpoint in zip(paid["closed_shifted_mass_upper"], paid["open_shifted_mass_lower"], paid["missed_mass_upper"]):
                        hi, lo = Fraction(hi), Fraction(lo)
                        assert hi == 0 or Fraction(endpoint) >= hi/(lo+hi)
            r = one[1]
            p, g0 = r["paid"], one[0]
            key = g0["static_key_bytes"] + sum(v for k, v in p["bill"].items() if k in KEY_LINES)
            if predicted_phase == "warm":
                key += p["bill"]["static_read"]
            out.append({"id": id_, "offset": i, "cell": (doc["workload"], doc["context"]), "phase": predicted_phase,
                        "paid": g0["paid"]["bytes"]+p["bytes"], "static": g0["static_bytes"]+r["static_bytes"],
                        "key": key, "static_key": g0["static_key_bytes"]+r["static_key_bytes"], "raw": 1024*n,
                        "bound": max(p["bound_max"], g0["paid"]["bound_max"]),
                        "observed": max(p["observed_max"], g0["paid"]["observed_max"]),
                        "missed": max(p["missed_mass_upper"]), "closed": p["closed_pages"], "pub": p.get("synopsis_write", 0)})
    return out, cases


def compare_margin(with_reserve, zero_reserve):
    changed = Counter()
    different_masks = pair_count = 0
    for id_, ordinary in with_reserve.items():
        variant = zero_reserve[id_]
        assert ordinary["source"] == variant["source"]
        for a, b in zip(ordinary["rows"], variant["rows"], strict=True):
            if a["group"] == 0 or a["phase"] != "warm":
                assert a == b
                continue
            assert {k: v for k, v in a.items() if k != "paid"} == {k: v for k, v in b.items() if k != "paid"}
            p, q = a["paid"], b["paid"]
            for name in ("closed_mask_hex", "closed_pages", "candidates", "key_avoided",
                         "missed_mass_upper", "attempt_missed_mass_upper", "ignored_mass",
                         "closed_shifted_mass_upper", "open_shifted_mass_lower", "mass_reopened_pages"):
                assert p[name] == q[name], (id_, a["offset"], name)
            assert q["bytes"] <= p["bytes"]
            for line in set(p["bill"]) | set(q["bill"]):
                delta = q["bill"].get(line, 0) - p["bill"].get(line, 0)
                if delta:
                    assert line in {"value_read", "spool_read"} and delta < 0
                    changed[line] += delta
            different_masks += p["mask_sha256"] != q["mask_sha256"]
            pair_count += 1
    return {"warm_pairs": pair_count, "different_value_masks": different_masks,
            "changed_bill_total_delta_B": dict(changed)}


def archives(directory, cases, root, manifest_digest):
    out = {}
    for id_ in cases:
        path = directory / (id_ + ".json.gz")
        c = load(path)
        assert c["prompt"] == id_ and c["manifest_sha256"] == manifest_digest
        out[id_] = (c, sha(path))
    assert len({json.dumps(v["source_sha256"], sort_keys=True) for v, _ in out.values()}) == 1
    for source, value in c["source_sha256"].items():
        assert value == (HYBRID_SHA if source == "rebuilt hybrid" else sha(root / source))
    return out


def check_native(native, transfer_cases, budget, verify_reference):
    count = 0
    for path in sorted(native.glob("*.json")):
        if path.name == "run.json":
            continue
        d = load(path)
        assert d["baseline_replayed"]
        expected = transfer_cases[d["id"]]
        assert d["source"] == expected["source"]
        checks = 0
        for a, b in zip(d["rows"], expected["rows"], strict=True):
            for k in ("offset", "phase", "group", "rows", "sealed", "base_mask_sha256",
                      "base_output_sha256", "static_bytes", "static_key_bytes"):
                assert a[k] == b[k]
            p, q = (dict(r["paid"]) for r in (a, b))
            reference = p.pop("stream_reference_check", None)
            q.pop("stream_reference_check", None)
            assert p == q, (budget, d["id"], a["offset"], a["group"])
            if a["group"] == 1 and a["phase"] == "warm":
                if verify_reference:
                    assert all(reference[k] for k in ("same_closures", "same_values", "same_cut", "same_route", "bit_identical_output"))
                else:
                    assert reference is None
                checks += 1
        count += checks
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("transfer_bf16", type=Path)
    parser.add_argument("--source-bf16", type=Path)
    parser.add_argument("--native", type=Path, default=Path(__file__).parent)
    parser.add_argument("--check-original-timestamps", action="store_true")
    args = parser.parse_args()
    packet, checkout = args.packet, args.checkout
    screen = packet / "budget-screen"
    code = packet / "stream-extension"
    variant = screen / "no-value-margin"
    assert sha(code / "region_screen.py") == sha(variant / "region_screen.py") == RUNNER_SHA
    assert sha(code / "reference_regions.py") == sha(variant / "reference_regions.py")
    old = (code / "paid_regions.py").read_bytes()
    text = b"ci.down((e.TARGET-.001)*scale)"
    assert old.count(text) == 1 and old.replace(text, b"ci.down(e.TARGET*scale)") == (variant / "paid_regions.py").read_bytes()
    assert sha(code / "paid_regions.py") == READER_SHA and sha(variant / "paid_regions.py") == MARGIN_SHA
    freeze = load(screen / "freeze.json")
    margin = load(screen / "margin-freeze.json")
    for receipts in (freeze["source_receipts"], margin["anchor_source"]):
        for path, digest in receipts.items():
            assert sha(packet / path) == digest
    assert freeze["transfer_alternatives"] == [.015, .02] and margin["regional_budget"] == .015
    if args.check_original_timestamps:
        for fname, sources, outputs in (
            ("freeze.json", tuple(freeze["source_receipts"]), ("transfer-.015", "transfer-.02")),
            ("margin-freeze.json", tuple(margin["anchor_source"]), ("margin-transfer-.015", "margin-full-.015")),
        ):
            timestamp = (screen / fname).stat().st_mtime_ns
            assert all((packet / path).stat().st_mtime_ns <= timestamp for path in sources)
            assert all(timestamp <= (screen / path / "hybrid_engine.py").stat().st_mtime_ns for path in outputs)

    repo = checkout / "artifacts/kv-cache-reuse"
    source_manifest, transfer_manifest = (repo / x / "manifest.json" for x in ("growing-layer13", "layer13-holdout"))
    source_specs, transfer_specs = ({r["id"]: r for r in load(path)["prompts"]} for path in (source_manifest, transfer_manifest))
    assert len(source_specs) == len(transfer_specs) == 12
    assert not set(source_specs) & set(transfer_specs)
    for column in ("source_token_ids_sha256_le_u32", "prefill_sha256_le_u32"):
        assert not {r[column] for r in source_specs.values()} & {r[column] for r in transfer_specs.values()}
    for captures, specs in ((args.transfer_bf16, transfer_specs), (args.source_bf16, source_specs)):
        if captures is None:
            continue
        for id_, spec in specs.items():
            path = captures / id_ / "layer_13.npz"
            assert sha(path) == spec["layer_file_sha256"]["layer_13.npz"]
            with np.load(path, allow_pickle=False) as capture:
                assert capture["query_positions"].tolist() == spec["query_positions"]
                for key in ("q", "k", "v"):
                    assert capture[key].dtype == np.dtype("<u2")
                    assert hashlib.sha256(capture[key].tobytes(order="C")).hexdigest() == spec["operand_sha256_le_u16"]["13"][key]

    report = {"transfer_manifest": sha(transfer_manifest), "source_manifest": sha(source_manifest),
              "budget_freeze_sha256": sha(screen/"freeze.json"), "margin_freeze_sha256": sha(screen/"margin-freeze.json"),
              "transfer_cases_with_validated_npz_and_qkv": len(transfer_specs),
              "source_cases_with_validated_npz_and_qkv": len(source_specs) if args.source_bf16 else 0,
              "timestamp_check_note": ("Local mtimes agree with the recorded chronology. They do not establish an external commitment."
                                       if args.check_original_timestamps else "Archived receipt digests checked. Original local mtimes were not checked."),
              "source": {}, "full_source": {}, "transfer": {}, "native": {}}
    source_archives = archives(repo / "growing-layer13/calls", source_specs, checkout, sha(source_manifest))
    transfer_archives = archives(packet / "transfer-static", transfer_specs, checkout, sha(transfer_manifest))
    checked = {}
    for scope, manifest, specs, baseline, variants in (
        ("source", source_manifest, source_specs, source_archives,
         [(f"epsilon-{s}", float(s), READER_SHA) for s in (".005", ".01", ".015", ".02")]
         + [("margin-source-.015", .015, MARGIN_SHA)]),
        ("full_source", source_manifest, source_specs, source_archives,
         [("../stream-full", .01, READER_SHA), ("source-.015", .015, READER_SHA),
          ("margin-full-.015", .015, MARGIN_SHA)]),
        ("transfer", transfer_manifest, transfer_specs, transfer_archives,
         [("../stream-transfer", .01, READER_SHA), ("transfer-.015", .015, READER_SHA),
          ("transfer-.02", .02, READER_SHA), ("margin-transfer-.015", .015, MARGIN_SHA)]),
    ):
        for name, budget, reader in variants:
            rows, cases = audit_run(screen/name, specs, baseline, sha(manifest), budget, reader)
            checked[name] = cases
            report[scope][name] = {"all": stats(rows)}
            if scope != "source":
                for workload in ("pg19", "ruler"):
                    for context in (16384, 24576, 32768):
                        report[scope][name][f"{workload}/{context}"] = stats([r for r in rows if r["cell"] == (workload, context)])
    report["margin_changes"] = {
        "source": compare_margin(checked["epsilon-.015"], checked["margin-source-.015"]),
        "full_source": compare_margin(checked["source-.015"], checked["margin-full-.015"]),
        "transfer": compare_margin(checked["transfer-.015"], checked["margin-transfer-.015"]),
        "route_argument": "Nominal masses, denominator and next route order are independent of the changed value mask. The readers also agree on each serialized closure and ordinary mass endpoint.",
    }
    for native in sorted(args.native.glob("native-*")):
        run = load(native/"run.json")
        budget = run["regional_budget"]
        target = ("margin-" if run["paid_source_sha256"] == MARGIN_SHA else "") + ("transfer-" + str(budget)[1:])
        report["native"][native.name] = {
            "matched_warm_regional_rows": check_native(native, checked[target], budget, run["verify_reference"]),
            "matched_original_streaming_reference": run["verify_reference"],
            "run_sha256": sha(native/"run.json"),
        }
    report["examples"] = []
    for case, offset in (("pg19-test-26493-24576", 41), ("pg19-test-30312-32768", 61),
                         ("ruler-niah_multikey_1-seed-41-24576", 56)):
        entry = {"case": case, "offset": offset}
        for name in ("../stream-transfer", "transfer-.015", "transfer-.02", "margin-transfer-.015"):
            row = next(r for r in checked[name][case]["rows"] if r["offset"] == offset and r["group"] == 1)
            paid = row["paid"]
            entry[name] = {
                "paid_delta_vs_static_B": paid["bytes"] - row["static_bytes"],
                "closed_tiles": paid["closed_pages"], "K_bytes_avoided": paid["key_avoided"],
                "paid_V_bytes": paid["bill"]["value_read"],
                "certified_error": paid["bound_max"], "observed_error": paid["observed_max"],
            }
        report["examples"].append(entry)
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
