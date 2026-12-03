"""Replay the restricted fixture and independently audit the fixed-point bridge."""

from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy
import struct

from outward_mass import (
    Bounds, PAGE_ROWS, UNIT, UNSUPPORTED, ZERO, closed_margin, coefficients,
    count_floor, gain_upper, mass_upper, seal, weights_for_bf16,
)


HERE = Path(__file__).resolve().parent
ARTIFACTS = HERE.parents[1]
FIXTURE = runpy.run_path(str(HERE / "rekv-fixture.py"))
KEY_WORD = (0xC000, 0xBF80, 0, 0x3F80, 0x4000)
KEYS = range(-2, 3)
TARGET_DENOMINATOR = 20
BF16_QUERY = 0x3F31


def pack_keys(keys):
    return struct.pack(f"<{len(keys)}H", *(KEY_WORD[k + 2] for k in keys))


@lru_cache(maxsize=None)
def reference_exp(x):
    """An independent rational oracle using exact Taylor terms and a geometric tail."""
    if x < 0:
        lo, hi = reference_exp(-x)
        return 1 / hi, 1 / lo
    term = total = F(1)
    for j in range(1, 65):
        term = term * x / j
        total += term
    return total, total + (term * x / 65) / (1 - x / 66)


def reference_mass(keys, weights):
    return tuple(sum(weights[k + 2][side] for k in keys) for side in range(2))


def shifted_reference_margin(keys, weights):
    high = max(abs(k) for k in keys)
    return tuple(len(keys) * ((weights[2 + high][s] + weights[2 - high][s]) / 2 - 1)
                 for s in range(2))


def replay_group(full, weights, oracle_weights):
    pages = [full, FIXTURE["SHORT"]]
    raw = [pack_keys(page) for page in pages]
    level = dict(zip(KEY_WORD, KEYS, strict=True))
    # Model an existing closed header for this scalar fixture, made once from the raw rows.
    headers = [bytes((len(page) // 2, max(abs(level[word]) for (word,) in struct.iter_unpack("<H", page))))
               for page in raw]
    packed, scans = zip(*(seal(page) for page in raw), strict=True)
    counts = [n for n, _ in headers]
    suffix = FIXTURE["SUFFIX"]
    z0 = (suffix + sum(counts)) * UNIT
    margins = [closed_margin(weights, n, max_abs) for n, max_abs in headers]
    cap_args = coefficients(weights)
    uppers = [mass_upper(code, n, cap_args) for code, n in zip(packed, counts, strict=True)]
    feature_gains = [gain_upper(cap, n, m) for cap, n, m in zip(uppers, counts, margins, strict=True)]
    lookup = dict(zip(KEY_WORD, weights, strict=True))
    exact_mass_hi = [sum(lookup[word].hi for (word,) in struct.iter_unpack("<H", page))
                     for page in raw]
    gained = [gain_upper(cap, n, m) for cap, n, m in zip(exact_mass_hi, counts, margins, strict=True)]
    floors = {
        "margin_only": count_floor(z0, margins, [ZERO] * len(pages), [m.hi for m in margins]),
        "packed_features": count_floor(z0, margins, [ZERO] * len(pages), feature_gains),
        "exact_mass_diagnostic": count_floor(z0, margins, [ZERO] * len(pages), gained),
    }
    ref_mass = [reference_mass(page, oracle_weights) for page in pages]
    ref_margin = [shifted_reference_margin(page, oracle_weights) for page in pages]
    dense_min = suffix + sum(z[0] for z in ref_mass)
    assert all(F(cap, UNIT) >= z[1] for cap, z in zip(uppers, ref_mass, strict=True))
    for n, mass, margin, g in zip(counts, ref_mass, margins, feature_gains, strict=True):
        assert mass[1] - n <= F(g, UNIT) <= F(margin.hi, UNIT)
    by_count = []
    for k in range(len(pages) + 1):
        bounds = []
        for opened_ids in combinations(range(len(pages)), k):
            left = set(range(len(pages))) - set(opened_ids)
            z_lo, z_hi = tuple(suffix + sum(ref_mass[i][s] for i in opened_ids) + sum(counts[i] for i in left)
                               for s in range(2))
            m_lo, m_hi = tuple(sum(ref_margin[i][s] for i in left) for s in range(2))
            low = 2 * F(m_lo, z_hi + m_lo)
            high = 2 * F(m_hi, z_lo + m_hi)
            dense_max = suffix + sum(z[1] for z in ref_mass)
            error_hi = F(suffix, z_lo) - F(suffix, dense_max) if left else 0
            assert z_lo <= dense_min and error_hi <= low
            assert F(floors["margin_only"][k], UNIT) <= F(floors["packed_features"][k], UNIT)
            assert F(floors["packed_features"][k], UNIT) <= F(floors["exact_mass_diagnostic"][k], UNIT) <= low
            bounds.append((low, high))
        by_count.append((min(lo for lo, _ in bounds), min(hi for _, hi in bounds)))
    return {
        "sidecar_hex": [x.hex() for x in packed],
        "mass_upper_q32_integers": uppers,
        "gain_upper_q32_integers": feature_gains,
        "one_open_floor": {key: v[1] / UNIT for key, v in floors.items()},
        "floor_q32_integers": floors,
        "one_open_strictly_rejected": {key: v[1] * TARGET_DENOMINATOR > UNIT
                                      for key, v in floors.items()},
        "reference_smallest_eq4_by_count": [f"{float(lo):.14f}" for lo, _ in by_count],
        "reference_one_open_exact_if_rational": str(by_count[1][0]) if by_count[1][0] == by_count[1][1] else None,
        "incremental_logical_bytes": {
            "seal_bf16_key_read": 2 * sum(scans),
            "seal_sidecar_write": sum(map(len, packed)),
            "query_sidecar_read_shared_by_six_heads": sum(map(len, packed)),
            "query_raw_prompt_keys_for_exact_mass_diagnostic": sum(map(len, raw)),
            "query_raw_prompt_keys_for_packed_bound": 0,
            "query_additional_reads_for_margin_only": 0,
        },
        "shared_scalar_fixture_base_logical_bytes": {
            "seal_bf16_key_read": sum(map(len, raw)),
            "seal_write": sum(map(len, headers)),
            "query_read": sum(map(len, headers)),
        },
        "seal_words_validated": sum(scans),
    }


def audit_profiles():
    # Enumerate every centered multiset up through 32 rows, independent of the left-to-right seal.
    q_codes = (0, 1, BF16_QUERY, BF16_QUERY | 0x8000, 0x3F80, 0xBF80)
    queries = (F(0), F(1, 2**133), F(177, 256), -F(177, 256), F(1), -F(1))
    configs = []
    for code, q in zip(q_codes, queries, strict=True):
        weights = weights_for_bf16(code)
        reference = [reference_exp(q * k) for k in KEYS]
        for bound, (lo, hi) in zip(weights, reference, strict=True):
            assert F(bound.lo, UNIT) <= lo <= hi <= F(bound.hi, UNIT)
        # Round each independent oracle edge outward in 64 fractional bits.
        ref_hi64 = [-(-hi.numerator * 2**64 // hi.denominator) for _, hi in reference]
        configs.append((coefficients(weights), ref_hi64))
    profiles = 0
    for n_m2 in range(PAGE_ROWS // 2 + 1):
        for n_p2 in range(PAGE_ROWS // 2 + 1):
            for n_m1 in range(PAGE_ROWS + 1 - n_m2 - n_p2):
                n_p1 = 2 * (n_m2 - n_p2) + n_m1
                if n_p1 < 0:
                    continue
                nonzero = n_m2 + n_m1 + n_p1 + n_p2
                nonzero_keys = [-2] * n_m2 + [-1] * n_m1 + [1] * n_p1 + [2] * n_p2
                for n in range(max(1, nonzero), PAGE_ROWS + 1):
                    n_0 = n - nonzero
                    packed, scans = seal(pack_keys(nonzero_keys + [0] * n_0))
                    assert packed != UNSUPPORTED and scans == n
                    counts = (n_m2, n_m1, n_0, n_p1, n_p2)
                    for terms, ref_hi64 in configs:
                        cap = mass_upper(packed, n, terms)
                        independent_hi = sum(count * weight for count, weight in zip(counts, ref_hi64, strict=True))
                        assert cap << 32 >= independent_hi
                    profiles += 1
    outside_domain = struct.pack("<3H", 0x8000, 0x3F00, 0)
    assert seal(outside_domain) == (UNSUPPORTED, 2)
    assert seal(pack_keys([1])) == (UNSUPPORTED, 1)
    assert mass_upper(UNSUPPORTED, 1, configs[0][0]) is None
    assert gain_upper(None, 1, Bounds(1, 2)) == 2
    assert seal(struct.pack("<H", 0x8000)) == (b"\x00\x00", 1)
    assert weights_for_bf16(0x8000) == weights_for_bf16(0)
    return {"centered_profiles": profiles, "query_words": [hex(q) for q in q_codes],
            "mass_checks": profiles * len(queries), "fallback_cases": 2}


def audit_nonzero_distortion():
    # A fixed rational algebra check where the three optimistic extrema choose different pages.
    margins = (F(2), F(5, 2), F(3))
    distortions = (F(9, 10), F(1), F(1, 2))
    gains = (F(1), F(2), F(1, 2))
    margin_bounds = [Bounds(int(x * UNIT), -(-x * UNIT // 1)) for x in margins]
    distortion_bounds = [Bounds(int(x * UNIT), -(-x * UNIT // 1)) for x in distortions]
    z0 = 13
    counts = range(len(gains))
    endpoints = count_floor(z0 * UNIT, margin_bounds, distortion_bounds, [int(g * UNIT) for g in gains])
    checked = 0
    for k, lower in enumerate(endpoints):
        for opened in combinations(counts, k):
            z = z0 + sum(gains[i] for i in opened)
            m = sum(margins[i] for i in counts if i not in opened)
            d = sum(distortions[i] for i in counts if i not in opened)
            assert F(lower, UNIT) <= 2 * (F(m, z + m) + F(d, z))
            checked += 1
    return checked


def archive_gate():
    floor_file = ARTIFACTS / "kv_refinekv_order_floor.json"
    exception_file = ARTIFACTS / "kv_refinekv_order_floor_exceptions.json"
    ledger_file = ARTIFACTS / "kv_decoder_refinekv_rescore_ladder_groups.jsonl.gz"
    manifest_file = ARTIFACTS / "kv_decoder_context_ladder_manifest.json"
    sources = (floor_file, exception_file, ledger_file, manifest_file)
    source_sha256 = {path.name: sha256(path.read_bytes()).hexdigest() for path in sources}
    floor = json.loads(floor_file.read_text())
    exceptions = json.loads(exception_file.read_text())
    assert source_sha256[floor_file.name] == exceptions["floor_sha256"]
    assert source_sha256[manifest_file.name] == exceptions["ladder_manifest_sha256"]
    by_id = {tuple(r["identity"]): r for r in floor["groups"]}
    resolved = {tuple(r["identity"]): r for r in exceptions["exceptions"]}
    known_exceptions = {identity for identity, row in by_id.items()
                        if row["least_possible_open_pages_by_bound"]["box/true_mass_gain"] < row["prefill_pages"]}
    assert known_exceptions == resolved.keys()
    savings = []
    min_gap = None
    seen = set()
    with gzip.open(ledger_file, "rt") as f:
        for line in f:
            row = json.loads(line)
            identity = tuple(str(row[key]) for key in ("cohort", "workload", "prompt", "layer", "position", "kv_group"))
            assert identity not in seen and by_id[identity]["source_layer_sha256"] == row["layer_sha256"]
            seen.add(identity)
            ledger = row["methods"]["fixed"]["ledger"]
            assert ledger["raw_bf16_bytes"] == row["dense_bytes"] == 512 * (row["position"] + 1)
            opened = resolved.get(identity, {}).get("minimum_open_prompt_rows", row["prefill"])
            saved = 512 * (row["prefill"] - opened)
            gap = ledger["header_bytes"] - saved
            min_gap = gap if min_gap is None else min(min_gap, gap)
            assert gap > 0
            if saved:
                savings.append({"identity": identity, "most_rows_saved": saved // 512,
                                "optimistic_raw_saved_bytes": saved,
                                "existing_header_bytes": ledger["header_bytes"],
                                "bytes_over_dense_with_header_only": gap})
    assert seen == by_id.keys()
    assert len(savings) == 4
    return {
        "evidence": "archived binary64 exact-centroid published-box Eq. 4, per-group logical ledger",
        "sources_sha256": source_sha256,
        "groups": len(seen), "forced_dense_by_relaxed_floor": len(seen) - len(resolved),
        "forced_dense_after_subset_enumeration": len(seen) - len(savings),
        "most_possible_raw_bytes_saved_any_group": max(r["optimistic_raw_saved_bytes"] for r in savings),
        "minimum_bytes_over_dense_even_counting_only_raw_and_existing_header": min_gap,
        "groups_below_dense_even_counting_only_raw_and_existing_header": 0,
        "possible_skips": savings,
    }


def main():
    ideal = [F(2)**k for k in KEYS]
    ideal_fixed = [Bounds(int(x * UNIT), int(x * UNIT)) for x in ideal]
    q_exact = F(177, 256)
    bf16_fixed = weights_for_bf16(BF16_QUERY)
    results = {}
    for name, keys in FIXTURE["CASES"].items():
        results[name] = {
            "ideal_log2": replay_group(keys, ideal_fixed, [(w, w) for w in ideal]),
            "bf16_177_over_256": replay_group(keys, bf16_fixed, [reference_exp(q_exact * k) for k in KEYS]),
        }
    assert results["interior"]["ideal_log2"]["reference_one_open_exact_if_rational"] == "12/235"
    assert results["endpoints"]["ideal_log2"]["reference_one_open_exact_if_rational"] == "1/20"
    assert results["interior"]["ideal_log2"]["floor_q32_integers"]["packed_features"][1] == 8 * UNIT // 157
    assert results["endpoints"]["ideal_log2"]["floor_q32_integers"]["packed_features"][1] == UNIT // 20
    for arm in ("ideal_log2", "bf16_177_over_256"):
        assert results["interior"][arm]["one_open_strictly_rejected"] == {
            "margin_only": False, "packed_features": True, "exact_mass_diagnostic": True,
        }
        assert all(not rejected for rejected in results["endpoints"][arm]["one_open_strictly_rejected"].values())
    print(json.dumps({"fixture": results, "key_domain_audit": audit_profiles(),
                      "nonzero_distortion_subsets_checked": audit_nonzero_distortion(),
                      "real_trace_gate": archive_gate()}, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
