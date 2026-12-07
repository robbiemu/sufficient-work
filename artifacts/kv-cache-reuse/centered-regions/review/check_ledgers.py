"""Verify native pins, independently reconstruct aligned reads, and recompute paired results."""
import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import ceil, isfinite, sqrt
from pathlib import Path
from statistics import median
import struct
import sys
import zlib

import numpy as np


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def words(array):
    return sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def decode(array):
    return (array.astype("<u4") << 16).view("<f4").astype("f8")


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def align(n):
    return (int(n) + 127) // 128 * 128


def packed_bytes(array):
    """Model every 512-row wire page, including its mode byte and directory."""
    charge = align(8 * (ceil(len(array) / 512) + 1))
    for a in range(0, len(array), 512):
        row = array[a:a + 512]
        if row.dtype.itemsize == 2:
            byte_planes = ((row.T & 255).astype("u1"), (row.T >> 8).astype("u1"))
        else:
            byte_planes = (row.T >> 4, row.T & 15)
        transform = [row.tobytes(), row.T.tobytes(), b"".join(p.tobytes() for p in byte_planes)]
        lengths = [len(transform[0])] + [len(zlib.compress(x, 6)) for x in transform]
        charge += align(1 + min(lengths))
    return charge


def bitmask(encoded, count):
    data = np.unpackbits(np.frombuffer(bytes.fromhex(encoded), "u1"), bitorder="little")
    assert len(data) == (count + 7) // 8 * 8 and not data[count:].any()
    return data[:count].astype(bool)


def grid_code(lower, upper, levels):
    minimum = lower.min(axis=0)
    origin32 = minimum.astype("f4")
    origin32 = np.where(origin32 > minimum, np.nextafter(origin32, np.float32(-np.inf)), origin32)
    origin = origin32.astype("f8")
    fitted_span = np.maximum(upper.max(axis=0) - origin, np.finfo("f4").tiny)
    step = (2. ** np.ceil(np.log2(fitted_span / levels))).astype("f4").astype("f8")
    center = (lower * .5 + upper * .5)
    code = np.clip(np.floor((center - origin) / step), 0, levels - 1).astype("u1")
    margin = np.nextafter(np.maximum(1., np.abs(origin) + levels * step) * 2.**-40, np.inf)
    low = np.nextafter(np.nextafter(origin + code * step, -np.inf) - margin, -np.inf)
    high = np.nextafter(np.nextafter(origin + (code.astype("f8") + 1) * step, np.inf) + margin, np.inf)
    assert np.all(low <= lower) and np.all(upper <= high)
    return code, low, high


def corner_scores(q, low, high):
    pos, neg = np.maximum(q, 0), np.minimum(q, 0)
    lo = (np.einsum("hd,rd->hr", pos, low) + np.einsum("hd,rd->hr", neg, high)) / sqrt(128)
    hi = (np.einsum("hd,rd->hr", pos, high) + np.einsum("hd,rd->hr", neg, low)) / sqrt(128)
    return lo, hi


def check_synopses(q, scores, pool, singleton, singleton_at, pair_grids, pair_at):
    shift = scores[:, pool:].max(axis=1)[:, None]
    lo, hi = corner_scores(q, *singleton)
    assert (hi - shift).max() < 700
    exact_score = scores[:, singleton_at]
    assert np.all(lo <= exact_score + 2e-12) and np.all(exact_score <= hi + 2e-12)
    if pair_grids:
        cl, ch = corner_scores(q, *pair_grids[0])
        dl, dh = corner_scores(q, *pair_grids[1])
        dmin = np.maximum(0., np.maximum(dl, -dh))
        dmax = np.maximum(np.abs(dl), np.abs(dh))
        assert (ch - shift + dmax).max() < 700
        actual = np.exp(scores[:, pair_at] - shift[:, :, None]).sum(axis=-1)
        lower = np.exp(cl - shift + dmin) + np.exp(cl - shift - dmin)
        upper = np.exp(ch - shift + dmax) + np.exp(ch - shift - dmax)
        assert np.all(lower <= actual * (1 + 2e-12))
        assert np.all(actual <= upper * (1 + 2e-12))


def sample_class_masses(q, prefix, tail, ids, counts):
    """Use rational BF16 dots and high-precision exponential on real inputs."""
    from kv_cert_intervals import scores
    shift = scores(q, tail)[1].max(axis=1)
    with localcontext() as context:
        context.prec = 90
        denominator = Decimal(128).sqrt()
        selected = [int(np.flatnonzero(counts == n)[-1]) for n in (1, 2, 3)]
        for head in (0, 5):
            query = tuple(Fraction.from_float(float(x)) for x in q[head])
            real_shift = Decimal.from_float(float(shift[head]))
            for cls in selected:
                mass = Decimal()
                for pos in np.flatnonzero(ids == cls):
                    dot = sum(x * Fraction.from_float(float(y)) for x, y in zip(query, prefix[pos]))
                    logit = Decimal(dot.numerator) / Decimal(dot.denominator) / denominator
                    mass += (logit - real_shift).exp()
                yield head, cls, mass


def flat_bytes(ledger):
    assert ledger["group_bytes"] == sum(ledger["components"].values())
    assert all(b >= 0 and b % 128 == 0 for b in ledger["components"].values())
    for key in ("bound", "observed"):
        assert len(ledger[key]) == 6 and all(isfinite(v) for v in ledger[key])
    assert all(0 <= err <= cap + 1e-13 and cap <= .05 for err, cap in zip(ledger["observed"], ledger["bound"]))
    assert not ledger["fallback"]
    return ledger["group_bytes"]


def check_native_calls(region, composed, paid, captures, stores, mass_root, manifest, stores_pin):
    assert region["manifest_sha256"] == composed["manifest_sha256"] == paid["manifest_sha256"] == digest(manifest)
    pin = load(manifest)
    assert (pin["primary_offsets"], region["key_weight"], region["batch"], region["adaptive_batch"],
            region["initial_allowance"], region["scalar"]) == (paid["offsets"], .8, 24, True, .08, False)
    files = {entry["id"]: entry for entry in pin["prompts"]}
    assert list(files) == [h["id"] for h in region["histories"]]
    assert list(files) == [h["id"] for h in composed["histories"]]
    assert list(files) == [h["id"] for h in paid["histories"]]
    from physical import rotate
    matches = []
    exact_samples = 0
    for h, c, p in zip(region["histories"], composed["histories"], paid["histories"]):
        name = h["id"]
        row = files[name]
        archive = captures / name / "layer_00.npz"
        assert digest(archive) == row["layer_file_sha256"][archive.name]
        assert h["workload"] == c["workload"] == p["workload"] == row["workload"]
        files_on_disk = stores / name
        hashes = {f: digest(files_on_disk / f) for f in ("header.bin", "indices.bin", "prototypes.bin", "tail.bin")}
        assert h["store_sha256"] == c["store_sha256"] == p["store_sha256"] == hashes
        assert p["operand_sha256"] == row["operand_sha256_le_u16"]["0"]
        with np.load(archive, allow_pickle=False) as raw:
            q, keys, values = (raw[k] for k in ("q", "k", "v"))
            assert raw["query_positions"].tolist() == row["query_positions"]
        assert {k: words(a) for k, a in zip(("q", "k", "v"), (q, keys, values))} == p["operand_sha256"]
        if stores_pin is not None:
            store_record = stores_pin["prompts"][name]
            assert store_record["native_capture_sha256"] == digest(archive)
            assert store_record["token_sha256"] == row["token_ids_sha256_le_u32"]
            assert store_record["post_rope_sha256"] == words(keys) and store_record["value_sha256"] == words(values)
            assert all(store_record["store_sha256"][f] == d for f, d in hashes.items())
            assert digest(files_on_disk / "tokens.bin") == store_record["store_sha256"]["tokens.bin"]
        header = (files_on_disk / "header.bin").read_bytes()
        magic, pool, classes, stride = struct.unpack_from("<8sIII", header)
        assert len(header) == 128 and magic == b"JOINTKV2" and stride == 1024
        assert pool == h["pool"] == p["pool"] == c["pool"] == (row["query_positions"][0] + 1 - 64) // 128 * 128
        ids = np.fromfile(files_on_disk / "indices.bin", "<u2", count=pool)
        bank = np.fromfile(files_on_disk / "prototypes.bin", "<u2").reshape(classes, 2, 2, 128)
        tail = np.fromfile(files_on_disk / "tail.bin", "<u2").reshape(-1, 2, 2, 128)
        assert np.array_equal(values[:pool], bank[ids, 1])
        assert np.array_equal(keys[:pool], rotate(bank[ids, 0], np.arange(pool)))
        assert np.array_equal(tail[:, 0], keys[pool:]) and np.array_equal(tail[:, 1], values[pool:])
        assert h["transcode_input"] == 128 + align(2 * pool) + 1024 * classes
        source_paths = [mass_root / f"{name}-g{g}.npz" for g in range(2)]
        assert c["mass_file_sha256"] == [digest(path) for path in source_paths]
        counts = np.bincount(ids, minlength=classes)
        assert all(counts > 0)
        sorted_pos = np.argsort(ids, kind="stable")
        starts = np.r_[0, np.cumsum(counts)[:-1]]
        pairs = np.flatnonzero(counts == 2)
        short_pairs = pairs[sorted_pos[starts[pairs] + 1] - sorted_pos[starts[pairs]] <= 128]
        regions = np.array([(cls, i, min(i + 128, start + size))
                            for cls, (start, size) in enumerate(zip(starts, counts))
                            for i in range(start, start + size, 128)])
        region_cls, region_start, region_stop = regions.T
        ids_bytes = packed_bytes(ids[:, None])
        directory = 2 * align(2 * len(regions))
        assert np.array_equal(ids[sorted_pos], np.repeat(region_cls, region_stop - region_start))
        saved = [np.load(path, allow_pickle=False) for path in source_paths]
        fee_rows = []
        exact_key_costs = []
        norms_bytes = 2 * align(8 * classes)
        for group in range(2):
            single = counts == 1
            pair = np.isin(np.arange(classes), short_pairs) if group == 1 else np.zeros(classes, dtype=bool)
            eligible = single | pair
            rep = decode(keys[:pool, group])
            singleton_at = sorted_pos[starts[single]]
            singleton_code, *singleton_bounds = grid_code(rep[singleton_at], rep[singleton_at], 256)
            code = packed_bytes(singleton_code)
            pair_grids = []
            pair_at = np.empty((0, 2), dtype=int)
            grids = 1024
            if np.any(pair):
                pair_at = sorted_pos[np.stack((starts[pair], starts[pair] + 1), axis=1)]
                a, b = rep[pair_at[:, 0]], rep[pair_at[:, 1]]
                code_vectors = []
                for value in (a + b, a - b):
                    lo = np.nextafter(np.nextafter(value, -np.inf) / 2, -np.inf)
                    hi = np.nextafter(np.nextafter(value, np.inf) / 2, np.inf)
                    code_vector, *grid_bounds = grid_code(lo, hi, 16)
                    code_vectors.append(code_vector)
                    pair_grids.append(grid_bounds)
                code += packed_bytes(code_vectors[0] | (code_vectors[1] << 4))
                grids += 2048
            bulk = packed_bytes(bank[~eligible, 0, group])
            full = packed_bytes(bank[:, 0, group])
            packed_value_bytes = packed_bytes(bank[:, 1, group])
            values_bytes = packed_value_bytes + 256 * classes
            if "keys_by_group" in p:
                format_row = p["keys_by_group"][group]
                assert full == format_row["published_keys"]
                exact_cost = min(full, *format_row["control_layout_keys"].values())
                assert exact_cost == format_row["full_comparator_keys"]
                if group == 1:
                    stage_format = format_row["staged"]["drop4-keep24"]
            else:
                format_row = p["key_and_value_formats"][group]
                assert full == format_row["full"]["complete_layout_bytes"]["0"]
                exact_cost = min(format_row["full"]["complete_layout_bytes"].values())
                assert exact_cost == format_row["full"]["bytes"]
                assert format_row["value_packed"] == packed_value_bytes
                assert format_row["value_norms"] == norms_bytes
                if group == 1:
                    stage_format = format_row["stage"]
            exact_key_costs.append(exact_cost)
            eligibility = align((len(regions) + 7) // 8) if group == 1 else 0
            assert h["publication_groups"][group] == {
                "full": full + values_bytes + norms_bytes,
                "joint": grids + code + eligibility + bulk + 256 * int(eligible.sum()) + values_bytes + norms_bytes,
                "full_shared": 128 + ids_bytes,
                "joint_shared": 128 + directory + align(2 * pool),
            }
            fee_rows.append((eligible, pair, grids, code, bulk, full, eligibility, singleton_bounds,
                             singleton_at, pair_grids, pair_at))
        if "source_read" in p:
            assert sum(p["source_read"].values()) == h["transcode_input"]
            common = dict(header=128, ids=ids_bytes, value_norms=2 * norms_bytes,
                          raw_values=512 * classes, exact_group0_keys=exact_key_costs[0],
                          packed_values=sum(f["value_packed"] for f in p["key_and_value_formats"]))
            assert p["publication_writes"]["full"] == dict(common, exact_group1_keys=exact_key_costs[1])
            assert p["publication_writes"]["staged"] == dict(common,
                stage_coarse_group1_keys=stage_format["coarse_bytes"],
                stage_residual_group1_keys=stage_format["complete_residual_bytes"])
        for mode in ("full", "joint"):
            expected = h["publication_groups"][0][mode + "_shared"] + sum(f[mode] for f in h["publication_groups"])
            assert h["publication_bytes"][mode] == expected
        assert [r["offset"] for r in h["calls"]] == pin["primary_offsets"]
        assert [r["offset"] for r in c["calls"]] == pin["primary_offsets"]
        assert [r["offset"] for r in p["calls"]] == pin["primary_offsets"]
        for r, v, ref in zip(h["calls"], c["calls"], p["calls"]):
            off = r["offset"]
            n = row["query_positions"][off] + 1
            assert r["n"] == v["n"] == ref["n"] == n
            if "methods" in ref:
                legacy_full = ref["methods"]["full"]
                legacy_staged = ref["methods"][composed["method"]]
            else:
                legacy_full, legacy_staged = ref["full"], ref["staged"]
            postings = []
            for group, fees in enumerate(fee_rows):
                eligible, pair, grids, code, bulk, full, eligibility, *synopses = fees
                qg = decode(q[off, 6 * group:6 * (group + 1)])
                native_keys = decode(keys[:n, group])
                scores = np.einsum("ij,kj->ik", qg, native_keys, optimize=False) / sqrt(128)
                check_synopses(qg, scores, pool, *synopses)
                weights = np.exp(scores - scores.max(axis=1)[:, None])
                weights = weights / weights.sum(axis=1)[:, None]
                full_head = r["methods"]["full"]["groups"][group]
                joint_head = r["methods"]["joint"]["groups"][group]
                for arm in (full_head, joint_head):
                    flat_bytes(arm)
                    mask = bitmask(arm["value_mask"], classes)
                    assert arm["used_value_classes"] == int(mask.sum())
                    assert arm["components"]["values"] == 256 * int(mask.sum())
                    assert arm["components"]["value_norms"] == norms_bytes
                    assert arm["components"]["exact_tail"] == 512 * (n - pool)
                assert full_head["components"] == {
                    "header": 128, "keys": full, "ids": ids_bytes, "value_norms": norms_bytes,
                    "exact_tail": 512 * (n - pool), "values": full_head["components"]["values"], "fallback": 0}
                assert full_head["mandatory_key_bytes"] == 128 + full + ids_bytes + 512 * (n - pool)

                closed = bitmask(joint_head["closed_mask"], len(regions))
                assert not np.any(closed & ~eligible[region_cls])
                assert joint_head["closed_regions"] == int(closed.sum())
                assert joint_head["closed_pairs"] == int(np.count_nonzero(closed & pair[region_cls]))
                slots = np.repeat(closed, region_stop - region_start)
                known_post_lines = set((np.flatnonzero(~slots) // 64).tolist())
                mandatory_post_lines = set((np.flatnonzero(~np.repeat(eligible[region_cls],
                                                                    region_stop - region_start)) // 64).tolist())
                assert sorted(known_post_lines) == joint_head["posting_lines"]
                assert sorted(mandatory_post_lines) == joint_head["mandatory_posting_lines"]
                assert np.max(np.abs(joint_head["unopened_ordinary_mass"] -
                                     weights[:, sorted_pos[slots]].sum(axis=1))) <= 5e-14
                postings.append((known_post_lines, mandatory_post_lines))
                baseline = 128 + directory + grids + code + eligibility + bulk + 512 * (n - pool)
                assert joint_head["mandatory_key_bytes"] == baseline + 128 * len(mandatory_post_lines)
                expected = {"header": 128, "region_directory": directory, "value_fields": 0, "grid": grids,
                            "codes": code, "eligibility": eligibility, "bulk_key_prototypes": bulk,
                            "refined_key_prototypes": 256 * (int(eligible.sum()) - int(closed.sum())),
                            "position_lines": 128 * len(known_post_lines), "exact_tail": 512 * (n - pool),
                            "fallback": 0, "value_norms": norms_bytes, "values": joint_head["components"]["values"]}
                assert joint_head["components"] == expected

                available = saved[group]
                class_weights = np.stack([np.bincount(ids, weights=w[:pool], minlength=classes) for w in weights])
                class_weights /= class_weights.sum(axis=1)[:, None]
                sample = (list(sample_class_masses(qg, native_keys[:pool], native_keys[pool:], ids, counts))
                          if off == pin["primary_offsets"][0] else [])
                for key in (("full", composed["method"]) if group == 1 else ("full",)):
                    lo, hi = (available[f"{key}/{off}/{end}"] for end in ("lower", "upper"))
                    assert lo.shape == hi.shape == (6, classes)
                    assert np.all(0 <= lo) and np.all(lo <= hi) and np.isfinite(hi).all()
                    for head, cls, truth in sample:
                        assert Decimal.from_float(float(lo[head, cls])) < truth < Decimal.from_float(float(hi[head, cls]))
                        exact_samples += 1
                    # Independent actual prefix softmax must lie in the normalized
                    # interval implied by the mass box, through a separate score expression.
                    lower = lo / hi.sum(axis=1)[:, None]
                    upper = hi / lo.sum(axis=1)[:, None]
                    assert np.all(lower <= class_weights + 1e-14)
                    assert np.all(class_weights <= upper + 1e-14)
                assert legacy_full["groups"][group]["components"]["keys"] == exact_key_costs[group]
                for method in ("full", "staged"):
                    actual = v["methods"][method]["groups"][group]
                    original = (legacy_full if group == 0 or method == "full" else legacy_staged)["groups"][group]
                    charges = {k: b for k, b in original["components"].items()
                               if k not in ("values", "retry_keys", "retry_values")}
                    charges["values"] = 256 * int(bitmask(actual["value_mask"], classes).sum())
                    assert charges == actual["components"]
                    assert charges["ids"] == ids_bytes and charges["value_norms"] == norms_bytes
                    assert charges["exact_tail"] == 512 * (n - pool)
                    flat_bytes(actual)
                if group == 1:
                    staged = legacy_staged["groups"][group]
                    assert staged["components"]["coarse_keys"] == stage_format["coarse_bytes"]
                    if "opened_pages" in staged:
                        page_mask = bitmask(staged["opened_page_mask"], ceil(classes / 3))
                        assert len(page_mask) == staged["all_pages"]
                        assert int(page_mask.sum()) == staged["opened_pages"]
                        assert 128 * int(page_mask.sum()) == staged["components"]["residual_keys"]

            full_shared = 128 + ids_bytes
            known_shared = 128 + directory + 128 * len(postings[0][0] & postings[1][0])
            mandatory_shared = 128 + directory + 128 * len(postings[0][1] & postings[1][1])
            for method, shared, mandatory in (("full", full_shared, full_shared),
                                              ("joint", known_shared, mandatory_shared)):
                item = r["methods"][method]
                assert item["shared_bytes"] == shared
                assert item["layer_bytes"] == sum(f["group_bytes"] for f in item["groups"]) - shared
                assert item["mandatory_key_bytes"] == sum(f["mandatory_key_bytes"] for f in item["groups"]) - mandatory
            for method, item in v["methods"].items():
                assert item["shared_bytes"] == full_shared
                assert item["layer_bytes"] == sum(f["group_bytes"] for f in item["groups"]) - full_shared
            assert v["methods"]["full"]["groups"][0] == v["methods"]["staged"]["groups"][0]
            assert v["old_full"] == legacy_full["layer_bytes"]
            old_staged = sum(legacy_full["groups"][0]["components"].values()) + sum(legacy_staged["groups"][1]["components"].values()) - full_shared
            assert v["old_staged"] == old_staged
            record = dict(workload=h["workload"], id=name, offset=off, dense=1024 * n,
                          regional=r["methods"]["joint"]["layer_bytes"],
                          packed=r["methods"]["full"]["layer_bytes"], full_legacy=v["old_full"],
                          staged_legacy=v["old_staged"], full_centered=v["methods"]["full"]["layer_bytes"],
                          staged_centered=v["methods"]["staged"]["layer_bytes"])
            record["cheapest_exact_keys"] = min(record[k] for k in ("packed", "full_legacy", "full_centered"))
            assert record["cheapest_exact_keys"] == record["full_centered"]
            matches.append(record)
        for s in saved:
            s.close()
    print("High-precision class masses strictly inside frozen intervals", exact_samples)
    return matches


def nearest95(ordered):
    return sorted(ordered)[ceil(Fraction(95 * len(ordered), 100)) - 1]


def measure(rows, a, b):
    differences = [r[a] - r[b] for r in rows]
    return {"calls": len(rows), "wins": sum(d < 0 for d in differences), "ties": differences.count(0),
            "total_delta_bytes": sum(differences), "median_delta_bytes": median(differences),
            "p95_delta_bytes": nearest95(differences),
            "paired_p95_pp": 100 * float(nearest95([Fraction(d, r["dense"]) for d, r in zip(differences, rows)])),
            "candidate_p95_pct": 100 * float(nearest95([Fraction(r[a], r["dense"]) for r in rows])),
            "control_p95_pct": 100 * float(nearest95([Fraction(r[b], r["dense"]) for r in rows]))}


def report(rows, external):
    assert rows == external["calls"]
    panels = defaultdict(list)
    for r in rows:
        for panel in ("all", r["workload"], r["workload"] + "-" + r["id"].split("-")[-1]):
            panels[panel].append(r)
    tracked = (("regional", "packed"), ("regional", "cheapest_exact_keys"), ("staged_legacy", "full_legacy"),
               ("staged_centered", "full_centered"), ("staged_centered", "cheapest_exact_keys"),
               ("staged_centered", "staged_legacy"))
    assert panels.keys() == external["comparisons"].keys()
    for name, panel in panels.items():
        for a, b in tracked:
            checked = measure(panel, a, b)
            assert checked == external["comparisons"][name][f"{a}_vs_{b}"], (name, a, b, checked)
            if name in ("all", "pg19", "ruler") and (a, b) in (tracked[0], tracked[1], tracked[3], tracked[4]):
                losses = [(r["id"], r["offset"], r[a] - r[b]) for r in panel if r[a] > r[b]]
                print(name, f"{a} vs {b}", checked, "losses", losses)


def main(args):
    sys.path[:0] = [str(args.repo / "artifacts/kv-cache-reuse/layer0"), str(args.repo / "scripts")]
    region, composed, paid, external = map(load, (args.region, args.composed, args.paid, args.comparison))
    assert composed["key_receipt_sha256"] == digest(args.paid)
    repricer = args.repricer or args.region.parent / "frozen_reprice_planes.py"
    if args.repricer is None and not repricer.exists():
        repricer = args.region.parent / "reprice_planes.py"
    assert composed["source_sha256"] == digest(repricer)
    assert composed["certificate_sha256"] == digest(args.region.parent / "certificate.py")
    assert composed["chooser_sha256"] == digest(args.region.parent / "replay_joint.py")
    assert external["regional_sha256"] == digest(args.region)
    assert external["composition_sha256"] == digest(args.composed)
    stores_pin = None if args.stores_pin is None else load(args.stores_pin)
    if stores_pin is not None:
        assert stores_pin["manifest_sha256"] == digest(args.manifest)
        assert paid["native_store_receipt_sha256"] == digest(args.stores_pin)
    rows = check_native_calls(region, composed, paid, args.captures, args.stores,
                           args.masses, args.manifest, stores_pin)
    report(rows, external)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("repo", "region", "composed", "paid", "comparison", "captures", "stores", "masses", "manifest"):
        parser.add_argument(arg, type=lambda p: Path(p).resolve())
    parser.add_argument("--stores-pin", type=Path)
    parser.add_argument("--repricer", type=Path)
    main(parser.parse_args())
