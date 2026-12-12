"""Independent address-set audit of the 384-query prefetch windows. Stdlib only."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from struct import pack
import argparse
import gzip
import json


SIZES = (16384, 32768, 65536)
NATIVE = [f"{text}-{n}" for text in ("pg19", "ruler") for n in SIZES]
FILES = ("prefetch.py", "bounds.py", "issue.py", "dyadic_index.py", "lifecycle.py",
         "replay_paid.py", "deferred_replay.py", "inputs.py", "aggregate_prefetch.py")


def address_hash(ids):
    return sha256(pack(f"<{len(ids)}Q", *ids)).hexdigest()


def decode(payload, rows):
    data = bytes.fromhex(payload)
    assert len(data) * 32 == rows
    bits = format(int.from_bytes(data, "little"), "b")[::-1]
    ids = [i for i, b in enumerate(bits) if b == "1"]
    return set(ids), address_hash(ids)


def aligned_bits(bits):
    assert bits >= 0 and bits % 64 == 0
    return 128 * ((bits + 1023) // 1024)


def transfers(request, staged, onward, count, width, issued):
    """Use literal line sets. Compute launch cost by pricing current misses and outgoing copies."""
    assert width in (4, 8) and (not onward or onward == request)
    physical = staged | request
    extra = staged - request
    hit = request & staged
    assert not physical or 0 <= min(physical) <= max(physical) < count * width // 4
    touched = {4 * i // width for i in request}
    def whole(lines):
        if not issued:
            return 0
        # The paid native sink always touches region 0.
        return count - len({4 * i // width for i in lines} | {0})
    before, after = whole(request), whole(physical)
    assert 0 <= after <= before
    terms = dict(predicted_B=128 * len(staged), demand_B=128 * len(request),
                 used_B=128 * len(hit), unused_B=128 * len(extra), actual_B=128 * len(physical),
                 whole_before=before, whole_after=after, dense=int(not issued))
    return terms, 128 * (len(request - staged) + len(onward)), count - len(touched)


def coincidence(prior, demand, old, now):
    """Min, max and exact mean waste given a fixed number of guesses."""
    a, b = len(prior), len(demand)
    assert old <= now and (not prior or max(prior) < old)
    occupied = sum(i < old for i in demand)
    mean = Fraction(128 * a * (old - occupied), old) if old else Fraction(0)
    low, high = 128 * max(a - occupied, 0), 128 * min(a, old - occupied)
    observed = 128 * len(prior - demand)
    lower, upper = 128 * max(0, a-b), 128 * min(a, now-b)
    assert lower <= low <= observed <= high <= upper
    assert low <= mean <= high
    return dict(count_minimum_B=lower, count_maximum_B=upper, old_minimum_B=low,
                old_maximum_B=high, uniform_B=mean)


def fixture():
    # At width 8 the two lines per region straddle even/odd IDs.
    # The third call exits dense. The following independent window starts empty.
    left, _ = decode("09000000", 128)
    right, _ = decode("0c000000", 128)
    assert left == {0, 3} and right == {2, 3}
    a, x, _ = transfers(left, set(), left, 16, 8, True)
    b, y, untouched = transfers(right, left, right, 16, 8, True)
    c, z, _ = transfers({5}, right, set(), 16, 8, False)
    d, _, _ = transfers({5}, set(), set(), 32, 4, True)
    assert [x, y, z] == [512, 384, 128]
    assert [r["actual_B"] for r in (a, b, c)] == [256, 384, 384]
    assert untouched == 15 and b["whole_before"] == b["whole_after"] == 14
    assert c["unused_B"] == 256 and c["whole_after"] == 0
    assert d["predicted_B"] == 0 and d["actual_B"] == 128
    assert x + y + z == sum(r["actual_B"] for r in (a, b, c))
    # A newly sealed page is demand-only. A different old line can cost a whole skipped region.
    e, _, _ = transfers({2, 32}, {2, 7}, set(), 32, 8, True)
    assert e["whole_before"] == 29 and e["whole_after"] == 28
    toy = coincidence({2, 7}, {2, 32}, 32, 64)
    picks = [128*len(set(pair) - {2, 32}) for pair in combinations(range(32), 2)]
    assert len(picks) == 496 and toy["uniform_B"] == Fraction(sum(picks), len(picks)) == 248
    assert min(picks) == toy["old_minimum_B"] == 128 and toy["count_minimum_B"] == 0
    assert max(picks) == toy["old_maximum_B"] == 256
    return {"target_first_B": [256, 384, 384], "launch_first_B": [x, y, z],
            "uniform_choices": len(picks), "uniform_mean_B": int(toy["uniform_B"])}


def read_rows(folder, stem, hashes):
    raw = gzip.decompress((folder / (stem + ".jsonl.gz")).read_bytes())
    hashes[stem] = sha256(raw).hexdigest()
    return [json.loads(x) for x in raw.splitlines()]


def walk_window(length, main, paired, staged):
    assert len(main) == len(paired) == len(staged) == 384
    prior, old = set(), 0
    rows = []
    for offset, (q, b, p) in enumerate(zip(main, paired, staged)):
        n = length - 447 + offset
        sealed = n - 64 - (n - 64) % 128
        width = 4 if length == 16384 else 8
        for record in (q, b, p):
            assert (record["nominal"], record["offset"], record["visible"]) == (length, offset, n)
        assert q["pool"] == sealed and q["regions"] == sealed // width
        assert q["proposals"] == b["proposals"]
        assert b["seed"] == 2026121117 + n - 65216
        assert q["random_bits"] == b["eager_bits"] == p["random_bits"]
        assert q["issued"] == b["issued"] == p["issued"]
        assert q["output_sha256"] == b["output_sha256"] == p["output_sha256"]
        assert p["trace_sha256"] == b["trace_sha256"]
        address = p["address_sha256"]
        assert address == b["address_sha256"] and len(address) == 6
        ids, digest = decode(p["first_mask"], sealed)
        assert digest == address["code_1_lines"]
        onward = ids if offset != 383 else set()
        r, launched, bare = transfers(ids, prior, onward, sealed // width, width, q["issued"])
        assert q["skipped"] == bare
        assert r["demand_B"] == q["prefix_1_B"]
        assert r["predicted_B"] == p["predicted_B"] and r["unused_B"] == p["unused_B"]
        assert r["actual_B"] == p["physical_prefix_1_B"]
        if not q["issued"]:
            assert q["reason"] == "grid exhaustion"
            assert address["K_rows"] == address["V_rows"] == address_hash(range(n))
            assert q["raw_K_B"] == q["V_B"] == n * 256
        pages = sealed // 128
        coarse = 128 + 33024 + 2688 + 512*pages + 128*((pages+31)//32 + (sealed//width+7)//8)
        assert q["coarse_B"] == coarse
        assert 0 <= q["prefix_2_B"] <= r["demand_B"]
        assert 256*(n-sealed+1) <= q["V_B"] <= q["raw_K_B"] <= 256*n
        rest = coarse + q["prefix_2_B"] + q["raw_K_B"] + q["V_B"]
        assert q["norm_B"] == q["split_norm_B"] == 128
        assert rest + r["demand_B"] == q["joint_B"] == q["K_B"] + q["V_B"]
        assert q["split_V_B"] == q["V_B"]
        assert q["split_joint_B"] == q["split_K_B"] + q["V_B"]
        assert rest + r["actual_B"] == p["joint_B"]
        assert q["joint_B"] + aligned_bits(p["random_bits"]) == q["with_source_B"]
        assert q["joint_B"] + aligned_bits(b["deferred_bits"]) == b["deferred_joint_B"]
        r.update(launch_B=rest + launched, joint_B=p["joint_B"], base_B=q["joint_B"],
                 split_B=q["split_joint_B"],
                 with_deferred_B=p["joint_B"] + aligned_bits(b["deferred_bits"]),
                 with_eager_B=p["joint_B"] + aligned_bits(p["random_bits"]))
        r["control"] = coincidence(prior, ids, old, sealed // 4)
        r["minimum_B"] = r["control"]["old_minimum_B"]
        r["maximum_B"] = r["control"]["old_maximum_B"]
        rows.append(r)
        prior, old = onward, sealed // 4
    assert not prior
    assert sum(r["launch_B"] for r in rows) == sum(r["joint_B"] for r in rows)
    return rows


def detailed(case, evidence, prefetch):
    offsets = [0, 127, 255, 383]
    if case == "ruler-65536":
        offsets.append(65)
    if case == "ruler-32768":
        offsets.append(354)
    for i in offsets:
        ref = json.loads((evidence / f"{case}-{i}.json").read_bytes())["reader"]
        attempts = json.dumps(ref["attempts"], sort_keys=True).encode()
        p = prefetch[i]
        assert sha256(attempts).hexdigest() == p["trace_sha256"]
        assert ref["traffic"]["address_sha256"] == p["address_sha256"]
        assert ref["traffic"]["joint_B"] + p["unused_B"] == p["joint_B"]
        words = bytes.fromhex("".join(ref["output_hex"]))
        assert len(words) == 2048 and sha256(words).hexdigest() == p["output_sha256"]
    return len(offsets)


def summarize(rows, published):
    total = {k: sum(r[k] for r in rows) for k in rows[0] if k != "control"}
    control = {k: sum(r["control"][k] for r in rows) for k in rows[0]["control"]}
    uniform = control.pop("uniform_B")
    assert published["uniform_expected_unused_B"] == [uniform.numerator, uniform.denominator]
    control["uniform_nearest_B"] = round(uniform)
    p95 = {k: sorted((r[k] for r in rows), reverse=True)[len(rows) // 20]
           for k in total if k.endswith("_B")}
    assert published["calls"] == len(rows)
    assert published["total"] == total and published["p95"] == p95
    for key, field in (("wins", "joint_B"), ("wins_by_launch", "launch_B"),
                       ("wins_before", "base_B"), ("wins_incl_deferred", "with_deferred_B"),
                       ("wins_incl_eager", "with_eager_B")):
        assert published[key] == sum(r[field] < r["split_B"] for r in rows)
    assert published["largest_waste_B"] == max(r["unused_B"] for r in rows)
    assert published["peak_preloaded_B"] == max(r["predicted_B"] for r in rows)
    for key, field in (("any_skips", "whole_after"), ("any_skips_before", "whole_before")):
        assert published[key] == sum(r[field] > 0 for r in rows)
    assert total["joint_B"] - total["base_B"] == total["unused_B"]
    assert total["used_B"] + total["unused_B"] == total["predicted_B"]
    return dict(calls=len(rows), dense=total["dense"], prefetched_B=total["predicted_B"],
                used_B=total["used_B"], wasted_B=total["unused_B"], first_B=total["demand_B"],
                joint_B=total["joint_B"], joint_p95_B=p95["joint_B"], launch_p95_B=p95["launch_B"],
                split_p95_B=p95["split_B"], skipped_before=total["whole_before"],
                skipped_after=total["whole_after"], calls_skipping=published["any_skips"],
                calls_skipping_before=published["any_skips_before"], wins=published["wins"],
                dense_unused_B=sum(r["unused_B"] for r in rows if r["dense"]), control=control)


def lifecycle(rows, dyadic, split):
    # Published writer bills are unchanged. Include one norm per query.
    return {k: sum(r[k] for r in rows) + len(rows)*128 + (split if k == "split_B" else dyadic)
            for k in ("base_B", "joint_B", "split_B", "with_eager_B", "with_deferred_B")}


def check(pack_dir):
    revision = {f: sha256((pack_dir / f).read_bytes()).hexdigest() for f in FILES}
    assert revision["prefetch.py"] == "7c9ef2cab92c09cac9181a4eac242b65a4b13ddd0e4a1dc17a035715874a07da"
    evidence = pack_dir / "evidence"
    published = json.loads((evidence / "prefetch/summary.json").read_bytes())
    digest = {k: json.loads((evidence/k/"summary.json").read_bytes())["jsonl_sha256"]
              for k in ("source", "walk")}
    hashes, stats, lifetime, details = {}, {}, {}, {}
    separate, extra, control, detailed_count = [], 0, 0, 0
    for case in NATIVE + ["nested"]:
        lengths = SIZES if case == "nested" else (int(case.split("-")[1]),)
        stem = f"{case}-0-{len(lengths)*384}"
        meta = json.loads((evidence / f"walk/{stem}.json").read_bytes())
        assert not meta["dyadic"]["reindexed_at"]
        primary = read_rows(evidence / "walk", stem, hashes)
        assert hashes[stem] == digest["walk"][case]
        pref = read_rows(evidence / "prefetch", case + "-prefetch", hashes)
        assert hashes[case + "-prefetch"] == published["jsonl_sha256"][case]
        assert len(primary) == len(pref) == len(lengths) * 384
        history = []
        for window, n in enumerate(lengths):
            lo, hi = 384 * window, 384 * (window + 1)
            key = f"{case}-source-{lo}-{hi}"
            paired = read_rows(evidence / "source", key, hashes)
            assert hashes[key] == digest["source"][key]
            data = walk_window(n, primary[lo:hi], paired, pref[lo:hi])
            if case == "nested":
                stats[f"nested-{n}"] = summarize(data, published["nested_windows"][str(n)])
            if case == "pg19-65536":
                details = {str(i): {k: v for k, v in data[i].items() if k != "control"}
                           for i in (127, 255)}
            history.extend(data)
        stats[case] = summarize(history, published["histories"][case])
        a, b = meta["dyadic"]["fused_B"], meta["split"]["fused_B"]
        lifetime[case] = lifecycle(history, a, b)
        if case != "nested":
            detailed_count += detailed(case, evidence, pref)
            separate.extend(history)
            extra += a
            control += b
    stats["six_separate"] = summarize(separate, published["six_separate"])
    lifetime["six_separate"] = lifecycle(separate, extra, control)
    assert detailed_count == 26
    return dict(fixture=fixture(), detailed=detailed_count, files_sha256=revision,
                stream_sha256=hashes, comparisons=stats,
                fused_B=lifetime, pg19_65536=details)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("package", nargs="?", type=Path, default=Path(__file__).resolve().parents[2])
    ap.add_argument("--fixture", action="store_true")
    args = ap.parse_args()
    print(json.dumps(fixture() if args.fixture else check(args.package), sort_keys=True, indent=2))
