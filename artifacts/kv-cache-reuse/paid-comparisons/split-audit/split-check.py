"""Check six independent SmolLM3 histories. Run from the repository root.

No reader, writer, packet or reporting modules are imported. --spots compares
the optional partial public-driver runs described in the accompanying review.
"""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
import xml.etree.ElementTree as ET

BASE = Path("artifacts/kv-cache-reuse")
PROOF = BASE / "paid-comparisons"
PILOT = BASE / "rolling-pilots/length-scaled-regions"
OLD = PILOT / "dyadic/evidence"
SHORT = PILOT / "paid-query/evidence"
ARMS = ("candidate_original", "candidate_packed", "split_original", "split_packed")
CP, SP = ARMS[1], ARMS[3]
SPOTS = {"pg19-16384": [119, 199, 262], "pg19-65536": [121, 230, 247], "ruler-16384": [328]}


def read(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    if ".jsonl" in path.name:
        return [json.loads(line) for line in data.splitlines()]
    return json.loads(data)


def line(n):
    return n + (-n % 128)


def diff(price):
    return price[SP] - price[CP]


def snapshot():
    # Use the result's artifact order, followed by the two records and seven receipts.
    result = next(Path("records").glob("8a9afa2c-*.md"))
    files = [Path(s[8:]) for s in result.read_text().splitlines() if s.startswith("- path: ")]
    files.extend((next(Path("records").glob("fad9d0fd-*.md")), result))
    for prefix in ("pg19", "ruler", "six"):
        files.extend(sorted((PROOF / "evidence").glob(f"{prefix}-*.json.gz")))
    listing = "".join(f"{sha256(f.read_bytes()).hexdigest()}  {f}\n" for f in files)
    print("Snapshot", len(files), "files", sha256(listing.encode()).hexdigest())


def archived(case, live):
    """Use original archived full-plane and checkpoint lengths at every seal."""
    checks = {}
    for path in OLD.glob(case + "-*.json"):
        ref = read(path)
        i = ref["offset"]
        old, reader = ref["split"], ref["reader"]
        row = live["schedules"]["0"]["rows"][i]
        for field in ("first_entry_sha256", "first_heavy_entry_sha256", "V_B", "pool"):
            assert row[field] == old[field]
        assert old["shadow_checked"] and reader["call_risk"] == "1/20"
        assert old["joint_B"] == row["joint_plus_source_B"]["split_original"]
        assert ref["population"]["complete_mark_sha256"] == row["tape_sha256"]
        words = bytes.fromhex("".join(reader["output_hex"]))
        assert len(words) == 2048 and sha256(words).hexdigest() == row["output_sha256"]
        for paid, initial in ((row["split_terms_B"], old), (row["split_sparse_terms_B"], old["sparse"])):
            new = dict(paid)
            new["base_B"] = row["split_logical_base_B"]
            del new["packed_directory_B"], new["packets_B"]
            assert new == initial["K_terms"]
        checks[i] = old
    return checks


def publications(case, length, live, checkpoints):
    """Price both companion builders independently of their stored bills."""
    packed = read(SHORT / f"packed/{case}.json.gz") if length == 16384 else None
    split_size, alias_size = {}, {}
    split_extra, alias_extra = Counter(), Counter()
    prev, wire, alias = 0, 128, 128
    for j, (packet, offset) in enumerate(zip(live["split_packets"], [0, 127, 255, 383], strict=True)):
        m = length - 512 + j * 128
        pages = (m - prev) // 128
        size = line(16 + packet["headers_zlib_B"] + packet["strings_payload_B"])
        wire += size
        assert packet["pool"] == checkpoints[offset]["pool"] == m
        assert packet["pages"] == pages and packet["read_B"] == wire
        assert size == packet["packet_B"] and packet["mode"] == int(j == 0)
        assert (packet["strings_payload_B"] < pages*4096 if not j
                else packet["strings_payload_B"] == 4096 and size == 4608)
        split_extra.update(source_base_read_B=4608*pages, source_directory_read_B=128,
                           prior_directory_read_B=128 if j else 0, packet_write_B=size, directory_write_B=128)
        rank = checkpoints[offset]["fallback"]["K_terms"]["rank_B"]
        split_size[m] = wire, rank
        if packed:
            item = packed["extents"][j]
            alias += item["segment_B"]
            assert item["pool"] == m and item["read_B"] == alias
            alias_size[m] = alias
            alias_extra.update(source_descriptor_B=128, alias_directory_read_B=128 if j else 0,
                               alias_directory_write_B=128, base_read_B=33024, first_read_B=4096*pages,
                               rail_read_B=512*pages, segment_write_B=item["segment_B"],
                               ball_read_B=line(m//32) - (prev//4096)*128)
        prev = m
    ledger = live["primary"]["lifecycle"]
    assert ledger["split_seals"] == 4
    assert dict(split_extra) == ledger["split_companion"]
    assert dict(alias_extra) == ledger["candidate_companion"]
    return packed, split_size, alias_size


def check_split(row, original, sizes):
    m, n = row["pool"], row["visible"]
    size, rank = sizes[m]
    base = 36*m
    assert row["split_logical_base_B"] == base
    full = dict(tail_B=256*(n-m), directory_B=line(8*(m//128+1)), retained_id_B=0,
                packets_B=size-128, packed_directory_B=128, third_B=16*m,
                checkpoint_directory_B=line(m//4), rank_B=rank)
    sparse, paid = row["split_sparse_terms_B"], row["split_terms_B"]
    full["fine_B"] = sparse["fine_B"]
    assert set(sparse) == set(full) and sparse["fine_B"] <= sparse["third_B"]
    adjustable = ("third_B", "rank_B", "checkpoint_directory_B")
    for k, v in sparse.items():
        assert 0 <= v <= full[k] and v % 128 == 0
        assert k in adjustable or v == full[k]
    assert paid == (sparse if row["issued"] else full)
    assert row["issued"] or row["V_B"] == n*256
    # Complete the same sparse attempt, keeping sunk fourth-plane lines.
    add_k = sum(full.values()) - sum(sparse.values())
    add_v = row["split_fallback_increment_B"] - add_k
    prior_v = n*256 - add_v
    assert (n-m+1)*256 <= prior_v <= row["V_B"] and prior_v % 256 == 0
    assert not row["issued"] or prior_v == row["V_B"]
    new = sum(paid.values()) + row["V_B"]
    assert new == original - base + size
    if row["nominal"] == 65536 and row["offset"] == 230 and not row["issued"]:
        assert (add_k, add_v, full["fine_B"]) == (8656640, 16504320, 328320)
    return new


def calls(case, length, draw, rows, history, packed, sizes, alias):
    short = packed is not None
    if draw:
        src = read(SHORT / f"redraw/{case}-{draw}.jsonl.gz")
        dst = read(SHORT / f"redraw-packed/{case}-{draw}.jsonl.gz")
    elif short:
        src = read(SHORT / f"short/{case}.jsonl.gz")
        dst = packed["live"]
    else:
        src = read(OLD / f"source/{case}-source-0-384.jsonl.gz")
    assert len(rows) == len(history) == len(src) == 384
    errors = []
    for i, (row, old, source) in enumerate(zip(rows, history, src)):
        n = length - 447 + i
        m = ((n - 64)//128)*128
        assert row["visible"] == old["visible"] == n and row["pool"] == old["pool"] == m
        assert row["nominal"] == old["nominal"] == length and row["norm_B"] == 128
        assert row["offset"] == old["offset"] == source["offset"] == i
        assert row["issued"] == bool(source["issued"]) == all(v is not None for v in row["stops"])
        assert 0 < row["guard"] <= .05
        if not draw:
            assert row["issued"] == bool(old["issued"])
            assert row["output_sha256"] == old["output_sha256"] and row["tape_sha256"] == old["mark_sha256"]
            assert row["guard"] == old["guard"] and row["reached"] == old["reached"]
            assert row["V_B"] == old["V_B"] == old["split_V_B"]
            assert row["stops"] == [None if v == "-" else int(v) for v in old["levels"].split("/")]
            assert old["split_joint_B"] == old["split_K_B"] + old["split_V_B"]
        ref = source if draw else old
        assert row["issued"] or ref["reason"] == "grid exhaustion"
        errors.append(ref["error"])
        if short:
            target = dst[i]
            for old_key, key in (("output", "output_sha256"), ("tape", "tape_sha256"),
                                 ("checks", "reached"), ("guard", "guard"), ("offset", "offset")):
                assert target[old_key] == source[old_key] == row[key]
            if draw:
                seed = 4_000_000_000 + 1_000_000*case.startswith("ruler") + 100_000*draw + n
                assert source["seed"] == target["seed"] == seed
                assert source["stops"] == target["stops"] == row["stops"]
                assert source["split"] == target["split"] and source["bits"] == target["bits"]
            else:
                assert source["split"] == old["split_joint_B"] and source["wire"] == target["wire"]
                for item in (source, target):
                    assert item["joint"] == sum(item["k"].values()) + row["V_B"]
            bits, initial, split = source["bits"], source["joint"], source["split"]
            reduced = initial - (33024 + 36*m + line(m//32)) + alias[m]
            assert target["joint"] == reduced
        else:
            assert source["output_sha256"] == row["output_sha256"]
            bits = 64*((source["gap_bits"] + source["mark_bits"] + 63)//64)
            assert bits == source["deferred_bits"]
            initial = reduced = sum(old[k] for k in ("coarse_B","prefix_1_B","prefix_2_B","raw_K_B","V_B"))
            assert initial == old["joint_B"]
            split = old["split_joint_B"]
        assert bits == row["source_bits"] and bits % 64 == 0
        rnd = line(bits//8)
        assert initial + rnd == source["priced" if short else "deferred_joint_B"]
        assert not short or reduced + rnd == target["priced"]
        prices = (initial+rnd, reduced+rnd, split, check_split(row, split, sizes))
        assert dict(zip(ARMS, prices)) == row["joint_plus_source_B"]
    assert max(errors) < .05
    return max(errors)


def stats(rows):
    dense = [r for r in rows if not r["issued"]]
    prices = [r["joint_plus_source_B"] for r in rows]
    gains = list(map(diff, prices))

    def total(rs):
        return {k: sum(r["joint_plus_source_B"][k] + 128 for r in rs) for k in ARMS}

    return dict(calls=len(rows), dense=len(dense), dense_query_including_norm_B=total(dense),
                query_including_norm_B=total(rows), p95_B={k: sorted(p[k] for p in prices)[364] for k in ARMS},
                packed_candidate_wins=sum(v > 0 for v in gains), packed_candidate_ties=gains.count(0))


def writers(length, sizes, alias, bill, query, old):
    n = length - 64
    m = length - 128
    wire, rank = sizes[m]
    resident = 0
    if alias:
        resident = alias[m]
    width = 4 if length == 16384 else 8
    bank = 33024 + 4*2688
    index = 68*m + 64*m//width
    split = 68*m + rank
    a = n*512 + index + bank + 256 + line(m//32)
    b = (2*n-m)*256 + split + line(m//4) + line(8*(m//128+1)) + 128
    assert [a, a+resident, b, b+wire] == [bill["resident_B"][k] for k in ARMS]

    # Initial read and write of the phase bank, then a read per later seal.
    # Each rewritten partial directory line costs one extra read plus write.
    def directory(extents):
        return line(extents[-1]) + sum(256 for x in extents[:-1] if x % 128)

    norm = (4+3)*128
    a = 512*n + index + 5*bank + 2*norm + directory([p//32 for p in sizes])
    b = 256*(2*n-min(sizes)) + split + norm
    b += directory([p//4 for p in sizes]) + directory([8*(p//128+1) for p in sizes])
    for key, extra in (("fused_B", 0), ("unfused_B", m*512)):
        assert a+extra == old["dyadic"][key] and b+extra == old["split"][key]
        components = [a, a+sum(bill["candidate_companion"].values()),
                      b, b+sum(bill["split_companion"].values())]
        for k, w in zip(ARMS, components):
            assert bill["writer_"+key][k] == w+extra
            assert bill[key][k] == w+extra+query[k]


def figure(rows, premium):
    series = list(accumulate((diff(r["joint_plus_source_B"]) for r in rows), initial=0))
    assert [r["offset"] for r in rows if not r["issued"]] == [230]
    assert (series[230], series[231], series[-1], premium) == (8266752, 628736, 1349888, 4046464)
    assert rows[230]["stops"] == [3, 3, 2, None]
    assert rows[230]["source_bits"] == 751744
    tree = ET.parse(PROOF / "fallback.svg")
    path = tree.find(".//{*}polyline")
    coords = path.get("points").split()
    for i, (val, pair) in enumerate(zip(series, coords, strict=True)):
        x, y = map(float, pair.split(","))
        assert abs((x-74)*384/920-i) < .022 and abs((407-y)/24-val/1e6) < .0021
    dashed, = [obj for obj in tree.findall(".//{*}line") if obj.get("stroke-dasharray")]
    assert dashed.get("y1") == dashed.get("y2") == f"{407 - 24*premium/1e6:.1f}"


def main(spots):
    snapshot()
    doc = (PROOF / "packing.md").read_text()
    separate = []
    total_details = 0
    for corpus in ("pg19", "ruler"):
        for length in (16384, 32768, 65536):
            case = f"{corpus}-{length}"
            live = read(PROOF / f"evidence/{case}.json.gz")
            old = read(OLD / f"walk/{case}-0-384.json")
            history = read(OLD / f"walk/{case}-0-384.jsonl.gz")
            manifest = read(BASE / f"rolling-generalization/capture-manifests/raw/smollm3/{case}/manifest.json")
            assert manifest["layer_file_sha256"]["layer_17.npz"] == live["source_sha256"] == old["source"]
            assert live["case"] == case
            checks = archived(case, live)
            total_details += len(checks)
            packed, sizes, alias = publications(case, length, live, checks)
            schedules = live["schedules"]
            assert set(schedules) == ({"0", "1", "2"} if packed else {"0"})
            reductions = []
            for name in sorted(schedules):
                schedule = schedules[name]
                rows = schedule["rows"]
                error = calls(case, length, int(name), rows, history, packed, sizes, alias)
                tally = stats(rows)
                assert {str(length): tally} == schedule["windows"]
                reductions.append(diff(tally["p95_B"]))
                print(case, name, "p95 saving", reductions[-1], "dense", tally["dense"], "max error", error)
            rows = schedules["0"]["rows"]
            primary = stats(rows)
            ledger = live["primary"]["lifecycle"]
            assert dict(primary, lifecycle=ledger) == live["primary"]
            writers(length, sizes, alias, ledger, primary["query_including_norm_B"], old)
            separate.append(dict(ledger, **primary))
            premium = -diff(ledger["writer_fused_B"])
            dense = -diff(primary["dense_query_including_norm_B"])
            issued = diff(primary["query_including_norm_B"]) + dense
            net = issued - dense - premium
            assert net == diff(ledger["fused_B"]) == diff(ledger["unfused_B"])
            label = ("PG-19" if corpus == "pg19" else "RULER") + f" {length//1024}K"
            redraws = " / ".join(f"{v:,}" for v in reductions[1:]) or "—"
            tail = primary["p95_B"]
            assert (f"| {label} | {tail[CP]:,} | {tail[SP]:,} | {reductions[0]:,} | "
                    f"{primary['packed_candidate_wins']} | {primary['dense']} | {redraws} |") in doc
            assert (f"| {label} | {issued:,} | {dense:,} | {premium:,} | {net:,} | "
                    f"{-diff(ledger['resident_B']):,} |") in doc
            if case == "pg19-65536":
                figure(rows, premium)
            if spots and case in SPOTS:
                trial = read(spots / f"{case}.json")
                for key in ("case", "split_packets", "source_sha256"):
                    assert trial[key] == live[key]
                assert set(trial["schedules"]) == set(schedules)
                for name, part in trial["schedules"].items():
                    assert part["rows"] == [schedules[name]["rows"][i] for i in SPOTS[case]]
                print("Matched partial run", case, trial["zlib"], live["zlib"])
    combined = read(PROOF / "evidence/six-separate.json.gz")
    assert combined["calls"] == sum(t["calls"] for t in separate) == 2304
    assert sum(t["packed_candidate_wins"] for t in separate) == 1922 and total_details == 26
    for field in ("writer_fused_B", "writer_unfused_B", "query_including_norm_B", "fused_B", "unfused_B"):
        assert combined[field] == {k: sum(h[field][k] for h in separate) for k in ARMS}
    for mode in ("fused", "unfused"):
        amounts = combined[mode + "_B"]
        columns = " | ".join(f"{amounts[k]:,}" for k in ARMS)
        assert (f"| Six separate | {mode} | {columns} | {diff(amounts):,} B "
                f"({diff(amounts)/amounts[SP]:.2%}) |") in doc
    print("Verified 2,304 primary calls, 1,536 redraws and 26 archived checkpoints.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spots", type=Path)
    main(parser.parse_args().spots)
