"""Check K3 receipts against the pinned walks and cold and append geometry.

Run at repository root. No reader, reporting module or third-party imports.
"""
from argparse import ArgumentParser
from fractions import Fraction
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path


CAPTURES = Path("artifacts/kv-cache-reuse/rolling-generalization/capture-manifests/raw/smollm3")
SIZES = (16384, 32768, 65536)
CASES = [f"{source}-{n}" for source in ("pg19", "ruler") for n in SIZES] + ["nested"]
OFFSETS = (0, 127, 255, 383)
T = 1 << 40


def read(path):
    return json.loads(path.read_bytes())


def unpack(path):
    return gzip.decompress(path.read_bytes())


def pad(n):
    return (n+127)//128 * 128


def nearest95(values):
    return sorted(values)[math.ceil(Fraction(19*len(values), 20))-1]


def extend(old, new):
    """A partial old line requires a read and rewrite in addition to new lines."""
    assert old < new
    dirty = 128 if old % 128 else 0
    return dirty, pad(new) - pad(old) + dirty


def provenance(evidence, case, sizes):
    if case == "nested":
        spec = read(evidence/"nested.json")
        assert (spec["layer"], spec["kv_group"]) == (17, 0)
        assert [(w["nominal"], w["query_begin"], w["visible"]) for w in spec["windows"]] == [
            (n, n-448, n-64) for n in sizes]
        return spec["archive_sha256"]
    n, = sizes
    spec = read(CAPTURES/case/"manifest.json")
    assert spec["model"] == "HuggingFaceTB/SmolLM3-3B"
    assert spec["revision"] == "a07cc9a04f16550a088caea529712d1d335b0ac1"
    assert (spec["dim"], spec["query_heads"], spec["kv_heads"]) == (128, 16, 4)
    assert spec["query_positions"] == list(range(n-448, n-64))
    assert spec["nominal_context"] == n and spec["final_visible"] == n-64
    return spec["layer_file_sha256"]["layer_17.npz"]


def writer(first_visible, last_visible, phases, rank_pages, last, meta):
    """Reconstruct every publication from row counts, widths and separate split rank extents."""
    first = (first_visible-64)//128
    end = (last_visible-64)//128
    assert len(rank_pages) == end and all(v > 0 and v % 128 == 0 for v in rank_pages)
    steps = end-first+1
    bank = 33024 + 2688*phases
    dyadic, split = last["writer"]["seals"], last["split"]["publication"]
    assert len(dyadic) == len(split) == steps
    prev = data_so_far = 0
    reads = writes = 0
    candidate, baseline = [], []
    for j, pages in enumerate(range(first, end+1)):
        m = 128*pages
        width = 4 if pages < 128 else 8
        added = (pages-prev)*128
        # At the nested transition the previous 127 pages are read at width four.
        # Replace their frontier and cover the incoming page, all at width eight.
        merge = prev == 127
        old_nodes = prev*128*16//4*phases if merge else 0
        cells = 16*(m if merge else added)//width*phases
        dirty, radii = extend(4*prev, 4*pages)
        a = dyadic[j]
        assert a["old_pool"] == prev*128 and a["pool"] == m
        assert a["visible"] == (m+64 if prev else first_visible)
        assert (a["width"], a["page"], a["phase_count"]) == (width, 128, phases)
        assert a["combine"] == merge and not a["rebuild"] and a["rebuild_K_B"] == 0
        assert (a["old_node_read_B"], a["node_write_B"]) == (old_nodes, cells)
        assert (a["prefix_write_B"], a["rail_write_B"]) == (64*added, 4*added)
        assert (a["calibration_read_B"], a["calibration_write_B"]) == (bank, 0 if prev else bank)
        assert a["descriptor_read_B"] == a["norm_read_B"] == (128 if prev else 0)
        assert a["descriptor_write_B"] == a["norm_write_B"] == 128
        assert (a["ball_read_B"], a["ball_write_B"]) == (dirty, radii)
        assert a["unfused_new_K_B"] == a["unfused_new_V_B"] == 256*added
        load = bank + 128*bool(prev) + old_nodes + dirty
        store = bank*(not prev) + 128 + 68*added + cells + radii
        norm = 256 if prev else 128
        candidate.append(load + store + norm)
        reads += load
        writes += store

        # Split has 68 B per sealed row before ranks and directories. The
        # page offsets include a sentinel. Each eight rows need a 2 B locator.
        data = 68*added + sum(rank_pages[prev:pages])
        data_so_far += data
        d0, page = extend(8*(prev+1) if prev else 0, 8*(pages+1))
        d1, checkpoint = extend(32*prev, 32*pages)
        b = split[j]
        assert b["new_rows"] == added and b["pool"] == m
        assert b["page_directory_write_B"] == page and b["checkpoint_directory_write_B"] == checkpoint
        assert b["directory_old_read_B"] == d0+d1 and b["directory_write_B"] == page+checkpoint
        assert b["data_write_B"] == data and b["fused_K_write_B"] == data+page+checkpoint
        assert b["resident_K_B"] == data_so_far + pad(8*(pages+1)) + pad(32*pages)
        assert b["unfused_input_K_reread_B"] == added*256 and b["common_norm_write_B"] == 128
        baseline.append(data + d0 + d1 + page + checkpoint + norm)
        prev = pages

    raw = (last_visible-first_visible)*512
    cold = first_visible*512 + candidate[0]
    cold_split = (2*first_visible-128*first)*256 + baseline[0]
    fused = cold + raw + sum(candidate[1:])
    split_fused = cold_split + raw + sum(baseline[1:])
    d = meta["dyadic"]
    assert d["index_read_B"] == reads and d["index_write_B"] == writes
    assert d["common_norm_B"] == 128*(2*steps-1)
    assert d["fused_B"] == last["writer"]["fused_B"] == fused
    assert meta["split"]["fused_B"] == split_fused
    assert d["unfused_B"] - fused == meta["split"]["unfused_B"] - split_fused == 512*m
    space = 128 + bank + 68*m + 16*(m//width)*phases + pad(4*end)
    return dict(publications=steps, cold_B=cold, cold_split_B=cold_split, raw_appends_B=raw,
                later_seals_B=sum(candidate[1:]), later_split_seals_B=sum(baseline[1:]),
                index_B=space, read_B=reads, write_B=writes, fused_B=fused, split_fused_B=split_fused)


def checkpoint(evidence, case, nominal, off, row, detail, last, bank, source):
    paid = detail["reader"]
    count = 1 + (paid["pool"]-last["writer"]["seals"][0]["pool"])//128
    assert detail["bank_sha256"] == bank and detail["layer_sha256"] == source
    assert detail["writer"]["seals"] == last["writer"]["seals"][:count]
    assert detail["split"]["publication"] == last["split"]["publication"][:count]
    assert paid["visible"] == row["visible"] and paid["seed"] == 2026121117+paid["visible"]-65216
    assert paid["output_sha256"] == row["output_sha256"]
    raw = read(evidence/"mass"/f"{case}-{nominal}-{off}-mass.json")
    assert raw["bank"] == bank and raw["source"] == source and raw["row"] == row
    before, after = paid["traffic"], raw["detail"]["traffic"]
    assert before["K_B"] == row["primary_K_B"]
    assert after["K_B"] == sum(after["K_terms_B"].values()) == row["K_B"]
    assert after["address_sha256"]["K_rows"] == row["raw_digest"]
    for key in ("V_B", "value_rows", "value_requests", "norm_B"):
        assert before[key] == after[key]
    assert before["address_sha256"]["V_rows"] == after["address_sha256"]["V_rows"]
    for count, charge in zip(after["code_rows"], row["prefix_B"]):
        assert charge//128 <= count <= charge//32


def call(original, added, nominal, offset):
    c, a = original, added
    n = nominal-447+offset
    m = (n-64)//128*128
    width = 4 if nominal == 16384 else 8
    retained = n-m+1
    assert (c["nominal"], c["offset"], c["visible"], c["pool"], c["regions"]) == (
        nominal, offset, n, m, m//width)
    assert c["phase"] == nominal-448+min(OFFSETS, key=lambda k: abs(k-offset))
    assert all(a[k] == c[k] for k in ("visible", "offset", "nominal", "output_sha256"))
    assert [int(x) if x != "-" else None for x in c["levels"].split("/")] == a["mark_stop"]
    assert c["proposals"] == a["primary_proposals"]
    assert c["random_bits"] == a["source_bits"] and a["source_bits"] % 64 == 0
    assert c["norm_B"] == 128 and c["dense_K_B"] == n*256
    coarse = 128 + 33024 + 2688 + (m//128)*512 + pad(m//32) + 16*m//width
    assert c["coarse_B"] == coarse
    assert c["raw_K_B"] % 256 == 0 and c["raw_K_B"] >= 256*retained
    prior = c["raw_K_B"] + c["prefix_1_B"] + c["prefix_2_B"] + coarse
    assert prior == a["primary_K_B"] == c["K_B"]
    x, y = a["prefix_B"]
    assert x % 128 == y % 128 == 0 and 0 <= c["prefix_2_B"] <= y <= x <= 32*m
    assert 0 <= c["prefix_1_B"] <= x and a["extra_rows"] >= 0
    assert a["K_B"] == coarse + x + y + 256*a["original_rows"]
    assert a["extra_K_B"] == a["K_B"]-prior == x+y-c["prefix_1_B"]-c["prefix_2_B"]+256*a["extra_rows"]
    assert 0 <= a["unopened"] == n-a["original_rows"] <= m-1
    assert len(a["observed"]) == len(a["upper"]) == 4
    assert all(0 <= Fraction(obs) <= Fraction(cap) <= Fraction(1, 40)
               for obs, cap in zip(a["observed"], a["upper"]))
    inclusive = a["K_B"] + 128 + pad(a["source_bits"]//8)
    assert 0 <= a["whole_skips"] <= c["skipped"]
    if c["issued"]:
        assert a["reason"] == "refined" and a["extra_K_B"] > 0 and a["original_rows"] < n
        assert not c["k3_passed"] and Fraction(c["missed_mass_bound"]) > Fraction(1, 40)
        s0, s1, s2 = a["stage_skips"]
        assert min(s0, s1, s2) >= 0 and a["unopened"] == s0+s1+s2
        # An untouched region must leave entirely at the coarse screen.
        # Every sealed non-sink key except those leaving at earlier screens
        # requires the corresponding prefix, including earlier raw purchases.
        assert a["whole_skips"]*width <= s0
        assert pad(32*(m-1-s0)) <= x <= 32*(m-width*a["whole_skips"])
        assert pad(32*(m-1-s0-s1)) <= y
        assert len(a["ticks"]) == 4
        for t, cap in zip(a["ticks"], a["upper"]):
            assert a["unopened"] <= t < T
            assert Fraction(math.nextafter(cap, 0.)) <= Fraction(t, t+39*T)
        assert inclusive < n*256
    else:
        assert c["reason"] == "grid exhaustion" and a["reason"] == "primary dense"
        assert a["extra_K_B"] == a["unopened"] == a["whole_skips"] == 0
        assert a["original_rows"] == n and a["K_B"] > n*256 and max(a["upper"]) == 0
    return dict(key=a["K_B"], inclusive=inclusive, dense=n*256, selective=bool(c["issued"]),
                skip=bool(a["whole_skips"]), extra=a["extra_K_B"], cap=max(a["upper"]),
                observed=max(a["observed"]), initial=c["missed_mass_observed"])


def summarize(rows, control):
    columns = ("key", "inclusive", "dense")
    p95 = [nearest95([r[k] for r in rows]) for k in columns]
    assert p95 == [control["p95"][k] for k in ("K_B", "incl_norm_source_B", "dense_K_B")]
    selected = [r for r in rows if r["selective"]]
    skips = sum(r["skip"] for r in rows)
    assert control["calls"] == len(rows) and control["calls_with_whole_skips"] == skips
    assert control["below_dense_incl_norm_source"] == len(selected)
    return dict(calls=len(rows), dense_exits=len(rows)-len(selected), any_skip=skips,
                p95_key_B=p95[0], p95_inclusive_B=p95[1], p95_dense_B=p95[2],
                min_selective_margin_B=min(r["dense"]-r["inclusive"] for r in selected),
                extra_B=sum(r["extra"] for r in rows),
                largest_observation=max(r["observed"] for r in rows),
                largest_cap=max(r["cap"] for r in rows),
                initial_within=sum(Fraction(r["initial"]) <= Fraction(1, 40) for r in selected))


def witnesses(evidence, review):
    # Compare the independently produced necessary and sufficient tests.
    # The two deficits use different relaxations, so only their order is fixed.
    results = {}
    for item in read(evidence/"optimum.json"):
        offset = item["offset"]
        oracle = review["pilots"][str(offset)]["free_oracle"]
        assert item["dual"] == oracle["dual"] and item["ranking"] == oracle["primal"]
        assert item["separate_head_floors"] == oracle["per_head_lower_bounds"]
        weak = Fraction(item["shortfall_units"], 2**item["scale_power"])
        assert Fraction(oracle["dual_deficit_at_one_less"]) >= weak > 0
        assert item["rows_sha256"] == oracle["rows_sha256"] and item["upper"] == oracle["upper"]
        assert max(map(Fraction, item["upper"])) < Fraction(1, 40)
        assert item["candidate_rows"] == oracle["eligible"] and item["extra_rows"] == oracle["extra_K_rows"]
        assert item["extra_B"] == oracle["extra_K_B"] == 256*item["extra_rows"]
        before = read(evidence/f"pg19-65536-{offset}.json")["reader"]["traffic"]
        # Every purchased non-sink sealed raw key was reached at depth two.
        # Account for the possible sink lane on a staged first physical line.
        available = before["K_terms_B"]["prefix_2"]//32 - (before["key_rows"]-65)
        sink = available-item["candidate_rows"]
        assert sink in (0, 1)
        results[str(offset)] = dict(rows=item["extra_rows"], raw_B=item["extra_B"],
                                    eligible=item["candidate_rows"], inferred_sink_lane=bool(sink))
    assert set(results) == {"127", "255"}
    return results


def tables(pack, windows, prices):
    """Read the three public tables without importing their rendering code."""
    lines = (pack/"histories.md").read_text().splitlines()

    def extract(header):
        start, = [i for i, line in enumerate(lines) if line.startswith(header)]
        rows = {}
        for line in lines[start+2:]:
            if not line.startswith("|"):
                break
            name, *numbers = [part.strip() for part in line.strip("|").split("|")]
            assert name not in rows
            rows[name] = [int(v.replace(",", "")) for v in numbers]
        return rows

    query = extract("| Window | K3 K |")
    writer_rows = extract("| History | Index space |")
    append = extract("| History | Cold |")
    assert len(query) == 9 and len(append) == len(writer_rows) == 7
    for key in ("pg19", "ruler", "nested"):
        title = dict(pg19="PG-19", ruler="RULER", nested="Nested")[key]
        for n in SIZES:
            case = f"{key}-{n}"
            label = f"{title} {n//1024}K"
            r = windows[case]
            assert query[label] == [r["p95_key_B"], r["p95_inclusive_B"], r["p95_dense_B"],
                                    r["calls"]-r["dense_exits"], r["any_skip"]]
            if key == "nested":
                if n != SIZES[-1]:
                    continue
                label, case = "Nested, full", "nested"
            p = prices[case]
            assert writer_rows[label] == [p[k] for k in (
                "index_B", "read_B", "write_B", "fused_B", "split_fused_B")]
            assert append[label] == [p[k] for k in (
                "cold_B", "cold_split_B", "raw_appends_B", "later_seals_B", "later_split_seals_B")]


def check(pack):
    evidence = pack/"evidence"
    primary = read(evidence/"walk/summary.json")
    mass = read(evidence/"mass/summary.json")
    review = read(pack/"review/mass/receipt.json")
    bank = sha256((pack/"prefill-bank.bin").read_bytes()).hexdigest()
    assert bank == primary["bank_sha256"] == review["bank"]
    native = read(pack/"review/walk/native.json")
    nested = json.loads(unpack(evidence/"nested-details.json.gz"))
    assert len(nested) == 12
    separate, prices, windows = [], {}, {}
    for case in CASES:
        sizes = SIZES if case == "nested" else (int(case.split("-")[1]),)
        count = 384*len(sizes)
        source = provenance(evidence, case, sizes)
        stem = evidence/"walk"/f"{case}-0-{count}"
        meta = read(stem.with_suffix(".json"))
        assert meta["source"] == source == native[case]["source"] and meta["bank"] == bank
        first = unpack(stem.with_suffix(".jsonl.gz"))
        second = unpack(evidence/"mass"/f"{case}-mass.jsonl.gz")
        receipts = review["histories"][case]
        assert sha256(first).hexdigest() == primary["jsonl_sha256"][case] == receipts["primary_sha256"]
        assert sha256(second).hexdigest() == mass["jsonl_sha256"][case] == receipts["rows_sha256"]
        original, added = [list(map(json.loads, body.splitlines())) for body in (first, second)]
        assert len(original) == len(added) == count
        last = nested["nested-65536-383.json"] if case == "nested" else read(evidence/f"{case}-383.json")
        prices[case] = writer(sizes[0]-447, sizes[-1]-64, 4*len(sizes), native[case]["rank_page_B"], last, meta)
        assert prices[case]["index_B"] == receipts["publication"]["index_final_B"]
        rows = []
        for j, nominal in enumerate(sizes):
            for offset in range(384):
                i = j*384+offset
                rows.append(call(original[i], added[i], nominal, offset))
                if offset in OFFSETS:
                    if case == "nested":
                        log = nested[f"nested-{nominal}-{offset}.json"]
                    else:
                        log = read(evidence/f"{case}-{offset}.json")
                    checkpoint(evidence, case, nominal, offset, added[i], log, last, bank, source)
            if case == "nested":
                windows[f"nested-{nominal}"] = summarize(rows[-384:], mass["nested_windows"][str(nominal)])
        windows[case] = summarize(rows, mass["histories"][case])
        if case != "nested":
            separate.extend(rows)
    windows["six_separate"] = summarize(separate, mass["six_separate"])
    tables(pack, windows, prices)
    return dict(queries=windows, writers=prices, oracle=witnesses(evidence, review))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pack", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.pack), indent=2, sort_keys=True, allow_nan=False))
