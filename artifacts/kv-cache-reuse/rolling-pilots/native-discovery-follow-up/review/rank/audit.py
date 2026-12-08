"""Independent line accountant for the frozen rank-partitioned Fourier replay."""

from argparse import ArgumentParser
from hashlib import file_digest
import heapq
import json
from pathlib import Path
import struct

import numpy as np


LINE = PAGE = WIDTH = 128
ROW = 2 * WIDTH
BANK = 3 * LINE
OFFSETS = (0, 127, 255, 383)
FIELDS = ("shared", "cold_only", "last_only", "complement")
CASES = ((65536, "all"), (16384, "ruler"), (32768, "ruler"), (65536, "ruler"))
TRAIN_PIN = "82b2999e4d8a90a185d43b64b00a66ec1f066a25eb498e7dd5f0ffb5b7df076f"


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def round_up(size, granule):
    return -(-size // granule) * granule


def line(size):
    return round_up(size, LINE)


def read_json(path):
    return json.loads(path.read_text())


def exponent_model(words):
    exponents = (words >> 7) & 255
    shifts = np.array([np.bincount(feature).argmax() for feature in exponents.T])
    counts = np.bincount(((exponents - shifts) % 256).ravel(), minlength=256)
    weights = [(int(count) + 1, (symbol,)) for symbol, count in enumerate(counts)]
    heapq.heapify(weights)
    depths = np.zeros(256, dtype=int)
    while len(weights) > 1:
        w0, t0 = heapq.heappop(weights)
        w1, t1 = heapq.heappop(weights)
        for symbol in t0 + t1:
            depths[symbol] += 1
        heapq.heappush(weights, (w0 + w1, t0 + t1))
    return shifts, depths


def lengths(words, model):
    shifts, depths = model
    exponents = (words >> 7) & 255
    encoded_bits = depths[(exponents - shifts) % 256].sum(axis=1)
    return np.minimum((encoded_bits + 7) // 8, WIDTH).tolist()


def wire_for_prefix(length_by_row, raw=0):
    """Each visited arena uses only a contiguous valid row prefix."""
    rows = len(length_by_row)
    pages = -(-rows // PAGE)
    return {
        "bank": BANK if rows else 0,
        "directory": line(8 * pages),
        "exponents": sum(LINE + line(sum(length_by_row[p:p+PAGE]))
                         for p in range(0, rows, PAGE)),
        "signed_mantissas": rows * WIDTH,
        "raw_suffix": raw * ROW,
    }


def pad(length_by_row, zero_record_size):
    rows = len(length_by_row)
    return length_by_row + [zero_record_size] * (round_up(rows, PAGE) - rows)


def publish(chunks, first_page):
    query = wire_for_prefix(chunks)
    next_page = first_page + len(chunks) // PAGE
    directory_slot = 8 * first_page
    directory_write = line(8 * next_page) - (directory_slot // LINE * LINE)
    return {
        "new_rows": len(chunks),
        "signed_mantissa_write_B": query["signed_mantissas"],
        "exponent_pages_write_B": query["exponents"],
        "exponent_directory_write_B": directory_write,
        "exponent_directory_reread_B": LINE if directory_slot % LINE else 0,
        "exponent_bank_write_B": query["bank"] if first_page == 0 else 0,
    }


def publication_total(bill):
    return sum(value for name, value in bill.items()
               if name.endswith(("_write_B", "_reread_B")))


def query_total(wire):
    return sum(sum(v.values()) if isinstance(v, dict) else v for v in wire.values())


def billing(root, receipt_path, raw, model, reference, cal):
    data = read_json(receipt_path)
    n = data["nominal"]
    cold = n - 512
    p = root / f"frozen-{n}-{cal}"
    case = reference[n]
    native = raw / f"pg19-{n}/layer_17.npz"
    assert sha(native) == case["archive_sha256"] == data["original_archive_sha256"]
    with np.load(native, allow_pickle=False) as archive:
        keys = archive["k"][:, 0]
        visible = archive["query_positions"][list(OFFSETS)] + 1
    assert visible.tolist() == [row["visible"] for row in data["query"]]
    length_by_row = lengths(keys, model)
    zero_length = lengths(np.zeros((1, WIDTH), dtype="<u2"), model)[0]
    folders = [p / f"physical-7000-{phase}" for phase in range(2)]
    names = {"rank.bin", "run0.bin"} | {
        f"{kind}{head}.bin" for head in range(4) for kind in ("header", "coeff")
    }
    ranks = []
    summary = []
    for phase, folder in enumerate(folders):
        assert {f.name for f in folder.iterdir()} == names
        assert sha(folder / "rank.bin") == data["rank_wire_sha256"][phase]
        rank = np.frombuffer((folder / "rank.bin").read_bytes(), "<u2").tolist()
        assert rank == sorted(set(rank)) and len(rank) == 7768 and rank[-1] < cold
        assert struct.unpack_from("<4Q", (folder / "run0.bin").read_bytes()) == (
            0, cold, data["phases"][phase], len(rank)
        )
        ranks.append(set(rank))
        summary.append(sum(line((folder / name).stat().st_size) for name in names))
    both = ranks[0] & ranks[1]
    only0 = ranks[0] - ranks[1]
    only1 = ranks[1] - ranks[0]
    omitted = set(range(cold)) - (ranks[0] | ranks[1])
    rows = dict(zip(FIELDS, (both, only0, only1, omitted), strict=True))
    assert sum(map(len, rows.values())) == cold
    assert data["cold_partition_rows"] == {name: len(ids) for name, ids in rows.items()}
    cold_lengths = {name: [length_by_row[i] for i in sorted(ids)] for name, ids in rows.items()}
    selected_bitmap = [line((len(rank) + 7) // 8) for rank in ranks]
    cold_publication = {}
    for name, chunks in cold_lengths.items():
        wire = pad(chunks, zero_length)
        stage = publish(wire, 0)
        stage["cumulative_retained_K_B"] = sum(wire_for_prefix(wire).values())
        cold_publication[name] = stage
    root_bytes = sum(summary)
    cold_fused = sum(map(publication_total, cold_publication.values())) + root_bytes + sum(selected_bitmap)
    assert data["publication"][0] == {
        "offset": 0, "backing": cold_publication, "root_B": root_bytes,
        "bitmap_B": sum(selected_bitmap), "fused_K_B": cold_fused
    }
    cold_resident = sum(v["cumulative_retained_K_B"] for v in cold_publication.values())
    accum = []

    def one(row, appended, calibration_control):
        phase = row["phase"]
        pool = cold + appended
        n_visible = row["visible"]
        assert row["pool"] == pool
        assert row["omitted_keys"] == cold - len(ranks[phase])
        bought = {"shared", ("cold_only", "last_only")[phase]}
        exact = {name: wire_for_prefix(chunk if name in bought or not row["issued"] else [])
                 for name, chunk in cold_lengths.items()}
        exact["chronological_append_and_suffix"] = wire_for_prefix(
            length_by_row[cold:pool], n_visible - pool
        )
        exact["selected_rank_bitmap_B"] = selected_bitmap[phase]
        exact["second_rank_on_dense_B"] = (
            0 if row["issued"] else line(2 * len(ranks[1-phase]))
        )
        assert exact == row["native_byte_ledger"]
        assert row["packed_exact_and_bitmap_reads_B"] == query_total(exact)
        assert row["packed_K_B"] == summary[phase] + appended // PAGE * LINE + query_total(exact)
        assert row["unchanged_summary_reads_B"] == summary[phase] + appended // PAGE * LINE
        ctl_path = p / calibration_control
        assert sha(ctl_path) == row["baseline_receipt_sha256"]
        control = read_json(ctl_path)
        assert row["original_raw_K_B"] == control["query_K"]
        assert row["original_V_B"] == control["query_V"]
        assert row["original_norm_B"] == LINE
        assert row["ordinary_fraction_upper"] == control["original_ordinary_fraction_upper"]
        assert (control["issued"], control.get("failed")) == (row["issued"], row["reason"])
        if row["issued"]:
            assert row["word_sha256"] == control["output_sha256"]
            assert row["sampled_word_checks"] == control["checks"]
        else:
            assert row["original_V_B"] == n_visible * ROW
            assert row["word_sha256"] == control["complete"]["output_FP32_sha256"]
            assert row["exact_dense_word_checks"] == control["complete"]["directed_RMS_bounds"]
        return exact

    for i, offset in enumerate(OFFSETS):
        row = data["query"][i]
        assert row["offset"] == offset and row["phase"] == int(offset > 191)
        novel = i * PAGE
        tail = row["visible"] - row["pool"]
        if i:
            assert (p / f"append-{i}.bin").stat().st_size == LINE
            stage = publish(length_by_row[cold+novel-PAGE:cold+novel], i-1)
            stage["cumulative_retained_K_B"] = sum(
                wire_for_prefix(length_by_row[cold:cold+novel]).values()
            )
            assert data["publication"][i] == {
                "backing": stage, "fused_K_B": publication_total(stage) + LINE,
                "offset": offset, "root_B": LINE
            }
            accum.append(stage)
        assert row["resident_K_B"] == (
            cold_resident + root_bytes + sum(selected_bitmap) + i * LINE + tail * ROW
            + (accum[-1]["cumulative_retained_K_B"] if accum else 0)
        )
        one(row, novel, f"paid-{offset}.json")
    if data["dense_fixture"]:
        assert cal == "all" and not data["dense_fixture"]["issued"]
        one(data["dense_fixture"], 0, "fallback.json")
    comparator_rows = {r["offset"]: r for r in case["rows"]}
    assert tuple(comparator_rows) == OFFSETS
    for row in data["query"]:
        assert (row["pool"], row["visible"]) == tuple(
            comparator_rows[row["offset"]][key] for key in ("pool", "visible")
        )
    raw_tail = (int(visible[-1]) - cold) * ROW
    shared = int(visible[-1]) * ROW + len(OFFSETS) * LINE
    assert raw_tail == case["common_write_B"]["cold_raw_K_tail_B"] + OFFSETS[-1] * ROW
    assert shared == (case["common_write_B"]["cold_raw_V_B"] +
                      OFFSETS[-1] * ROW + case["common_write_B"]["norm_B"])
    assert data["cold_original_input_pass_B"] == cold * ROW
    assert sum(s["unfused_input_K_reread_B"] for s in case["publication"]) == (
        cold + (len(OFFSETS) - 1) * PAGE
    ) * ROW

    keys = raw_tail + cold_fused + sum(publication_total(s) + LINE for s in accum)
    summary_rows = []
    for window in ((0, 3), (0, 1, 2, 3)):
        observed = data["lifecycle"][str(len(window))]
        our_query = sum(sum(data["query"][i][item] for item in
                            ("packed_K_B", "original_V_B", "original_norm_B")) for i in window)
        total = our_query + keys + shared
        assert (observed["joint_query_B"], observed["packed_fused_K_B"],
                observed["joint_fused_total_B"]) == (our_query, keys, total)
        arms = {}
        for layout in ("signed", "split"):
            matched_keys = raw_tail
            old_dir_reads = 0
            prev = 0
            for stage in case["publication"]:
                layout_stage = stage["layouts"][layout]
                assert layout_stage["fused_K_write_B"] == (
                    layout_stage["data_write_B"] + layout_stage["directory_write_B"]
                )
                assert layout_stage["resident_K_B"] >= prev + layout_stage["data_write_B"]
                prev = layout_stage["resident_K_B"]
                matched_keys += layout_stage["fused_K_write_B"]
                old_dir_reads += layout_stage["directory_old_read_B"]
            query = 0
            for i in window:
                row = comparator_rows[OFFSETS[i]]
                ctrl = row[layout]
                assert query_total(ctrl["terms"]) == ctrl["query_K_B"]
                query += ctrl["query_K_B"] + row["common"]["V_B"] + row["common"]["norm_read_B"]
            margin = query + matched_keys + shared - total
            assert observed["matched"][layout] == {
                "fused_key_publication_B": matched_keys,
                "joint_query_B": query,
                "joint_fused_total_B": query + matched_keys + shared,
                "savings_B": margin,
            }
            arms[layout] = {
                "query_savings_B": query - our_query,
                "fused_joint_savings_B": margin,
                "with_comparator_directory_reread_B": margin + old_dir_reads,
                "with_one_extra_cold_input_pass_B": margin - cold * ROW,
            }
        summary_rows.append({"queries": len(window), "joint_queries_B": our_query,
                             "publication_K_B": keys, "shared_V_and_norm_writes_B": int(shared),
                             "arms": arms})
    return {
        "nominal": n, "calibration": cal, "cold_shape": [cold, WIDTH],
        "rounding_rows_by_arena": {name: len(pad(c, zero_length)) - len(c)
                                  for name, c in cold_lengths.items()},
        "issued_at": [r["offset"] for r in data["query"] if r["issued"]],
        "fallback_at": [r["offset"] for r in data["query"] if not r["issued"]],
        "joint_lifetimes": summary_rows,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("producer", type=Path)
    parser.add_argument("receipts", type=Path)
    args = parser.parse_args()
    assert __debug__
    train = args.raw / "ruler-65536/layer_17.npz"
    assert sha(train) == TRAIN_PIN
    with np.load(train, allow_pickle=False) as archive:
        model = exponent_model(archive["k"][:, 0])
    reference = {case["nominal"]: case for case in
                 read_json(args.producer / "matched-seals.json")["cases"]}
    audit = [billing(args.producer, args.receipts / f"{n}-{cal}-packed.json",
                     args.raw, model, reference, cal) for n, cal in CASES]
    print(json.dumps(audit, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
