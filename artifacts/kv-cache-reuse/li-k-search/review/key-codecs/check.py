"""Replay complete frames and cold/full-publication comparisons for both panels."""
import argparse
from collections import Counter
import ctypes
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zlib

import numpy as np


HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
REPO = SEARCH.parents[2]
SUBJECT = SEARCH / "review/root-aggregate-controls"
KINDS = ("mass_1_over_40", "RMS_value")
LAYERS = (0, 13, 27)
LENGTHS = (4097, 4098, 16385, 16386)
CODECS = ("original_le", "global_byte_planes", "global_bit_planes",
          "coordinate_byte_planes", "coordinate_bit_planes",
          "xor_coordinate_byte_planes", "xor_coordinate_bit_planes")
POLICIES = {"primary_4": "coarse_batched_spectrum", "primary_16": "fine_batched_spectrum",
            "secondary_no_mark": "no_mark_per_key_spectrum"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_text())


def check_manifest(path, base):
    entries = {}
    for line in path.read_text().splitlines():
        expected, relative = line.split(maxsplit=1)
        assert relative not in entries and sha((base / relative).read_bytes()) == expected, relative
        entries[relative] = expected
    return entries


def aligned(size):
    return ((size + 127) // 128) * 128


class Layouts:
    def __init__(self, build):
        library = Path(build) / "planes.so"
        subprocess.run(["cc", "-std=c99", "-O3", "-fPIC", "-shared", str(HERE / "planes.c"),
                        "-o", str(library)], check=True)
        self.lib = ctypes.CDLL(str(library))
        for fn in (self.lib.encode_layout, self.lib.decode_layout):
            fn.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_size_t,
                           ctypes.c_uint, ctypes.c_void_p]
            fn.restype = None

    def layout(self, raw, rows, dim, code, encode):
        assert len(raw) == 2 * rows * dim and 1 <= code <= 7
        buf = ctypes.create_string_buffer(len(raw))
        fn = self.lib.encode_layout if encode else self.lib.decode_layout
        fn(raw, rows, dim, code, buf)
        return buf.raw

    def publish(self, original, code):
        dim = 128
        rows, remainder = divmod(len(original), 2 * dim)
        assert remainder == 0
        transformed = self.layout(original, rows, dim, code, True)
        payload = zlib.compress(transformed, level=9)
        header = b"KZ01" + bytes([code, 9]) + dim.to_bytes(2, "little")
        for count in (rows, len(original), len(payload)):
            header += count.to_bytes(8, "little")
        return header.ljust(128, b"\0") + payload.ljust(aligned(len(payload)), b"\0")

    def open_frame(self, frame):
        assert frame[:4] == b"KZ01" and frame[5] == 9
        code = frame[4]
        dim = int.from_bytes(frame[6:8], "little")
        rows = int.from_bytes(frame[8:16], "little")
        raw_n = int.from_bytes(frame[16:24], "little")
        comp_n = int.from_bytes(frame[24:32], "little")
        assert dim == 128 and rows * dim * 2 == raw_n and 1 <= code <= 7
        assert frame[32:128] == bytes(96) and len(frame) == 128 + aligned(comp_n)
        assert frame[128 + comp_n:] == bytes(aligned(comp_n) - comp_n)
        stream = zlib.decompressobj()
        body = stream.decompress(frame[128:128 + comp_n]) + stream.flush()
        assert stream.eof and not stream.unused_data and not stream.unconsumed_tail
        assert len(body) == raw_n
        return self.layout(body, rows, dim, code, False), comp_n


def fixtures(layouts, reported):
    # Import the subject solely to cross-check the synthetic fixtures in both directions.
    # The entire native sweep below uses independent serialization/decoding.
    spec = importlib.util.spec_from_file_location("codec_under_review", SUBJECT / "full_key_codecs.py")
    subject = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(subject)
    edge = np.zeros((3, 128), dtype="<u2")
    edge[0, :8] = (0, 32768, 1, 32769, 16256, 49024, 32639, 65407)
    edge[1] = edge[0, ::-1]
    edge[2] = edge[0] ^ edge[1]
    assert set(reported["edge_decode_sha256"].values()) == {sha(edge.tobytes())}
    inputs = {"registered_signed_zeros": edge, "one_zero_row": np.zeros((1, 128), "<u2"),
              "all_65536_word_patterns": np.arange(65536, dtype="<u2").reshape(512, 128)}
    for n in (2, 4, 5, 6, 7, 8, 9, 17):
        body = hashlib.shake_256(f"codec-audit-fixture-{n}".encode()).digest(256 * n)
        inputs[f"shaken_bytes_{n}_rows"] = np.frombuffer(body, dtype="<u2").reshape(n, 128)
    out = {}
    for name, words in inputs.items():
        original = words.tobytes()
        sizes = []
        for code in range(1, 8):
            frame = layouts.publish(original, code)
            other, other_payload = subject.publish(words, code)
            checked, payload = layouts.open_frame(other)
            assert checked == original and subject.restore(frame) == original
            assert payload == other_payload and frame == other
            sizes.append(len(frame))
        minimum = min(sizes)
        tied_ids = [i for i, size in enumerate(sizes, start=1) if size == minimum]
        chosen = subject.one_call(words)
        assert chosen["selected_frame_B"] == minimum
        assert chosen["selected_codec"] == CODECS[min(tied_ids) - 1]
        out[name] = {"rows": len(words), "raw_B": len(original), "input_sha256": sha(original),
                     "exact_frames": 7, "frame_B_by_id": sizes, "minimum_ids": tied_ids,
                     "selected_id": min(tied_ids), "negative_zero_words": int((words == 32768).sum())}
    assert out["one_zero_row"]["minimum_ids"] == list(range(1, 8))
    assert min(out["shaken_bytes_17_rows"]["frame_B_by_id"]) > 17 * 256
    return out


def exact_grid(words):
    exponents = (words >> 7) & 255
    mantissas = (words & 127).astype("i8") + np.where(exponents > 0, 128, 0)
    assert exponents.max() < 255
    powers = np.maximum(exponents.astype("i8"), 1) - 134
    shifts = np.where(mantissas == 0, 0, powers - powers[mantissas != 0].min())
    assert shifts.min() >= 0 and int(mantissas.max()) << int(shifts.max()) < 2**63
    return np.where((words & 32768) != 0, -mantissas, mantissas) << shifts


def dot_ranks(keys, queries, pool):
    kk, qq = exact_grid(keys), exact_grid(queries)
    assert int(np.abs(kk).max()) * int(np.abs(qq).sum(axis=1).max()) < 2**63
    dots = kk[:pool] @ qq.T
    ids = np.arange(pool)
    return [np.lexsort((ids, -col)) for col in dots.T]


def selected_values(control, orders, pool, n):
    # Keep each frozen stopping count. Recover its full ordered row list from exact
    # original-word scores and check both order digests before charging the union.
    fixed = np.arange(pool, n)
    retained = []
    for head, ranked in zip(control["heads"], orders, strict=True):
        ids = np.r_[ranked[:head["pool_retained"]], fixed]
        assert sha(ids.astype("<u4").tobytes()) == head["retained_ID_order_sha256"]
        retained.append(ids)
    values = np.unique(np.concatenate(retained))
    assert 256 * len(values) == control["original_V_B"]
    return len(values), sha(values.astype("<u4").tobytes())


def ledgers(primary, per_key, criterion, controls):
    bills = {}
    caps = {}
    for arm in primary["arms"]:
        resolution = arm["cells"]
        for method, closure in arm["closures"][criterion].items():
            assert closure["controls"] == controls
            without_tape = sum(closure["charged_source_index"].values())
            tape = arm["opening"]["external_tape_B"]
            assert tape > 0 and without_tape == closure["cold_source_index_B"]
            cost = without_tape + tape
            assert cost == closure["cold_including_external_tape_B"]
            if method == "moment":
                bills[f"primary_{resolution}"] = cost
            else:
                assert method == "cap"
                caps[f"batched_{resolution}"] = cost
    for mode in per_key["modes"]:
        marked = mode["mark_stage"]
        for method, result in mode["results"].items():
            cell = result[criterion]
            assert cell["controls"] == controls
            charge = cell["charged"]
            assert charge["external_tape_B"] == mode["opening"]["external_tape_B"]
            assert (charge["external_tape_B"] > 0) == marked
            cost = sum(charge.values())
            assert cost == cell["cold_including_external_tape_B"]
            if method == "cap":
                caps["per_key_marked" if marked else "per_key_unmarked"] = cost
            else:
                assert method == "moment" and not marked
                bills["secondary_no_mark"] = cost
    assert set(bills) == set(POLICIES) and len(caps) == 4
    return bills, caps


def cost_comparison(keys, q, full, eager, primary, per_key, packed, expected):
    n = len(keys)
    pool = (n - 64) // 128 * 128
    assert pool == full["pool"] == eager["pool"] == primary["pool"]
    ranks = dot_ranks(keys, q, pool)
    outputs = {}
    for kind in KINDS:
        ctrl = full["criteria"][kind]
        value_count, value_id_hash = selected_values(ctrl, ranks, pool, n)
        norm = aligned(2 * pool) if kind == "RMS_value" else 0
        assert ctrl["value_norm_metadata_B"] == norm and ctrl["all_original_K_B"] == 256 * n
        other = 256 * value_count + norm
        historical = full["actual_whole_native_K_codec"]["smaller_sequential_B"]
        controls = {"raw_allK_select_V_B": keys.nbytes + other,
                    "compressed_allK_select_V_B": historical + other,
                    "frozen_eager_4bit_B": eager["criteria"][kind]["eager"]["best_global_eager_index_and_KV_B"]}
        assert ctrl["cold_raw_score_index_and_KV_B"] == controls["raw_allK_select_V_B"]
        assert ctrl["cold_whole_packed_K_plus_norm_and_V_B"] == controls["compressed_allK_select_V_B"]
        bills, caps = ledgers(primary, per_key, kind, controls)
        new_full = packed + other
        old_best = min(*controls.values(), *caps.values())
        best = min(old_best, new_full)
        item = expected[kind]
        assert new_full == item["new_full_K_plus_selected_V_B"]
        assert other == item["unchanged_value_and_norm_B"]
        assert historical + other == item["old_full_K_plus_selected_V_B"]
        methods = {}
        for name, cost in bills.items():
            assert item["methods"][name] == {"cold_B": cost, "wins_all": cost < best}
            methods[name] = {"cold_B": cost, "strict_old": cost < old_best,
                             "strict_new_full": cost < new_full, "strict_all": cost < best,
                             "margin_to_best_control_B": best - cost}
        outputs[kind] = {"other_controls_B": {**controls, **caps},
                         "selected_V_rows": value_count, "selected_V_union_sha256": value_id_hash,
                         "pool_norm_B": norm, "new_full_B": new_full, "methods": methods}
    return outputs


def native(layouts, reported, paths, backing_path):
    reported_calls = {(c["panel"], c["layer"], c["rows"]): c for c in reported["calls"]}
    assert len(reported_calls) == len(reported["calls"]) == 24
    out = []
    for panel, (capture, ledgers_dir, baseline) in paths.items():
        manifest = read(capture / "manifest.json")
        assert manifest["model"] == "Qwen/Qwen3-0.6B" and manifest["head_dimension"] == 128
        for layer in LAYERS:
            source = capture / f"layer-{layer:02}.npz"
            metadata = manifest["captures"][source.name]
            assert sha(source.read_bytes()) == metadata["file_sha256"]
            p = read(ledgers_dir / f"receipt-{layer:02}.json")
            s = read(ledgers_dir / f"incremental-{layer:02}.json")
            f = read(baseline / f"allkeys-{layer:02}.json")["result"]
            e = read(baseline / f"adaptive-{layer:02}.json")["result"]
            assert all(x["layer"] == layer for x in (p, s, f, e))
            assert all(x["capture_sha256"] == metadata["file_sha256"] for x in (p, s))
            assert all(x["source_sha256"] == metadata["file_sha256"] for x in (f, e))
            with np.load(source, allow_pickle=False) as archive:
                arrays = {name: archive[name] for name in archive.files}
            for name, array in arrays.items():
                assert sha(array.tobytes()) == metadata["arrays"][name]["sha256"]
            lengths = (arrays["query_positions"] + 1).tolist()
            assert lengths == list(LENGTHS)
            for j, (n, full, eager, primary, secondary) in enumerate(zip(
                    lengths, f["calls"], e["calls"], p["calls"], s["calls"], strict=True)):
                assert all(x["rows"] == n for x in (full, eager, primary, secondary))
                keys = arrays["key_words"][:n]
                orig = keys.tobytes()
                assert keys.dtype == np.dtype("<u2") and keys.shape == (n, 128)
                expected = reported_calls[panel, layer, n]
                info = expected["codec"]
                original_hash = sha(orig)
                assert info["source_sha256"] == original_hash and info["raw_K_B"] == len(orig)
                assert info["publication_original_K_read_B"] == len(orig)
                alternatives = []
                winning_frame = None
                for code, (name, candidate) in enumerate(zip(CODECS, info["candidates"], strict=True), 1):
                    frame = layouts.publish(orig, code)
                    raw, payload = layouts.open_frame(frame)
                    assert raw == orig
                    details = {"id": code, "codec": name, "decoded_sha256": sha(raw),
                               "payload_B": payload, "frame_B": len(frame), "frame_sha256": sha(frame)}
                    assert details == candidate, (panel, layer, n, code)
                    alternatives.append(details)
                    if winning_frame is None or len(frame) < len(winning_frame):
                        winning_frame = frame
                old = full["actual_whole_native_K_codec"]
                assert old["wire_sha256"] == original_hash
                assert old["deflate_payload_B"] == alternatives[0]["payload_B"]
                assert old["raw_aligned_B"] == len(orig)
                assert old["compressed_with_header_aligned_B"] == alternatives[0]["frame_B"]
                assert old["smaller_sequential_B"] == min(len(orig), alternatives[0]["frame_B"])
                chosen = min(alternatives, key=lambda a: (a["frame_B"], a["id"]))
                packed = chosen["frame_B"]
                assert info["selected_codec"] == chosen["codec"]
                assert info["publication_selected_frame_write_B"] == info["selected_frame_B"] == packed
                with backing_path.open("wb") as backing:
                    assert backing.write(winning_frame) == packed and backing.tell() == packed
                with backing_path.open("rb") as backing:
                    reread = backing.read()
                assert sha(reread) == chosen["frame_sha256"]
                assert layouts.open_frame(reread)[0] == orig
                scratch = 8 * len(orig) if chosen["id"] in (3, 5, 7) else 0
                assert scratch == info["query_byte_per_bit_array_B_if_bit_planes"]
                comparison = cost_comparison(keys, arrays["query_words"][j], full, eager, primary,
                                             secondary, packed, expected["comparisons"])
                out.append({"panel": panel, "layer": layer, "rows": n, "source_sha256": original_hash,
                            "raw_K_B": len(orig), "positive_zero_words": int((keys == 0).sum()),
                            "negative_zero_words": int((keys == 32768).sum()),
                            "frame_B": packed, "selected_id": chosen["id"],
                            "saving_vs_prior_K_frame_B": old["smaller_sequential_B"] - packed,
                            "verified_candidates": alternatives, "comparisons": comparison})
    return out


def summarize(calls, reported, paths):
    checks = {}
    workloads = []
    for panel, (_, ledger_dir, _) in paths.items():
        panel_calls = [c for c in calls if c["panel"] == panel]
        for kind in KINDS:
            for name in POLICIES:
                ref_key = f"{panel}/{name}/{kind}"
                rows = [(c, c["comparisons"][kind]["methods"][name]) for c in panel_calls]
                metrics = {key: sum(m[key] for _, m in rows)
                           for key in ("strict_old", "strict_new_full", "strict_all")}
                assert reported["strict_wins_out_of_12_per_panel"][ref_key] == {
                    "wins_new_full_key": metrics["strict_new_full"],
                    "wins_all_old_controls_and_new_full_key": metrics["strict_all"]}
                checks[ref_key] = {
                    **metrics, "calls": len(rows),
                    "strict_all_by_layer": {layer: sum(m["strict_all"] for c, m in rows
                                                        if c["layer"] == layer) for layer in LAYERS},
                    "winning_layer_rows": [[c["layer"], c["rows"]] for c, m in rows if m["strict_all"]],
                    "old_wins_lost": [[c["layer"], c["rows"]] for c, m in rows
                                      if m["strict_old"] and not m["strict_all"]]}
            for layer in LAYERS:
                rows = [c for c in panel_calls if c["layer"] == layer]
                assert [c["rows"] for c in rows] == list(LENGTHS)
                w = read(ledger_dir / f"writer-{layer:02}.json")
                costs = w["query_and_publication"][kind]
                original_reads = sum(c["raw_K_B"] for c in rows)
                frame_writes = sum(c["frame_B"] for c in rows)
                each_cold = [c["comparisons"][kind] for c in rows]
                cold_packed = sum(comp["new_full_B"] for comp in each_cold)
                cold_raw = sum(comp["other_controls_B"]["raw_allK_select_V_B"] for comp in each_cold)
                norm_writer = w["optional_value_norm_source_plus_publish_B"] if kind == "RMS_value" else 0
                raw_total = cold_raw + norm_writer
                packed_total = cold_packed + original_reads + frame_writes + norm_writer
                assert packed_total - raw_total == 2 * frame_writes
                schedule = "two_requested_pool_prefixes"
                raw_w = costs["raw_allK_selectV"]
                assert raw_w["four_cold_queries_B"] == cold_raw
                assert raw_w["schedules"][schedule]["index_build_reads_writes_B"] == norm_writer
                assert raw_w["schedules"][schedule]["four_queries_plus_index_build_B"] == raw_total
                method_totals = {}
                for method, key in POLICIES.items():
                    archived = costs[key]
                    cold_method = [comp["methods"][method]["cold_B"] for comp in each_cold]
                    assert cold_method == archived["call_B"]
                    method_pub = archived["schedules"][schedule]["index_build_reads_writes_B"]
                    total = sum(cold_method) + method_pub
                    assert total == archived["schedules"][schedule]["four_queries_plus_index_build_B"]
                    method_totals[method] = {"four_query_and_publication_B": total,
                                             "wins_raw": total < raw_total,
                                             "wins_new_packed": total < packed_total}
                workloads.append({"panel": panel, "layer": layer, "criterion": kind,
                                  "published_current_length_frames": 4, "original_K_read_B": original_reads,
                                  "selected_frame_write_B": frame_writes,
                                  "optional_norm_construction_B": norm_writer,
                                  "raw_four_calls_B": cold_raw, "packed_four_calls_B": cold_packed,
                                  "raw_four_calls_with_publication_B": raw_total,
                                  "packed_four_calls_with_publication_B": packed_total,
                                  "methods_two_requested_pool_prefixes": method_totals})
    return checks, workloads


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "receipt.json")
    args = parser.parse_args()
    sys.dont_write_bytecode = True
    listed = check_manifest(HERE / "inputs.sha256", REPO)
    older = check_manifest(SEARCH / "aggregate-mass/SHA256SUMS", SEARCH / "aggregate-mass")
    newer = check_manifest(SEARCH / "aggregate-native/RESULTS-SHA256SUMS", REPO)
    registered = read(SUBJECT / "codec-registration.json")
    assert all(sha((SUBJECT / name).read_bytes()) == digest for name, digest in registered["files"].items())
    assert registered["codec_count"] == 7 and registered["calls_per_panel"] == 12
    subject_receipt = read(SUBJECT / "full-key-codecs.json")
    assert subject_receipt["source_sha256"] == registered["files"]["full_key_codecs.py"]
    assert subject_receipt["codec_plan_sha256"] == registered["files"]["codec-plan.md"]
    assert zlib.ZLIB_RUNTIME_VERSION == subject_receipt["zlib_runtime_version"]
    development_excerpt = read(SUBJECT / "alice-only-codecs.json")
    assert development_excerpt["source_receipt_sha256"] == sha((SUBJECT / "full-key-codecs.json").read_bytes())
    assert development_excerpt["calls"] == [c for c in subject_receipt["calls"] if c["panel"] == "alice"]
    assert development_excerpt["strict_wins_out_of_12"] == {
        k: v for k, v in subject_receipt["strict_wins_out_of_12_per_panel"].items() if k.startswith("alice/")}
    reader = read(SEARCH / "aggregate-native/reader-registration.json")
    start = read(SEARCH / "aggregate-native/execution-start.json")
    end = read(SEARCH / "aggregate-native/execution-complete.json")
    assert reader["registered_at_utc"] < start["started_at_utc"] < end["completed_at_utc"] < registered["registered_at_utc"]
    for policy, field in (("primary", "primary_policy_sha256"), ("sensitivity", "sensitivity_policy_sha256")):
        path = SEARCH / "aggregate-mass" / f"{policy}-policy.sha256"
        assert sha(path.read_bytes()) == reader[field] == start[field]
    paths = {"alice": (SEARCH / "native-screen/capture", SEARCH / "aggregate-mass", SEARCH / "local-envelope"),
             "cpython": (SEARCH / "aggregate-native/capture", SEARCH / "aggregate-native/results",
                         SEARCH / "aggregate-native/results/baselines")}
    with tempfile.TemporaryDirectory() as build:
        layouts = Layouts(build)
        synthetic = fixtures(layouts, subject_receipt)
        calls = native(layouts, subject_receipt, paths, Path(build) / "selected.kz")
    counts, workloads = summarize(calls, subject_receipt, paths)
    selection = {p: dict(Counter(CODECS[c["selected_id"] - 1] for c in calls if c["panel"] == p))
                 for p in paths}
    out = {"replay_inputs": len(listed), "verified_alice_manifest_entries": len(older),
           "verified_cpython_result_manifest_entries": len(newer),
           "development_excerpt_sha256": sha((SUBJECT / "alice-only-codecs.json").read_bytes()),
           "zlib_runtime": zlib.ZLIB_RUNTIME_VERSION, "checked_native_calls": len(calls),
           "selected_frames_written_read_and_decoded": len(calls),
           "checked_native_frames": sum(len(c["verified_candidates"]) for c in calls),
           "checked_group_policy_comparisons": sum(len(comp["methods"]) for c in calls
                                                   for comp in c["comparisons"].values()),
           "native_selected_layouts": selection, "fixtures": synthetic,
           "strict_results": counts, "four_call_workloads": workloads, "calls": calls}
    args.output.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
