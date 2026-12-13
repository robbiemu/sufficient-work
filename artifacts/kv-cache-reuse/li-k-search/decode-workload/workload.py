"""Replay the unchanged issuing primitives on the registered consecutive calls."""
import argparse
from pathlib import Path
import sys
from types import FunctionType
import traceback

import numpy as np

from archives import BlockArchive, choose, layouts, native_prefix
from protocol import (ARMS, HERE, KINDS, LEAF, LINE, POSITIONS, ROW, SEARCH,
                      digest, file_sha, load_json, save, validate)

sys.path.insert(0, str(SEARCH / "small-scratch"))
import screen
from upstream import previous as p
import adaptive_closure as eager_operator
import all_keys
import writer_costs


def failure(exception):
    return {"status": "failure", "exception": type(exception).__name__, "detail": str(exception),
            "traceback": traceback.format_exception(exception)}


def full_issue(keys, values, query, norm_wire, pool, layer, source_hash, kind):
    """Only the input loader, published-norm access, requested kind and receipt tap differ."""
    n = len(keys)
    inputs = {"key_words": keys, "value_words": values, "query_words": query[None],
              "query_positions": np.array([n - 1], dtype="<u4")}
    stores = []
    norm_reads = []
    def load_one(root, requested_layer):
        assert root is None and requested_layer == layer
        return inputs, source_hash
    def read_norms(rows):
        if len(rows) == pool:
            assert np.shares_memory(rows, values)
            assert rows.ctypes.data == values.ctypes.data and len(norm_wire) == pool*2
            norm_reads.append(len(norm_wire))
            return norm_wire
        assert len(rows) == n-pool
        return p.low_grid_words(rows)
    class ObservedValues(all_keys.Values):
        def __init__(self, source):
            super().__init__(source)
            stores.append(self)
    namespace = dict(all_keys.run.__globals__, load=load_one, KINDS=(kind,),
                     low_grid_words=read_norms, Values=ObservedValues)
    frozen = FunctionType(all_keys.run.__code__, namespace)
    records = frozen(None, layer)["calls"]
    assert len(records) == len(stores) == 1 and records[0]["pool"] == pool
    assert norm_reads == ([len(norm_wire)] if kind == "RMS_value" else [])
    receipt = records[0]["criteria"][kind]
    ids = np.flatnonzero(stores[0].seen)
    assert receipt["original_V_B"] == len(ids)*ROW
    receipt["bought_V_ID_union_sha256"] = p.digest_ids(ids)
    return receipt, records[0]["actual_whole_native_K_codec"]


def eager_issue(packets, layout, norms, keys, values, query, kind):
    backed, index_B, index_sha, fmt = p.global_eager(packets, layout)
    pool = len(backed.blocks)*LEAF
    qgrid, tailgrid = p.native_grid(query), p.native_grid(keys[pool:])
    q = p.integers(query, qgrid)
    issued, info, grid, maximum = eager_operator.execute(
        kind, True, backed, layout, LINE+8704*len(backed.blocks), keys, values, q,
        tailgrid, qgrid, norms)
    assert info["best_global_eager_index_and_KV_B"] == (
        index_B+info["original_K_B"]+info["original_V_B"]+info["value_norm_metadata_B"])
    # The paid decisions are complete. Validate them on original words and directed tickets.
    raw = p.integers(keys, grid)
    assert int(np.abs(raw).max())*int(np.abs(q).sum(axis=1).max()) < 1<<63
    dots = raw @ q.T
    assert np.array_equal(dots.max(axis=0), maximum)
    lo, hi = p.ticket_bounds(p.Tickets(grid+qgrid), dots, maximum)
    audits = p.dense_audits(values, lo, hi)
    for h, (ids, words, detail) in enumerate(issued):
        omitted = np.ones(len(keys), dtype=bool)
        omitted[ids] = False
        assert np.array_equal(p.issue(values, ids, lo[:, h]), words)
        omitted_upper = sum(map(int, hi[omitted, h]))
        assert omitted_upper <= detail["sound_unopened_mass_upper_ticks"]
        assert sum(map(int, lo[ids, h])) == detail["retained_weight_floor_ticks"]
        detail["dense_actual_omitted_upper_ticks"] = omitted_upper
        detail["dense_original_RMS_error_upper_times_1e8"] = p.audit_result(audits[h], words, kind)
    info.update({"actual_global_index_B": index_B, "actual_global_index_sha256": index_sha,
                 "actual_global_index_form": fmt})
    return info


def compact_calls(packets, layout, summary, keys, values, query, norm_wire, layer, kernel):
    answers = []
    geometry = None
    ordered = []
    for kind in KINDS:
        for arm in ARMS:
            try:
                info, result, geom = screen.cold(arm, kind, packets, layout, summary, keys,
                    values, query, norm_wire, layer, len(keys), kernel, False)
                assert geometry is None or geom == geometry
                geometry = geom
                answers.append((info, result))
                info["status"] = "issued"
                ordered.append(info)
            except Exception as exc:
                ordered.append(dict(failure(exc), arm=arm, criterion=kind))
    if answers:
        try:
            screen.observe(keys, values, query, geometry, answers, norm_wire, len(packets.blocks)*LEAF)
        except Exception:
            # Attribute any failed dense audit to its individual issued decision.
            for pair in answers:
                try:
                    screen.observe(keys, values, query, geometry, [pair], norm_wire, len(packets.blocks)*LEAF)
                except Exception as exc:
                    pair[0].update(failure(exc))
    return ordered


def check_old(calls, layer):
    base = SEARCH / "aggregate-native" / "results"
    full = load_json(base / "baselines" / f"allkeys-{layer:02}.json")["result"]["calls"]
    eager = load_json(base / "baselines" / f"adaptive-{layer:02}.json")["result"]["calls"]
    su = load_json(base / f"incremental-{layer:02}.json")["calls"]
    out = []
    for j in range(4):
        call = calls[j]
        results = []
        for kind in KINDS:
            cap = next(r for r in call["compact"] if (r["arm"], r["criterion"]) == ("cap", kind))
            other = next(m for m in su[j]["modes"] if not m["mark_stage"])["results"]["cap"][kind]
            comp_full = call["controls"][kind]["full_key_issuer"]
            comp_eager = call["controls"][kind]["eager"]
            prior_full = full[j]["criteria"][kind]
            prior_eager = eager[j]["criteria"][kind]["eager"]
            checks = {"raw_full_frozen_ledger_and_all_head_decisions": all(
                          comp_full.get(k) == v for k, v in prior_full.items()),
                      "eager_frozen_paid_key_and_value_sets_output_orders_and_hashes": all(
                          comp_eager.get(k) == prior_eager[k] for k in
                          ("source_key_ID_sha256", "source_value_ID_sha256", "best_global_eager_index_and_KV_B"))
                          and all(all(x.get(k) == y[k] for k in ("retained_order_sha256", "FP32_sha256"))
                                  for x, y in zip(comp_eager.get("heads", []), prior_eager["heads"], strict=True))
                          if "heads" in comp_eager else False,
                      "matched_cap_frozen_ledger_sets_outputs_and_checkpoints": (
                          cap.get("cold_source_index_B") == other["cold_including_external_tape_B"]
                          and cap.get("bought_K_ID_sha256") == other["bought_K_ID_sha256"]
                          and cap.get("retained_ID_union_sha256") == other["bought_V_ID_sha256"]
                          and all(all(a[k] == b[k] for k in ("FP32_sha256", "retained_ID_order_sha256",
                                  "additional_K_probes")) for a, b in zip(cap["head_results"], other["heads"], strict=True)))}
            results.append({"criterion": kind, "checks": checks})
        out.append({"rows": call["rows"], "checks": results})
    return out


def run(args):
    source, source_hash = validate(args.capture, args.manifest_sha256, args.layer)
    layer = args.layer
    kernel = screen.Kernel()
    fine = p.Writer()
    staging = p.SealSource(source["key_words"])
    spectra, norms, fine_events = [], [], []
    archive = BlockArchive()
    calls = []
    for j, pos in enumerate(POSITIONS):
        n = pos + 1
        keys, values = source["key_words"][:n], source["value_words"][:n]
        query = source["query_words"][j]
        while fine.n < n:
            g = len(fine.blocks)
            fine.append(staging)
            if len(fine.blocks) > g:
                rows = slice(g*LEAF, (g+1)*LEAF)
                spectrum = p.block_summary(staging.buffer, fine.blocks[-1], 16)
                norms.append(p.low_grid_words(values[rows]))
                spectra.append(spectrum)
                snap = writer_costs.archive(fine.header, fine.blocks)
                snap.update({"spectral_mean_sha256": digest(spectrum[0]),
                             "spectral_radius_sha256": digest(spectrum[1]),
                             "immutable_norm_packet_sha256": digest(norms[-1])})
                assert len(norms[-1]) == 2*LEAF
                fine_events.append(snap)
        blocks = len(fine.blocks)
        pool = blocks*LEAF
        assert pool == ((n-64)//LEAF)*LEAF and staging.read_B == pool*ROW
        while len(archive.events) < n//LEAF:
            beg = len(archive.events)*LEAF
            archive.append(keys[beg:beg+LEAF])
        # Two stored append prefix views reference the immutable bytes actually published at that seal.
        big_blocks = len(archive.events)
        packets = p.Packets(fine)
        layout = packets.layout()
        assert fine_events[-1]["global_snapshot_write_B"] == layout["best_global_full_index_B"]
        norm_wire = b"".join(norms)
        summary = p.wire(16, spectra)
        frame, whole = choose(keys)
        native = native_prefix(keys)
        call = {"rows": n, "position": pos, "frozen_pool": pool, "complete_K_blocks": big_blocks,
                "common_query_B": query.nbytes, "common_FP32_result_B": 2*128*4,
                "spectral_wire_sha256": digest(summary.header + summary.means + summary.radii),
                "norm_wire_sha256": digest(norm_wire), "globally_packed_fine_B": layout["best_global_full_index_B"],
                "whole_prefix_seven": whole, "native_prefix": native, "controls": {}}
        call["compact"] = compact_calls(packets, layout, summary, keys, values, query, norm_wire, layer, kernel)
        for kind in KINDS:
            controls = {}
            try:
                controls["eager"] = eager_issue(packets, layout, norms, keys, values, query, kind)
            except Exception as exc:
                controls["eager"] = failure(exc)
            try:
                greedy, first = archive.read(big_blocks, keys[big_blocks*LEAF:])
                matched, second = archive.read(blocks, keys[pool:])
                assert np.array_equal(greedy, keys) and np.array_equal(matched, greedy)
                assert layouts.restore(frame) == greedy.tobytes()
                assert native["decoded_sha256"] == first["decoded_K_sha256"] == second["decoded_K_sha256"]
                full, old_codec = full_issue(greedy, values, query, norm_wire, pool, layer, source_hash, kind)
                assert old_codec["deflate_payload_B"] == native["compressed_payload_B"]
                assert old_codec["smaller_sequential_B"] == native["selected_B"]
                controls.update({"full_key_issuer": full, "append_complete_blocks": first,
                                 "append_frozen_pool": second, "all_decoded_K_words_verified_identical": True})
            except Exception as exc:
                controls["full_key_issuer"] = failure(exc)
            call["controls"][kind] = controls
        calls.append(call)
        failures = sum(r["status"] != "issued" for r in call["compact"])
        failures += sum(z.get("status") == "failure" for c in call["controls"].values() for z in
                        (c["full_key_issuer"], c["eager"]))
        print(f"layer {layer}, rows {n}, six arm/criterion decisions, failures {failures}", flush=True)
        if args.checkpoint_dir:
            save(args.checkpoint_dir / f"layer-{layer:02}-{n:05}.json", call)
    writer = {"layer": layer, "capture_layer_sha256": source_hash,
              "fine_snapshot_events": fine_events, "append_block_events": archive.events,
              "fine_seal_count": len(fine_events), "full_K_complete_block_count": len(archive.events),
              "initial_block_archive_descriptor_write_B": LINE,
              "complete_fine_original_K_refetch_B": staging.read_B}
    save(args.output_dir / f"writer-{layer:02}.json", writer)
    save(args.output_dir / f"receipt-{layer:02}.json", {
        "layer": layer, "manifest_sha256": args.manifest_sha256, "capture_layer_sha256": source_hash,
        "policy_sha256": file_sha(HERE / "policy.sha256"), "calls": calls,
        "checks_against_preexisting_four_call_controls": check_old(calls, layer),
        "writer_sha256": file_sha(args.output_dir / f"writer-{layer:02}.json")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", required=True, type=Path)
    parser.add_argument("--manifest-sha256", required=True)
    parser.add_argument("--layer", required=True, type=int, choices=(0, 13, 27))
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--checkpoint-dir", type=Path, help="optional recoverable intermediate per-call outputs")
    run(parser.parse_args())
