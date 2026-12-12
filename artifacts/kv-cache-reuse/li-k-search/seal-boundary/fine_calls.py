"""Chronological actual 4-bit quadratic and 8-bit cap writers, readers and postdecision audits."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
import shutil
import tempfile
from unittest.mock import patch

import numpy as np

from fixture_io import failure, ingress, original, sources
from operators import archive4, archive8, four, frozen, old8, p, reader8, screen
from schedule import (CAP, KINDS, LAYERS, NEW, POSITIONS, QUAD, ROW, digest, file_sha, save,
                      timeline, validate)


def words(payload):
    return np.frombuffer(payload, dtype="<u2").reshape(128, 128)


def append_fine(root, fine, side, arch8, home8, j, events, old_hash, memory):
    count = j+1
    for method in (QUAD, CAP):
        with four.allocation(count in (128, 129), memory, f"{method}_K_seal_encode_{count}"):
            data = original(root, "K", j)
            native = words(data)
            block, grid = frozen.seal(native) if method == QUAD else archive8.seal8(native)
            writer = fine if method == QUAD else arch8
            event = writer.append(block, grid, len(data))
        if method == QUAD:
            with four.allocation(count in (128, 129), memory, f"{method}_spectral_seal_{count}"):
                mean, radius = p.block_summary(native, block, 16)
            value = original(root, "V", j)
            event.update(side.append(j, words(value), mean, radius))
            event["spectral_writer"] = {"original_K_stage_shared_with_fine_B": len(data),
                                        "blocks": 1, "rows": 128, "dimensions": 128}
            audit = four.index_audit
        else:
            value = original(root, "V", j)
            packet = p.low_grid_words(words(value))
            with (home8 / "norms.bin").open("ab", buffering=0) as f:
                assert f.tell() == j*256
                written = f.write(packet)
                assert written == len(packet) == 256
            event["norm"] = {"original_V_read_for_sealed_norms_B": len(value), "immutable_norm_writes_B": written}
            event["immutable_norm_sha256"] = digest(packet)
            audit = old8.audit_append
        event["raw_original_K_block_sha256"] = digest(data)
        event["raw_original_V_block_sha256"] = digest(value)
        event["eligible_at_rows"] = count*128+64
        events[method].append(event)
        if method == QUAD:
            old_hash[method] = audit(writer, events[method], old_hash[method], block)
        else:
            old_hash[method] = audit(writer, events[method], block, old_hash[method])
    q, c = events[QUAD][-1], events[CAP][-1]
    assert q["raw_original_K_block_sha256"] == c["raw_original_K_block_sha256"]
    assert q["immutable_norm_packet_sha256"] == c["immutable_norm_sha256"]
    assert q["norm"] == c["norm"]


def snapshot(dest, count, archives, side, home8, memory):
    rec = {}
    for method, writer, decoder in archives:
        with four.allocation(True, memory, f"{method}_cold_index_{count}"):
            blocks, details = decoder(writer.root, writer.ends, writer.body, count)
        del blocks
        rec[method] = details
        for path, name in ((writer.root, "root"), (writer.ends, "ends")):
            shutil.copyfile(path, dest / f"{method}-{name}-{count}.bin")
    norm = side.norm.read_bytes()
    assert norm == (home8 / "norms.bin").read_bytes() and len(norm) == 256*count
    spectral = side.header.read_bytes() + side.mean.read_bytes() + side.radius.read_bytes()
    assert len(spectral) == 128+256*count+128*((count+63)//64)
    assert (dest / f"quadratic-spectrum-{count}.bin").write_bytes(spectral) == len(spectral)
    rec.update({"spectrum_sha256": digest(spectral), "norm_sha256": digest(norm), "norm_B": len(norm)})
    return rec


def quadratic(kind, layer, n, query, fine, side, home, kernel):
    ports = []
    class RecordedPort(four.PaidRows):
        def __init__(self, *args):
            super().__init__(*args)
            ports.append(self)
    with patch.object(four, "PaidRows", RecordedPort):
        rec, info, orders, geom = four.close_reader(QUAD, kind, layer, n, query, fine, side, home, kernel)
    keys, values = ports
    purchases = [list(keys.fetched), list(values.fetched), orders[0][0], orders[1][0]]
    rec.update({"opening": info["opening"], "heads": info["head_results"], "common_scratch": info["common_scratch"],
                "compact_private_scratch": info["compact_private_scratch"],
                "initial_unopened_bounds_by_head": info["initial_unopened_bounds_by_head"],
                "norm_common_divisor": info["norm_common_divisor"], "key_grid": geom[0], "query_grid": geom[1],
                "bought_K_ID_sha256": info["bought_K_ID_sha256"],
                "retained_ID_union_sha256": info["retained_ID_union_sha256"],
                "bought_original_K_rows": info["bought_original_K_rows"],
                "bought_original_V_rows": info["bought_original_V_rows"],
                "postdecision_original_K_words_in_ID_order_sha256": info["postdecision_original_K_words_in_ID_order_sha256"],
                "postdecision_original_V_words_in_ID_order_sha256": info["postdecision_original_V_words_in_ID_order_sha256"]})
    return rec, info, orders, geom, None, purchases


def verify_output(rec, orders):
    for h, (ids, issued) in zip(rec["heads"], orders, strict=True):
        assert frozen.gate(h, rec["criterion"])
        assert h["FP32_sha256"] == digest(issued.tobytes())
        assert h["FP32_words_little_endian_hex"] == issued.tobytes().hex()
        assert h["retained_ID_order_sha256"] == p.digest_ids(ids)
    rec["postdecision_gate_and_word_checks"] = True


def audit(calls, keys, values, query, norm, pool):
    if not calls:
        return
    if len(calls) > 1:
        try:
            geometry = calls[0][3]
            assert all(x[3] == geometry for x in calls)
            screen.observe(keys, values, query, geometry, [(x[1],x[2]) for x in calls], norm, pool)
            cap = [x for x in calls if x[4] is not None]
            support = old8.support_audit(keys, query, geometry, cap[0][4]) if cap else None
            for rec, _, orders, _, bound in calls:
                if bound is not None:
                    assert np.array_equal(bound, cap[0][4])
                    assert rec["opening"]["exact_support_dot_table_sha256"] == support["support_dots_sha256"]
                    rec["dense_support_check"] = support
                verify_output(rec, orders)
            return
        except Exception:
            for item in calls:
                audit([item], keys, values, query, norm, pool)
            return
    rec, info, orders, geom, bound = calls[0]
    try:
        screen.observe(keys, values, query, geom, [(info, orders)], norm, pool)
        if bound is not None:
            rec["dense_support_check"] = old8.support_audit(keys, query, geom, bound)
            assert rec["opening"]["exact_support_dot_table_sha256"] == rec["dense_support_check"]["support_dots_sha256"]
        verify_output(rec, orders)
    except Exception as exc:
        rec.update(failure(exc))


def run(capture, manifest_sha, layer, out):
    native = validate(capture, manifest_sha, layer)
    dest = out / f"layer-{layer:02}" / "fine"
    dest.mkdir(parents=True, exist_ok=True)
    events = {QUAD: [], CAP: []}
    hashes = {QUAD: digest(b""), CAP: digest(b"")}
    calls, memory, snapshots = [], {}, {}
    kernel = screen.Kernel()
    with tempfile.TemporaryDirectory(prefix="seal-boundary-fine-") as tmp:
        root = Path(tmp)
        home4, home8 = root/"four", root/"eight"
        sources(root, [(home4, ""), (home8, "")])
        fine, side = archive4.FineWriter(home4/"index"), four.SideStores(home4)
        arch8 = archive8.Writer(home8/"index")
        (home8/"norms.bin").touch()
        archives = ((QUAD, fine, archive4.read_view), (CAP, arch8, archive8.read_view))
        prior = 0
        with (dest/"addresses.zstreams").open("wb") as trace:
            for n in timeline(False):
                ingress(root, native, prior, n)
                prior = n
                if n >= 192 and (n-64) % 128 == 0:
                    j = (n-64)//128-1
                    assert len(events[CAP]) == len(events[QUAD]) == j
                    append_fine(root, fine, side, arch8, home8, j, events, hashes, memory)
                pos = n-1
                if pos not in NEW:
                    continue
                count = (n-64)//128
                assert len(events[CAP]) == len(events[QUAD]) == count
                if count not in snapshots:
                    snapshots[count] = snapshot(dest, count, archives, side, home8, memory)
                query = native["query_words"][POSITIONS.index(pos)].copy()
                records, done = [], []
                for method in (CAP, QUAD):
                    for kind in KINDS:
                        try:
                            if method == CAP:
                                rec, info, orders, geom, bound, purchases, _ = reader8.cold8(
                                    kind, layer, n, query, arch8, home8, False)
                            else:
                                rec, info, orders, geom, bound, purchases = quadratic(
                                    kind, layer, n, query, fine, side, home4, kernel)
                            assert rec["cold_archive"] == snapshots[count][method]
                            assert sum(rec["sources"].values()) == rec["cold_B"]
                            assert rec["sources"]["value_norm_metadata_B"] == (count*256 if kind == KINDS[1] else 0)
                            rec["diagnostic_address_streams"] = old8.addresses(trace, (
                                "K_first_paid_order", "V_first_paid_order", "head0_retained_order", "head1_retained_order"), purchases)
                            done.append((rec, info, orders, geom, bound))
                        except Exception as exc:
                            rec = {"method": method, "criterion": kind, **failure(exc)}
                        records.append(rec)
                audit(done, native["key_words"][:n], native["value_words"][:n], query, side.norm.read_bytes(), count*128)
                calls.append({"position": pos, "rows": n, "fine_blocks": count, "tail_rows": n-count*128,
                              "query_B": query.nbytes, "FP32_output_B": 1024, "decisions": records})
                print(f"fine layer {layer}, position {pos}, failed {sum(r['status'] != 'issued' for r in records)}", flush=True)
        for method, writer, _ in archives:
            shutil.copyfile(writer.body, dest / f"{method}-frames.bin")
        shutil.copyfile(side.norm, dest / "norms.bin")
        assert (dest/"norms.bin").read_bytes() == (home8/"norms.bin").read_bytes()
        init = {QUAD: {"initial_descriptor_B":fine.initial_B, "initial_spectral_descriptor_B":side.initial_B},
                CAP: {"initial_descriptor_B":arch8.initial_B}}
    save(dest/"writer.json", {"layer": layer, "initial": init, "events": events, "snapshots": snapshots,
                              "capture_manifest_sha256": manifest_sha})
    save(dest/"receipt.json", {"layer": layer, "capture_manifest_sha256": manifest_sha,
                              "writer_sha256":file_sha(dest/"writer.json"), "calls": calls})
    save(dest/"allocations.json", memory)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capture", type=Path)
    ap.add_argument("manifest_sha256")
    ap.add_argument("layer", type=int, choices=LAYERS)
    ap.add_argument("output", type=Path)
    a = ap.parse_args()
    run(a.capture, a.manifest_sha256, a.layer, a.output)
