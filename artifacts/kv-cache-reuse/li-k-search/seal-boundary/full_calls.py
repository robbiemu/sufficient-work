"""Run the three full-K controls on their own paid sources and unchanged two-head issuer."""
import argparse
from contextlib import ExitStack
from pathlib import Path
import os
import shutil
import struct
import tempfile
from types import FunctionType

import numpy as np

from fixture_io import failure, ingress, original, sources
from operators import archive4, backing, full, old8, p, ports_check, wire
from schedule import (BLOCK, KINDS, LAYERS, NEW, POSITIONS, RAW, ROW, WHOLE, digest, file_sha, save,
                      timeline, validate)

FULL = (BLOCK, WHOLE, RAW)


def candidates(layout, raw):
    frame, report = backing.candidates(layout, raw)
    assert len(report["candidates"]) == 7
    report["historical_byte_per_bit_array_reference_B"] = report.pop("one_byte_per_bit_array_capacity_for_bit_transforms_B")
    report["packed_C_layout_destination_B"] = len(raw)
    report["all_seven_aligned_candidate_frames_held_B"] = sum(x["frame_B"] for x in report["candidates"])
    return frame, report


class FullAppend:
    def __init__(self, path):
        self.home = path
        self.root, self.ends, self.body = path/"root", path/"ends", path/"full_frames"
        self.initial = self.root.write_bytes(backing.descriptor([]))
        self.ends.touch()
        self.body.touch()

    def append(self, raw, index, enc):
        count = index+1
        with self.root.open("r+b", buffering=0) as desc, self.ends.open("r+b", buffering=0) as offsets:
            header = wire.exact_read(desc, 0, 128)
            assert header[:8] == b"ABK1\x01\x08\x80\x00" and not any(header[32:])
            old_count, start, dir_size = struct.unpack_from("<QQQ", header, 8)
            assert old_count == index and dir_size == ((index+15)//16)*128
            frame, rec = candidates(enc, raw)
            with self.body.open("ab", buffering=0) as frames:
                assert frames.tell() == start
                length = wire.exact_write(frames, start, frame)
            end = start+length
            page, slot = divmod(index, 16)
            previous = wire.exact_read(offsets, page*128, 128) if slot else b""
            line = bytearray(previous or bytes(128))
            assert not any(line[slot*8:])
            if slot:
                assert int.from_bytes(line[(slot-1)*8:slot*8], "little") == start
            line[slot*8:(slot+1)*8] = end.to_bytes(8, "little")
            page_written = wire.exact_write(offsets, page*128, line)
            descriptor = header[:8] + struct.pack("<QQQ", count, end, (page+1)*128) + bytes(96)
            root_written = wire.exact_write(desc, 0, descriptor)
        rec.update({"seal": count, "eligible_at_rows": count*128, "start_B": start, "end_B": end,
                    "descriptor_sha256": digest(descriptor), "directory_sha256": file_sha(self.ends),
                    "writer": {"original_K_refetch_B": len(raw), "frame_write_B": length,
                               "descriptor_prior_read_B": len(header), "descriptor_write_B": root_written,
                               "directory_prior_line_read_B": len(previous), "directory_line_write_B": page_written}})
        return rec

    def snapshot(self, count, dest):
        for source, prefix in ((self.root,"full_root"), (self.ends,"full_ends")):
            path = self.home/f"{prefix}-{count}"
            shutil.copyfile(source, path)
            shutil.copyfile(source, dest/f"{prefix}-{count}.bin")


def norm_append(root, home, j):
    source = original(root, "V", j)
    data = np.frombuffer(source, dtype="<u2").reshape(128,128)
    packet = full.scalar_norms(data)[0].tobytes()
    with (home/"norms.bin").open("ab", buffering=0) as dest:
        assert dest.tell() == j*256
        written = dest.write(packet)
    assert written == len(packet) == 256
    return {"seal": j+1, "eligible_at_rows": (j+1)*128+64, "norm_sha256": digest(packet),
            "original_V_sha256": digest(source),
            "writer": {"original_V_read_for_sealed_norms_B": len(source), "immutable_norm_writes_B": written}}


def issue(home, enc, query, n, kind, method, trace):
    raw, k_bill = full.get_keys(home, n, method, enc, None)
    assert len(raw) == n*ROW
    order_calls, words, ports, measured = [], [], [], {"materialized_decoded_K_B": len(raw)}
    true_max = []
    class ObservedRows(full.Rows):
        def __init__(self, *args):
            super().__init__(*args)
            ports.append(self)
    def ids_digest(ids):
        order_calls.append(np.array(ids, dtype="<u4"))
        return full.ids_digest(ids)
    def issued(values, ticks):
        issued_words = full.issued(values, ticks)
        words.append(issued_words)
        return issued_words
    def decode(array, grid):
        answer = full.decode(array, grid)
        measured["int64_decoded_K_B" if len(array) == n else "int64_decoded_Q_B"] = answer.nbytes
        return answer
    def dot(a, b):
        answer = full.cheap_dot(a, b)
        measured["native_two_head_dot_table_B"] = answer.nbytes
        return answer
    def caps(oracle, maximum, scores):
        true_max.extend(map(int,maximum))
        lo, hi = full.caps(oracle, maximum, scores)
        measured["two_head_lower_upper_ticks_B"] = lo.nbytes + hi.nbytes
        return lo, hi
    # Identical bytecode and frozen arithmetic. Hooks retain post-call evidence of the
    # actual return values and port/I/O sizes. No hook changes an input or decision.
    namespace = dict(full.issue_full.__globals__, Rows=ObservedRows, issued=issued, ids_digest=ids_digest,
                     decode=decode, cheap_dot=dot, caps=caps)
    kernel = FunctionType(full.issue_full.__code__, namespace)
    extra, bought, heads = kernel(home, raw, query, kind)
    assert len(ports) == 1 and len(order_calls) == 3 and len(words) == 2
    vp = ports[0]
    assert bought == full.ids_digest(sorted(vp.cache)) == full.ids_digest(order_calls[-1])
    assert extra["selected_original_V_B"] == vp.read_B == ROW*len(vp.cache)
    assert extra["norm_B"] == (256*((n-64)//128) if kind == KINDS[1] else 0)
    names = ("V_first_paid_order", "head0_retained_order", "head1_retained_order")
    trace_ref = old8.addresses(trace, names, (list(vp.cache), *order_calls[:2]))
    for h, ids, data in zip(heads, order_calls[:2], words, strict=True):
        assert h["order"] == full.ids_digest(ids) and h["FP32_sha256"] == digest(data.tobytes())
        h["FP32_words_little_endian_hex"] = data.tobytes().hex()
        assert ports_check.check_gate(kind,h["retained_floor"],h["unopened_upper"],h["rounding_allowance"],
                    h["retained_norm"],h["retained_norm2"],h["rounding_norm"],h["unopened_norm_upper"])
    charges = {**k_bill, **extra}
    record = {"method": method, "criterion": kind, "status": "issued", "sources": charges, "cold_B": sum(charges.values()),
              "decoded_full_K_sha256": digest(raw), "decoded_full_K_rows": n, "true_maximum": true_max,
              "bought_V_ID_union_sha256": bought, "source_V_cache_payload_B": vp.read_B, "max_V_gather_B": vp.gather_peak,
              "diagnostic_address_streams": trace_ref, "named_materializations_B": measured, "heads": heads}
    return record, order_calls[:2], words


def observer_for(query, keys, values, norm_wire, g):
    grid, qg = p.native_grid(keys), p.native_grid(query)
    key, q = p.integers(keys,grid), p.integers(query,qg)
    assert int(np.abs(key).max())*int(np.abs(q).sum(axis=1).max()) < (1<<63)
    dot = key @ q.T
    maximum = dot.max(axis=0)
    lo, hi = p.ticket_bounds(p.Tickets(grid+qg), dot, maximum)
    audits = p.dense_audits(values,lo,hi)
    norms, unit = p.compact_norms(norm_wire, values[128*g:])
    return maximum.tolist(), lo, hi, audits, norms, unit, digest(keys.tobytes())


def check(rec, orders, actual, values, dense):
    maximum, lo, hi, audits, norms, unit, expected_k = dense
    assert rec["decoded_full_K_sha256"] == expected_k and rec["true_maximum"] == maximum
    for h, (head, ids, issued) in enumerate(zip(rec["heads"], orders, actual, strict=True)):
        unseen = np.ones(len(values), dtype=bool)
        unseen[ids] = False
        u, a = sum(map(int, hi[unseen,h])), sum(map(int, lo[ids,h]))
        assert u == head["unopened_upper"] and a == head["retained_floor"]
        assert np.array_equal(issued, p.issue(values, ids, lo[:,h]))
        if rec["criterion"] == KINDS[1]:
            weighted = sum(int(w)*int(z) for w,z in zip(hi[unseen,h],norms[unseen],strict=True))*unit
            assert weighted == head["unopened_norm_upper"]
        head["dense_omitted_upper_ticks"] = u
        head["dense_original_RMS_error_upper_times_1e8"] = p.audit_result(audits[h],issued,rec["criterion"])
    rec["postdecision_gate_and_word_checks"] = True


def run(capture, manifest_sha, layer, out):
    native = validate(capture, manifest_sha, layer)
    dest = out / f"layer-{layer:02}" / "full"
    dest.mkdir(parents=True, exist_ok=True)
    calls, blocks, wholescans, snaps = [], [], [], {}
    norms = {mode: [] for mode in FULL}
    with tempfile.TemporaryDirectory(prefix="seal-boundary-full-") as tmp:
        root = Path(tmp)
        homes = {m: root/m for m in FULL}
        sources(root, [(home, "query_") for home in homes.values()])
        for home in homes.values():
            (home/"norms.bin").touch()
        append = FullAppend(homes[BLOCK])
        enc = backing.prior.Layouts(root)
        prior = 0
        with (dest/"addresses.zstreams").open("wb") as trace:
            for n in timeline(True):
                ingress(root, native, prior, n)
                prior = n
                if n % 128 == 0:
                    index = n//128-1
                    assert len(blocks) == index
                    raw = original(root, "K", index)
                    event = append.append(raw, index, enc)
                    blocks.append(event)
                    if index+1 in (127,128,129):
                        append.snapshot(index+1, dest)
                if n >= 192 and (n-64)%128 == 0:
                    j = (n-64)//128-1
                    for mode, home in homes.items():
                        assert len(norms[mode]) == j
                        norms[mode].append(norm_append(root,home,j))
                    assert all(norms[m][-1] == norms[BLOCK][-1] for m in FULL)
                pos = n-1
                if pos not in NEW:
                    continue
                g = (n-64)//128
                assert len(blocks) == n//128 and all(len(norms[m]) == g for m in FULL)
                if g not in snaps:
                    for home in homes.values():
                        os.link(home/"norms.bin",home/f"full_norm-{g*128}")
                    snaps[g] = file_sha(homes[BLOCK]/"norms.bin")
                with (homes[WHOLE]/"query_K").open("rb", buffering=0) as src:
                    raw = wire.exact_read(src, 0, n*ROW)
                frame, seven = candidates(enc, raw)
                assert (homes[WHOLE]/"whole_seven").write_bytes(frame) == len(frame)
                shutil.copyfile(homes[WHOLE]/"whole_seven",dest/f"whole-{pos}.kz")
                seven.update({"position":pos, "writer":{"whole_prefix_original_K_reads_B":len(raw),
                            "whole_prefix_selected_frame_writes_B":len(frame)}})
                wholescans.append(seven)
                del raw, frame
                query = native["query_words"][POSITIONS.index(pos)].copy()
                records, complete = [], []
                for mode in FULL:
                    for kind in KINDS:
                        try:
                            row, orders, values = issue(homes[mode], enc, query, n, kind, mode, trace)
                            complete.append((row, orders, values))
                        except Exception as exc:
                            row = {"method":mode, "criterion":kind, **failure(exc)}
                        records.append(row)
                if complete:
                    try:
                        dense = observer_for(query, native["key_words"][:n], native["value_words"][:n],
                                             (homes[RAW]/"norms.bin").read_bytes(), g)
                    except Exception as exc:
                        for row, _, _ in complete:
                            row.update(failure(exc))
                    else:
                        for row, orders, before in complete:
                            try:
                                check(row, orders, before, native["value_words"][:n], dense)
                            except Exception as exc:
                                row.update(failure(exc))
                calls.append({"position":pos,"rows":n,"fine_blocks":g,"full_blocks":n//128,
                              "V_tail_rows":n-g*128,"append_K_tail_rows":n%128,"query_B":query.nbytes,
                              "FP32_output_B":1024,"decisions":records})
                print(f"full layer {layer}, position {pos}, failed {sum(r['status'] != 'issued' for r in records)}",flush=True)
        shutil.copyfile(append.body,dest/"append-frames.bin")
        shutil.copyfile(homes[BLOCK]/"norms.bin",dest/"norms.bin")
        assert all(file_sha(home/"norms.bin") == file_sha(dest/"norms.bin") for home in homes.values())
    save(dest/"writer.json", {"layer":layer,"initial_append_descriptor_B":append.initial,"append_blocks":blocks,
                             "whole_prefixes":wholescans,"norm_events":norms,"norm_prefix_hashes":snaps,
                             "capture_manifest_sha256":manifest_sha})
    save(dest/"receipt.json", {"layer":layer,"calls":calls,"capture_manifest_sha256":manifest_sha,
                               "writer_sha256":file_sha(dest/"writer.json")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capture",type=Path)
    ap.add_argument("manifest_sha256")
    ap.add_argument("layer",type=int,choices=LAYERS)
    ap.add_argument("output",type=Path)
    a = ap.parse_args()
    run(a.capture,a.manifest_sha256,a.layer,a.output)
