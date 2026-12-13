"""Construct actual native 8-bit frames and execute the two separately paid cold issuers."""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil
import tempfile
import traceback
import zlib

import numpy as np

from archive8 import DIM, I64, RAW, Writer, parse_root, read_view, restore_frame, seal8
from reader8 import cold8
from upstream8 import (END, HERE, KINDS, LAYERS, LEAF, LINE, MANIFEST, OLD, POSITIONS, ROW,
                       aligned, allocation, digest, file_sha, gate, load_json, p, read_at,
                       require, save, screen, validate)


def verify_inputs():
    registration = load_json(HERE/"registration.json")
    for label in ("policy", "dependencies"):
        path = HERE/(label+".sha256")
        require(file_sha(path) == registration[label+"_sha256"], "unregistered "+label)
        for entry in path.read_text().splitlines():
            wanted, name = entry.split("  ",1)
            require(file_sha(HERE/name) == wanted, "hash mismatch: "+name)
    return file_sha(HERE/"registration.json")


def audit_append(archive, events, block, previous_digest):
    """Post-publication observer only. Read the full current prefix and directory."""
    event = events[-1]
    root, directory, body = (path.read_bytes() for path in (archive.root,archive.ends,archive.body))
    count, grid, extent, dir_size = parse_root(root)
    assert (count,grid,extent,dir_size) == (len(events),event["prefix_grid"],len(body),len(directory))
    assert directory == aligned(b"".join(END.pack(e["end_B"]) for e in events))
    assert digest(memoryview(body)[:event["start_B"]]) == previous_digest
    frame = body[event["start_B"]:]
    assert digest(frame) == event["selected"]["frame_sha256"]
    assert restore_frame(frame, count-1)[:2] == (block, event["block_grid"])
    assert event["writer"]["directory_prior_line_read_B"] == (LINE if (count-1)%16 else 0)
    event.update({"frame_stream_sha256":digest(body),"descriptor_sha256":digest(root),
                  "directory_sha256":digest(directory)})
    return event["frame_stream_sha256"]


def addresses(stream, names, lists):
    entries = {}
    for name, ids in zip(names,lists,strict=True):
        payload = np.asarray(ids,dtype="<u4").tobytes()
        encoded = zlib.compress(payload,9)
        start = stream.tell()
        assert stream.write(encoded) == len(encoded)
        entries[name] = {"start_B":start,"payload_B":len(encoded),"count":len(ids),"u32le_sha256":digest(payload)}
    return entries


def support_audit(keys, query, geometry, upper):
    grid,qg,maximum = geometry
    k, q = p.integers(keys,grid), p.integers(query,qg)
    require(int(np.abs(k).max())*max(sum(abs(int(x)) for x in row) for row in q) < I64, "dense original dot range")
    exact = k @ q.T
    assert tuple(map(int,exact.max(axis=0))) == maximum
    pool = len(upper)
    assert np.all(upper >= exact[:pool])
    slack = upper.astype(object) - exact[:pool].astype(object)
    return {"checked_original_dots":int(upper.size), "upper_equals_exact":int(np.count_nonzero(slack == 0)),
            "minimum_slack_grid_units":int(slack.min()) if slack.size else None,
            "maximum_slack_grid_units":int(slack.max()) if slack.size else None,
            "exact_pool_dots_sha256":digest(exact[:pool].astype("<i8").tobytes()),
            "support_dots_sha256":digest(upper.astype("<i8").tobytes()), "found_maxima_equal_dense":True}


def error_record(exc):
    return {"status":"failure","exception":type(exc).__name__,"detail":str(exc),
            "traceback":traceback.format_exception(exc)}


def run(layer, output):
    registration_sha = verify_inputs()
    capture, source_sha = validate(OLD/"capture", MANIFEST, layer)
    archive_dir = output/f"layer-{layer:02}"
    archive_dir.mkdir(parents=True,exist_ok=True)
    calls, events, views, memory = [], [], {}, {}
    previous_hash = digest(b"")
    previous_n = 0
    with tempfile.TemporaryDirectory(prefix="full-uint8-caps-") as t:
        work = Path(t)
        archive = Writer(work/"archive")
        for name in ("K","V","norms.bin"):
            (work/name).write_bytes(b"")
        sums = sha256()
        with (archive_dir/"decision-addresses.zstreams").open("wb") as trace:
            for j, pos in enumerate(POSITIONS):
                n = pos+1
                count = (n-64)//LEAF
                # Materialize each newly arrived original row once. The two head
                # queries receive paid *file* ports, never the capture arrays.
                with (work/"K").open("ab") as ks, (work/"V").open("ab") as vs:
                    for file, source in ((ks,"key_words"),(vs,"value_words")):
                        written = file.write(capture[source][previous_n:n].tobytes())
                        assert written == ROW*(n-previous_n)
                previous_n = n
                with (work/"K").open("rb",buffering=0) as ks, (work/"V").open("rb",buffering=0) as vs, \
                     (work/"norms.bin").open("ab",buffering=0) as norms:
                    while len(events) < count:
                        i = len(events)
                        point = i+1 in (1,16,17,127)
                        with allocation(point,memory,f"seal_and_encode_{i+1}"):
                            original = read_at(ks,i*LEAF*ROW,LEAF*ROW)
                            words = np.frombuffer(original,dtype="<u2").reshape(LEAF,DIM)
                            block, grid = seal8(words)
                            event = archive.append(block,grid,len(original))
                        sums.update(block.canonical())
                        event["raw_original_K_block_sha256"] = digest(original)
                        vraw = read_at(vs,i*LEAF*ROW,LEAF*ROW)
                        vwords = np.frombuffer(vraw,dtype="<u2").reshape(LEAF,DIM)
                        packet = p.low_grid_words(vwords)
                        nw = norms.write(packet)
                        assert nw == len(packet) == LEAF*2
                        event["norm"] = {"original_V_read_for_sealed_norms_B":len(vraw),"immutable_norm_writes_B":nw}
                        event["immutable_norm_sha256"] = digest(packet)
                        events.append(event)
                        previous_hash = audit_append(archive,events,block,previous_hash)
                        del original, words, block, vraw, vwords, packet
                if count not in views:
                    with allocation(True,memory,"decode_pool_"+str(count)):
                        decoded, view = read_view(archive.root,archive.ends,archive.body,count)
                    assert len(decoded) == count and view["canonical_blocks_sha256"] == sums.hexdigest()
                    views[count] = view
                    del decoded
                    for path,label in ((archive.root,"root"),(archive.ends,"ends")):
                        shutil.copyfile(path,archive_dir/f"{label}-{count:03}.bin")
                query = capture["query_words"][j]
                records, completed = [], []
                for kind in KINDS:
                    try:
                        rec,info,orders,geom,bounds,purchases,alloc = cold8(kind,layer,n,query,archive,work,j == 2)
                        if alloc is not None:
                            memory["full_cold_"+kind] = {"traced_live_B":alloc[0],"traced_peak_B":alloc[1]}
                        assert rec["cold_archive"] == views[count]
                        names = ("K_first_paid_order","V_first_paid_order","head0_retained_order","head1_retained_order")
                        rec["diagnostic_address_streams"] = addresses(trace,names,purchases)
                        completed.append((rec,info,orders,geom,bounds))
                    except Exception as exc:
                        rec = {"method":"cap8","criterion":kind,**error_record(exc)}
                    records.append(rec)
                # Only the postdecision observer sees the complete K and V.
                keys,values = capture["key_words"][:n],capture["value_words"][:n]
                norm_wire = (work/"norms.bin").read_bytes()
                try:
                    if completed:
                        shared = completed[0]
                        assert all(s[3] == shared[3] and np.array_equal(s[4],shared[4]) for s in completed)
                        observed = support_audit(keys,query,shared[3],shared[4])
                        screen.observe(keys,values,query,shared[3],[(s[1],s[2]) for s in completed],norm_wire,count*LEAF)
                        for rec,_,orders,_,_ in completed:
                            rec["dense_support_check"] = observed
                            assert rec["opening"]["exact_support_dot_table_sha256"] == observed["support_dots_sha256"]
                            for h,(ids,words) in zip(rec["heads"],orders,strict=True):
                                assert gate(h,rec["criterion"])
                                assert h["FP32_sha256"] == digest(words.tobytes())
                                assert p.digest_ids(ids) == h["retained_ID_order_sha256"]
                                assert h["FP32_words_little_endian_hex"] == words.tobytes().hex()
                            rec["postdecision_gate_and_word_checks"] = True
                except Exception:
                    # Isolate even an observer failure to the individual request.
                    for rec,info,orders,geom,bounds in completed:
                        try:
                            rec["dense_support_check"] = support_audit(keys,query,geom,bounds)
                            screen.observe(keys,values,query,geom,[(info,orders)],norm_wire,count*LEAF)
                            for h,(ids,words) in zip(rec["heads"],orders,strict=True):
                                assert gate(h,rec["criterion"]) and digest(words.tobytes()) == h["FP32_sha256"]
                                assert p.digest_ids(ids) == h["retained_ID_order_sha256"]
                                assert h["FP32_words_little_endian_hex"] == words.tobytes().hex()
                            rec["postdecision_gate_and_word_checks"] = True
                        except Exception as exc:
                            rec.update(error_record(exc))
                calls.append({"position":pos,"rows":n,"eligible_blocks":count,"tail_rows":n-count*LEAF,
                              "query_B":query.nbytes,"FP32_output_B":2*DIM*4,"norm_wire_sha256":digest(norm_wire),
                              "decisions":records})
                failed = sum(r["status"] != "issued" for r in records)
                print(f"layer {layer:02}, position {pos}, two decisions, {failed} failures",flush=True)
        shutil.copyfile(archive.body,archive_dir/"frames.bin")
        shutil.copyfile(work/"norms.bin",archive_dir/"norms.bin")
        writer = {"layer":layer,"capture_layer_sha256":source_sha,"initial_descriptor_B":archive.initial_B,
                  "registered_policy_sha256":registration_sha,"events":events,"queried_views":views}
    save(output/f"writer-{layer:02}.json",writer)
    save(output/f"receipt-{layer:02}.json",{"layer":layer,"capture_layer_sha256":source_sha,"capture_manifest_sha256":MANIFEST,
         "registered_policy_sha256":registration_sha,"writer_sha256":file_sha(output/f"writer-{layer:02}.json"),
         "address_streams_sha256":file_sha(archive_dir/"decision-addresses.zstreams"),"calls":calls})
    save(output/f"allocations-{layer:02}.json",memory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layer",type=int,choices=LAYERS,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    run(args.layer,args.output)
