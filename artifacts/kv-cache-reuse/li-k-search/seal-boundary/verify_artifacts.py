"""Check deposited streams, paid IDs, full-control equality and native ordered words after execution."""
import argparse
from collections import Counter
from pathlib import Path
import tempfile
import zlib

import numpy as np

from frame_bundle import unpack as unpack_frames
from operators import archive4, archive8, backing, frozen, full, p, ports_check
from schedule import (BLOCK, CAP, KINDS, LAYERS, NEW, POSITIONS, QUAD, RAW, WHOLE, digest, file_sha, load, save,
                      validate)


def addresses(blob, refs):
    decoded = {}
    for name,r in refs.items():
        start,end = r["start_B"],r["start_B"]+r["payload_B"]
        assert 0 <= start < end <= len(blob)
        stream = zlib.decompressobj()
        wire = stream.decompress(blob[start:end],r["count"]*4+1)
        assert stream.eof and not stream.unused_data and not stream.unconsumed_tail
        assert len(wire) == r["count"]*4 and digest(wire) == r["u32le_sha256"]
        decoded[name] = np.frombuffer(wire,"<u4")
    return decoded


def check_layer(capture,sha,base,layer):
    data = validate(capture,sha,layer)
    fine,full_dir = (base/f"layer-{layer:02}"/name for name in ("fine","full"))
    fw,kw = load(fine/"writer.json"),load(full_dir/"writer.json")
    fr,kr = load(fine/"receipt.json"),load(full_dir/"receipt.json")
    assert fr["writer_sha256"] == file_sha(fine/"writer.json")
    assert kr["writer_sha256"] == file_sha(full_dir/"writer.json")
    trace = {k:(home/"addresses.zstreams").read_bytes() for k,home in (("fine",fine),("full",full_dir))}
    events = Counter()
    first_rows = []
    for g in (127,128,129):
        for m,codec in ((CAP,archive8),(QUAD,archive4)):
            _,v = codec.read_view(fine/f"{m}-root-{g}.bin",fine/f"{m}-ends-{g}.bin",fine/f"{m}-frames.bin",g)
            assert v == fw["snapshots"][str(g)][m]
            events["historical_fine_views_strictly_decoded"] += 1
        norm = (fine/"norms.bin").read_bytes()[:g*256]
        assert digest(norm) == fw["snapshots"][str(g)]["norm_sha256"]
        assert digest((fine/f"quadratic-spectrum-{g}.bin").read_bytes()) == fw["snapshots"][str(g)]["spectrum_sha256"]
    with tempfile.TemporaryDirectory() as tmp:
        codec = backing.prior.Layouts(tmp)
        frames = (full_dir/"append-frames.bin").read_bytes()
        for g in (127,128,129):
            desc = (full_dir/f"full_root-{g}.bin").read_bytes()
            ends = (full_dir/f"full_ends-{g}.bin").read_bytes()
            extent = int.from_bytes(desc[16:24],"little")
            clear,report = backing.fetch(desc,ends,frames[:extent],b"",codec)
            assert clear == data["key_words"][:128*g].tobytes()
            assert report["blocks"] == g
            events["historical_full_append_views_strictly_decoded"] += 1
        if (full_dir/"whole-frames.bundle").exists():
            frame_source = unpack_frames(full_dir/"whole-frames.bundle",codec)
        else:
            frame_source = ((pos,(full_dir/f"whole-{pos}.kz").read_bytes(),False) for pos in NEW)
        for pos,fc,kc,whole,entry in zip(NEW,fr["calls"],kr["calls"],kw["whole_prefixes"],frame_source,strict=True):
            assert pos == fc["position"] == kc["position"] == whole["position"]
            n = pos+1
            g = (n-64)//128
            pool = 128*g
            key,val = data["key_words"][:n],data["value_words"][:n]
            query = data["query_words"][POSITIONS.index(pos)]
            frame_pos,frame,_ = entry
            assert frame_pos == pos
            restored,_ = codec.open_frame(frame)
            assert restored == key.tobytes() and digest(frame) == whole["winner"]["frame_sha256"]
            assert len(frame) == whole["winner"]["frame_B"] and digest(restored) == whole["original_words_sha256"]
            events["whole_frames_strictly_decoded"] += 1
            kg,qg = p.native_grid(key),p.native_grid(query)
            k,q = p.integers(key,kg),p.integers(query,qg)
            assert int(np.abs(k).max())*int(np.abs(q).sum(axis=1).max()) < 1<<63
            scores = k @ q.T
            maximum = scores.max(axis=0)
            lo,hi = p.ticket_bounds(p.Tickets(kg+qg),scores,maximum)
            dense = p.dense_audits(val,lo,hi)
            full_answers = {}
            for mode,call in (("fine",fc),("full",kc)):
                for r in call["decisions"]:
                    if r["status"] != "issued":
                        events["recorded_failed_decisions"] += 1
                        continue
                    m, kind = r["method"],r["criterion"]
                    addrs = addresses(trace[mode],r["diagnostic_address_streams"])
                    assert r["cold_B"] == sum(r["sources"].values())
                    events["issued_two_head_calls"] += 1
                    for ids in addrs.values():
                        assert len(set(map(int,ids))) == len(ids) and len(ids) and int(ids.max()) < n
                    vs = np.sort(addrs["V_first_paid_order"])
                    tail = np.arange(pool,n)
                    assert np.array_equal(addrs["V_first_paid_order"][:len(tail)],tail)
                    if mode == "fine":
                        ks = np.sort(addrs["K_first_paid_order"])
                        assert np.array_equal(addrs["K_first_paid_order"][:len(tail)],tail)
                        assert np.all(np.isin(vs,ks))
                        assert r["sources"]["original_K_B"] == 256*len(ks)
                        assert r["sources"]["original_V_B"] == 256*len(vs)
                        assert p.digest_ids(ks) == r["bought_K_ID_sha256"]
                        assert p.digest_ids(vs) == r["retained_ID_union_sha256"]
                        assert digest(key[ks].tobytes()) == r["postdecision_original_K_words_in_ID_order_sha256"]
                        assert digest(val[vs].tobytes()) == r["postdecision_original_V_words_in_ID_order_sha256"]
                        assert r["opening"]["actual_max_dot"] == maximum.tolist()
                    else:
                        assert r["sources"]["selected_original_V_B"] == 256*len(vs)
                        assert p.digest_ids(vs) == r["bought_V_ID_union_sha256"]
                        assert r["true_maximum"] == maximum.tolist()
                    kept = []
                    for h,head in enumerate(r["heads"]):
                        ids = addrs[f"head{h}_retained_order"]
                        assert set(tail).issubset(ids)
                        kept.extend(map(int,ids))
                        words = p.issue(val,ids,lo[:,h])
                        assert words.tobytes().hex() == head["FP32_words_little_endian_hex"]
                        assert digest(words.tobytes()) == head["FP32_sha256"]
                        assert p.digest_ids(ids) == head["retained_ID_order_sha256" if mode == "fine" else "order"]
                        omit = np.ones(n,bool)
                        omit[ids] = False
                        observed = sum(map(int,hi[omit,h]))
                        lower = sum(map(int,lo[ids,h]))
                        assert observed == head["dense_omitted_upper_ticks"]
                        assert lower == head["retained_lower_ticks" if mode == "fine" else "retained_floor"]
                        if mode == "fine":
                            assert frozen.gate(head,kind) and observed <= head["unopened_upper_ticks"]
                        else:
                            assert ports_check.check_gate(kind,lower,head["unopened_upper"],head["rounding_allowance"],
                                      head["retained_norm"],head["retained_norm2"],head["rounding_norm"],head["unopened_norm_upper"])
                            assert observed == head["unopened_upper"]
                        assert p.audit_result(dense[h],words,kind) == head["dense_original_RMS_error_upper_times_1e8"]
                        events["retained_orders_and_FP32_heads_rechecked"] += 1
                        events["FP32_words_recomputed"] += words.size
                    assert np.array_equal(vs,np.unique(kept))
                    if mode == "full":
                        signature = (r["bought_V_ID_union_sha256"],r["heads"],r["sources"]["selected_original_V_B"])
                        if kind in full_answers:
                            assert full_answers[kind] == signature
                        full_answers[kind] = signature
            if pos in (16446,16447,16574,16575):
                first_rows.append({"position":pos,"fine_blocks":g,"tail_rows":n-pool,"full_K_blocks":n//128,
                                   "full_K_raw_tail":n%128})
    return {"layer":layer,"checks":dict(events),"boundary_positions":first_rows,
            "capture_layer_sha256":file_sha(capture/f"layer-{layer:02}.npz")}


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("capture",type=Path)
    ap.add_argument("manifest_sha256")
    ap.add_argument("receipts",type=Path)
    ap.add_argument("layer",type=int,choices=LAYERS)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    save(a.output,check_layer(a.capture,a.manifest_sha256,a.receipts,a.layer))
