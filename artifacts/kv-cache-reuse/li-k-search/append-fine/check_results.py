"""Post-registration checks and descriptive summaries of the emitted files and tables."""
import argparse
import csv
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import struct
import zlib


def read(path):
    return json.loads(path.read_bytes())


def csvrows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def pad(data):
    return data+bytes(-len(data)%128)


def restore_payload(raw, layout):
    ep, body = raw[:512], raw[512:]
    if not layout:
        return raw
    # Two packed nibble bytes encode four consecutive coordinate slots in one row.
    # Assemble each plane byte directly, preserving the little-endian slot order.
    hi, lo = bytearray(4096),bytearray(4096)
    for i,(a,b) in enumerate(zip(body[::2],body[1::2],strict=True)):
        hi[i] = ((a>>2)&3) | ((a>>6)<<2) | (((b>>2)&3)<<4) | ((b>>6)<<6)
        lo[i] = (a&3) | (((a>>4)&3)<<2) | ((b&3)<<4) | (((b>>4)&3)<<6)
    return ep+hi+lo


def audit_files(directory, layer, writer):
    folder = directory/f"layer-{layer:02}"
    body = (folder/"frames.bin").read_bytes()
    seen = []
    for count in (31,127):
        root = (folder/f"root-{count:03}.bin").read_bytes()
        ends = (folder/f"ends-{count:03}.bin").read_bytes()
        h = struct.unpack_from("<4sBBHHhIQQ",root)
        assert h[:5]==(b"AFL1",1,8,128,128) and h[6]==count and h[8]==len(ends)
        assert h[7]<=len(body) and not any(root[32:]) and not any(ends[8*count:])
        if count==127:
            assert h[7]==len(body)
        legacy = sha256(pad(struct.pack("<4sIh",b"LP01",128*count,h[5])))
        start=0
        for i in range(count):
            end,=struct.unpack_from("<Q",ends,8*i)
            candidate=memoryview(body)[start:end]
            meta=struct.unpack_from("<4sBBBBHHIhHIII32s",candidate)
            assert meta[:2]==(b"AFF1",1) and meta[2] in (0,1) and meta[3] in (0,1)
            assert meta[4:8]==(0,128,128,i) and meta[9]==0
            size,rawsize,extent=meta[10:13]
            assert extent==len(candidate)==128+128*((size+127)//128) and rawsize==8704
            assert not any(candidate[64:128]) and not any(candidate[128+size:])
            payload=candidate[128:128+size]
            if meta[3]:
                decoder=zlib.decompressobj()
                raw=decoder.decompress(payload,8705)
                assert decoder.eof and not decoder.unused_data and not decoder.unconsumed_tail
            else:
                raw=bytes(payload)
            assert len(raw)==8704
            canonical=restore_payload(raw,meta[2])
            assert sha256(canonical).digest()==meta[-1]
            legacy.update(canonical)
            event=writer["events"][i]
            assert sha256(candidate).hexdigest()==event["selected"]["frame_sha256"]
            assert (start,end,meta[8])==(event["start_B"],event["end_B"],event["block_grid"])
            assert sha256(memoryview(body)[:end]).hexdigest()==event["frame_stream_sha256"]
            start=end
        known=writer["queried_views"][str(count)]
        assert start==h[7] and legacy.hexdigest()==known["legacy_planes_sha256"]
        disk=sha256(root+ends+body[:start]).hexdigest()
        assert disk==known["stored_prefix_sha256"]
        assert len(root)+len(ends)+start==known["cold_fine_B"]
        seen.append({"count":count,"canonical_legacy_sha256":legacy.hexdigest(),"disk_prefix_sha256":disk})
    return seen


def run(root, directory):
    summary=read(root/"summary.json")
    life=csvrows(root/"lifecycle.csv")
    calls=csvrows(root/"calls.csv")
    curve=csvrows(root/"cumulative.csv")
    controls=("cap","fine_eager","raw_K","append_complete_blocks","append_frozen_pool","whole_prefix_seven","whole_prefix_native")
    arms=("chord","quadratic")
    fine=("cap","chord","quadratic","fine_eager")
    scopes=("0","13","27","all_three_layers")
    kinds=("mass_1_over_40","RMS_value")
    fields=("build_B","cold_sum_B","build_plus_cold_B","with_common_ingress_and_Q_output_B")
    assert len(life)==4*3*3*2*9 and len(calls)==3*18*2*2 and len(curve)==4*2*3*16
    file_checks, memory={},{}
    for l in (0,13,27):
        w=read(directory/f"writer-{l:02}.json")
        file_checks[l]=audit_files(directory,l,w)
        query=read(directory/f"receipt-{l:02}.json")["calls"]
        rows=[r for c in query[2:] for r in c["decisions"] if r["method"]=="quadratic" and r["status"]=="issued"]
        alloc=read(directory/f"allocations-{l:02}.json")
        def span(values):
            return [min(values),max(values)] if values else []
        memory[l]={"long_quadratic_source_port_cached_native_payload_range_B":span([r["source_port_caches_B"] for r in rows]),
            "long_quadratic_common_named_payload_range_B":span([r["common_scratch"]["sum_named_common_buffers_B"] for r in rows]),
            "long_quadratic_private_logical_access_range_B":span([r["compact_private_scratch"]["private_accesses"]["logical_total_B"] for r in rows]),
            "long_quadratic_private_payload_peak_bound_range_B":span([r["compact_private_scratch"]["private_buffer_peak_including_fused_tile_upper_B"] for r in rows]),
            "fine_seal_encode_sample_traced_peaks_range_B":span([x["traced_peak_B"] for k,x in alloc.items() if k.startswith("original_K_")]),
            "spectrum_sample_traced_peaks_range_B":span([x["traced_peak_B"] for k,x in alloc.items() if k.startswith("shared_block_")]),
            "decode_sample_traced_peaks_B":{k:v["traced_peak_B"] for k,v in alloc.items() if k.startswith("decode_")}}
    idx={(r["layer"],r["phase"],r["criterion"],r["fine_publication"],r["method"]):r for r in life}
    checks=[]
    for phase in ("early_two","long_sixteen","all_eighteen"):
        for scope in scopes:
            for kind in kinds:
                for old in ("requested_pools","every_fine_seal"):
                    deltas={}
                    for k in fields:
                        changes={int(idx[scope,phase,kind,"append_fine_frames",m][k])-int(idx[scope,phase,kind,old,m][k])
                                 for m in fine}
                        assert len(changes)==1
                        deltas[k],=changes
                    assert deltas["build_B"]+deltas["cold_sum_B"]==deltas["build_plus_cold_B"]
                    checks.append({"layer":scope,"phase":phase,"criterion":kind,"against_global":old,
                                   "identical_new_minus_old_for_all_four_fine_backed_methods_B":deltas})
    strict=[]
    for scope in scopes:
        for kind in kinds:
            for a in arms:
                rows=[r for r in curve if (r["layer"],r["criterion"],r["fine_publication"])==(scope,kind,"append_fine_frames")]
                win=[int(r["count"]) for r in rows if int(r[a])<min(int(r[m]) for m in controls)]
                current=[r for r in calls if r["fine_publication"]=="append_fine_frames" and int(r["position"])>=16384
                         and r["criterion"]==kind and (r["layer"]==scope or scope=="all_three_layers")]
                cold_wins=sum(int(r[a])<min(int(r[m]) for m in controls) for r in current)
                strict.append({"layer":scope,"criterion":kind,"arm":a,"strictly_winning_long_cumulative_counts":win,
                               "cold_individual_calls_strictly_beating_fixed_controls":cold_wins,"individual_call_count":len(current)})
    return {"all_six_deposited_archive_prefixes_checked_by_alternate_slot_decoder":file_checks,
            "decisions":summary["outcomes"],"terminal_scratch":memory,"shared_storage_effect":checks,
            "fixed_arm_opposed_to_registered_controls":strict}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--receipts",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    a=parser.parse_args()
    a.output.write_text(json.dumps(run(a.root,a.receipts),indent=2,sort_keys=True,allow_nan=False)+"\n")
