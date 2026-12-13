"""Postdecision author check using a separate uint8 decoder and prior 224-bit review arithmetic."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent
sys.path.insert(0,str(SEARCH/"review"/"aggregate-mass"))
from arithmetic import D, ExpFloors, cheap_dot, decode, digest, grid, ids_digest, issued, pad, scalar_norms
from reader import KINDS, KeyPort, Observer, caps, pass_test, short_prefix, stats

HEADER = struct.Struct("<4sBBBBHHIhHIII32s")
ROOT = struct.Struct("<4sBBHHhIQQ")
RAW = 16896


def read(path):
    return json.loads(path.read_bytes())


def stream_bytes(encoded, expected):
    z = zlib.decompressobj()
    out = z.decompress(encoded,expected+1)
    assert z.eof and not z.unused_data and not z.unconsumed_tail and len(out) == expected
    return out


def native_block(words):
    g = grid(words)
    k = decode(words,g)
    m,M = k.min(0),k.max(0)
    d = np.arange(D)
    ep = np.array((words[(k==m).argmax(0),d],words[(k==M).argmax(0),d]),dtype="<u2")
    span = M-m
    assert 256*int(span.max()) < 1<<63
    cells = np.zeros((D,D),dtype=np.uint8)
    nz = np.flatnonzero(span)
    num = (k[:,nz]-m[nz])*256
    cells[:,nz] = np.clip(num//span[nz],0,255)
    assert np.all(num >= cells[:,nz]*span[nz]) and np.all(num <= (cells[:,nz].astype("i8")+1)*span[nz])
    return g,ep,cells


def archive(folder, writer, keys, values):
    body = (folder/"frames.bin").read_bytes()
    norms = (folder/"norms.bin").read_bytes()
    norm_codes,_,_ = scalar_norms(values[:127*D])
    assert norm_codes.tobytes() == norms
    pos = 0
    ends,blocks,gs = [],[],[]
    rolling,canonical = sha256(),sha256()
    for index,event in enumerate(writer["events"]):
        words = keys[index*D:(index+1)*D]
        g,ep,code = native_block(words)
        raw = ep.tobytes()+code.tobytes()
        assert len(raw) == RAW and digest(raw) == event["canonical_sha256"]
        assert digest(words.tobytes()) == event["raw_original_K_block_sha256"]
        assert digest(norms[index*D*2:(index+1)*D*2]) == event["immutable_norm_sha256"]
        versions = []
        for layout, data in enumerate((raw,ep.tobytes()+code.tobytes(order="F"))):
            for encoding, payload in enumerate((data,zlib.compress(data,9))):
                extent = 128+len(pad(payload))
                header = HEADER.pack(b"C8F1",1,layout,encoding,8,D,D,index,g,0,len(payload),RAW,extent,sha256(raw).digest())
                full = pad(header)+pad(payload)
                spec = {"layout":layout,"encoding":encoding,"frame_B":len(full),"payload_B":len(payload),"frame_sha256":digest(full)}
                assert spec == event["candidates"][layout*2+encoding]
                versions.append(((extent,layout,encoding),full,spec))
        _,frame,chosen = min(versions,key=lambda v:v[0])
        end = pos+len(frame)
        assert event["selected"] == chosen and body[pos:end] == frame
        assert (event["start_B"],event["end_B"],event["first_row"],event["seal"]) == (pos,end,index*D,index+1)
        parsed = HEADER.unpack_from(frame)
        psize = parsed[10]
        binary = frame[128:128+psize]
        decoded = stream_bytes(binary,RAW) if parsed[3] else binary
        assert not any(frame[HEADER.size:128]) and not any(frame[128+psize:])
        actual_codes = np.frombuffer(decoded[512:],dtype="u1").reshape(D,D,order="F" if parsed[2] else "C")
        assert decoded[:512] == ep.tobytes() and np.array_equal(actual_codes,code)
        blocks.append((np.frombuffer(decoded[:512],dtype="<u2").reshape(2,D),actual_codes.copy()))
        gs.append(g)
        ends.append(end)
        directory = pad(struct.pack("<"+"Q"*len(ends),*ends))
        root = pad(ROOT.pack(b"C8D1",1,8,D,D,min(gs),len(ends),end,len(directory)))
        rolling.update(frame)
        canonical.update(raw)
        assert digest(root) == event["descriptor_sha256"] and digest(directory) == event["directory_sha256"]
        assert rolling.hexdigest() == event["frame_stream_sha256"]
        assert event["writer"] == {"descriptor_prior_read_B":128,"descriptor_write_B":128,"directory_line_write_B":128,
            "directory_prior_line_read_B":128*int(bool(index%16)),"frame_write_B":len(frame),"original_sealed_K_B":32768}
        if len(ends) in (31,127):
            count = len(ends)
            assert (folder/f"ends-{count:03}.bin").read_bytes() == directory
            assert (folder/f"root-{count:03}.bin").read_bytes() == root
            view = writer["queried_views"][str(count)]
            assert view["stored_prefix_sha256"] == digest(root+directory+body[:end])
            assert view["canonical_blocks_sha256"] == canonical.hexdigest() and view["cold_fine_B"] == 128+len(directory)+end
        pos = end
    assert len(body) == pos
    return blocks


def exact_support(blocks,q,kg):
    terms = []
    for endpoints,codes in blocks:
        m,M = decode(endpoints,kg)
        low = 256*m+codes*(M-m)
        high = low+(M-m)
        # Choose one absolute endpoint numerator of each signed coordinate, then
        # do the two independent exact dot products and a single outward ceiling.
        columns = []
        for h in range(2):
            chosen = np.where(q[h] >= 0,high,low)
            numer = cheap_dot(chosen,q[h])
            columns.append(-((-numer)//256))
        terms.append(np.column_stack(columns).astype("<i8"))
    return np.concatenate(terms)


def unpack_addresses(wire, entries, start):
    out = {}
    for name in ("K_first_paid_order","V_first_paid_order","head0_retained_order","head1_retained_order"):
        item = entries[name]
        assert item["start_B"] == start
        stop = start+item["payload_B"]
        raw = stream_bytes(wire[start:stop],item["count"]*4)
        assert digest(raw) == item["u32le_sha256"]
        ids = np.frombuffer(raw,dtype="<u4")
        assert len(np.unique(ids)) == len(ids)
        out[name] = ids
        start = stop
    return out,start


def max_search(keys,q,kg,upper):
    n,pool = len(keys),len(upper)
    tail = np.arange(pool,n)
    port = KeyPort(keys,kg,q)
    port.read(tail)
    opened = tail.tolist()
    steps = []
    for h in range(2):
        best = int(port.dots[port.seen,h].max())
        additions = []
        # Direct rescans use chronological first-argmax tie breaking.
        while True:
            candidates = np.flatnonzero(~port.seen[:pool])
            if not len(candidates):
                break
            i = int(candidates[np.argmax(upper[candidates,h])])
            if upper[i,h] <= best:
                break
            port.read(i)
            additions.append(i)
            best = max(best,int(port.dots[i,h]))
        opened.extend(additions)
        steps.append({"head":h,"new_low_lines":0,"new_pool_keys":len(additions),"source_open_order_sha256":ids_digest(additions)})
    return opened,steps,port.dots[port.seen].max(0)


def replay_head(kind,h,initial,rank,cap,seed,norm,obs,record):
    n = len(norm)
    seen = np.zeros(n,dtype=bool)
    seen[initial] = True
    unknown = np.flatnonzero(~seen[:len(cap)])
    u = sum(map(int,cap[unknown,h]))
    us = sum(int(cap[i,h])*int(norm[i]) for i in unknown)
    assert record["initial_unopened_bounds_by_head"][h] == [u,us]
    low = obs.lo[:,h]
    tail = stats(seed,low,norm)
    all_known = stats(initial,low,norm)
    for step in range(len(rank)+1):
        if step:
            i = int(rank[step-1])
            assert not seen[i]
            seen[i] = True
            all_known.add(low[i],norm[i])
            u -= int(cap[i,h])
            us -= int(cap[i,h])*int(norm[i])
        extra = all_known.a+all_known.err-tail.a-tail.err
        extra_norm = all_known.s+all_known.es-tail.s-tail.es
        if not (pass_test(kind,tail,u+extra,us+extra_norm) or pass_test(kind,all_known,u,us)):
            continue
        ids,z,left,left_norm = short_prefix(kind,seed,np.flatnonzero(seen),obs.dots[:,h],low,norm,u,us,tail,all_known)
        r = record["heads"][h]
        assert (step,int(seen.sum()),len(ids),u,us) == (r["additional_K_probes"],r["source_keys_at_stop"],r["retained_rows"],
            r["unknown_mass_bound_at_checkpoint"],r["unknown_norm_mass_bound_at_checkpoint"])
        assert (left,z.a,z.err,left_norm,z.s,z.s2,z.es) == (r["unopened_upper_ticks"],r["retained_lower_ticks"],
            r["retained_rounding_allowance_ticks"],r["unopened_upper_weight_times_norm"],r["retained_lower_weight_times_norm"],
            r["retained_lower_weight_times_squared_norm"],r["retained_rounding_times_norm"])
        words = issued(obs.values[ids],low[ids])
        assert words.tobytes().hex() == r["FP32_words_little_endian_hex"] and digest(words.tobytes()) == r["FP32_sha256"]
        assert ids_digest(ids) == r["retained_ID_order_sha256"]
        omitted,rms = obs.original(h,ids,words)
        assert omitted == r["dense_omitted_upper_ticks"] and omitted <= left
        assert rms <= r["dense_original_RMS_error_upper_times_1e8"]
        if kind == KINDS[1]:
            mask = np.ones(n,dtype=bool)
            mask[ids] = False
            weighted = int(obs.hi[mask,h].astype(object) @ norm[mask].astype(object))
            assert weighted == r["dense_omitted_upper_weight_times_norm"] and weighted <= left_norm
            assert rms <= 5000000
        else:
            assert 39*omitted <= z.a
        return step,ids,rms
    raise AssertionError("no issuing prefix")


def check(root,layer):
    tag = f"{layer:02}"
    folder = root/f"layer-{tag}"
    rec = read(root/f"receipt-{tag}.json")
    writer = read(root/f"writer-{tag}.json")
    raw_path = SEARCH/"decode-workload"/"capture"/f"layer-{tag}.npz"
    assert digest(raw_path.read_bytes()) == rec["capture_layer_sha256"] == writer["capture_layer_sha256"]
    with np.load(raw_path,allow_pickle=False) as src:
        keys,values,queries = (src[k] for k in ("key_words","value_words","query_words"))
    blocks = archive(folder,writer,keys,values)
    wires = (folder/"decision-addresses.zstreams").read_bytes()
    assert digest(wires) == rec["address_streams_sha256"]
    offset, support_count, certificates, tested, max_ordinary, max_rms = 0,0,0,0,0,0
    for j,call in enumerate(rec["calls"]):
        n = call["rows"]
        pool = (n-64)//D*D
        kg,qg = grid(keys[:n]),grid(queries[j])
        q = decode(queries[j],qg)
        upper = exact_support(blocks[:pool//D],q,kg)
        initial,steps,maximum = max_search(keys[:n],q,kg,upper)
        exp = ExpFloors(kg+qg)
        ticket_caps = caps(exp,maximum,upper)[1]
        remainder = np.setdiff1d(np.arange(pool),initial)
        rank = remainder[np.lexsort((remainder,-ticket_caps[remainder].max(1)))]
        seed = np.arange(pool,n)
        norm_codes,norm,divisor = scalar_norms(values[:n])
        assert digest(norm_codes[:pool].tobytes()) == call["norm_wire_sha256"]
        obs = Observer(keys[:n],q,qg,kg,values[:n],exp)
        assert np.array_equal(obs.maximum,maximum) and np.all(upper >= obs.dots[:pool])
        support_count += upper.size
        for item in call["decisions"]:
            assert item["status"] == "issued"
            lists,offset = unpack_addresses(wires,item["diagnostic_address_streams"],offset)
            kind = item["criterion"]
            factor = norm if kind == KINDS[1] else np.zeros(n,dtype=np.int64)
            assert item["norm_common_divisor"] == (divisor if kind==KINDS[1] else None)
            opening = item["opening"]
            assert item["key_grid"] == kg and item["query_grid"] == qg
            assert opening["initial_K"] == len(initial) and opening["initial_K_ID_sha256"] == ids_digest(sorted(initial))
            assert opening["probe_order_sha256"] == ids_digest(rank) and opening["seed_ID_order_sha256"] == ids_digest(seed)
            assert opening["actual_max_dot"] == maximum.tolist() and opening["max_search"] == steps
            assert digest(upper.tobytes()) == opening["exact_support_dot_table_sha256"]
            heads = [replay_head(kind,h,initial,rank,ticket_caps,seed,factor,obs,item) for h in (0,1)]
            for h,(step,ids,rms) in enumerate(heads):
                assert np.array_equal(ids,lists[f"head{h}_retained_order"])
                if kind == KINDS[1]:
                    max_rms = max(max_rms,rms)
                else:
                    max_ordinary = max(max_ordinary,rms)
                tested += step+1
                certificates += 1
            k_order = np.r_[initial,rank[:max(h[0] for h in heads)]]
            v_order = list(dict.fromkeys([*seed,*heads[0][1],*heads[1][1]]))
            assert np.array_equal(k_order,lists["K_first_paid_order"]) and np.array_equal(v_order,lists["V_first_paid_order"])
            k_ids,v_ids = np.sort(k_order),np.sort(v_order)
            assert ids_digest(k_ids) == item["bought_K_ID_sha256"] and ids_digest(v_ids) == item["retained_ID_union_sha256"]
            assert digest(keys[k_ids].tobytes()) == item["postdecision_original_K_words_in_ID_order_sha256"]
            assert digest(values[v_ids].tobytes()) == item["postdecision_original_V_words_in_ID_order_sha256"]
            assert item["sources"]["original_K_B"] == 256*len(k_order) and item["sources"]["original_V_B"] == 256*len(v_order)
    assert offset == len(wires)
    return {"layer":layer,"native_blocks_and_first_extrema_checked":len(blocks),"codec_candidates_rebuilt":4*len(blocks),
            "row_head_supports_compared_once_per_query":int(support_count),"head_certificates_reissued":certificates,
            "seed_or_all_known_checkpoints_checked":tested,"address_stream_bytes_exhausted":offset,
            "largest_independent_RMS_target_error_upper_x1e8":max_rms,"largest_ordinary_output_RMS_error_upper_x1e8":max_ordinary}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts",type=Path,required=True)
    parser.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.receipts,args.layer),sort_keys=True,indent=2)+"\n")
