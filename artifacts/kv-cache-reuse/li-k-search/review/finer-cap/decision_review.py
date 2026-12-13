"""Two fresh, file-restricted cold acquisitions and an original-word observer per position."""
from __future__ import annotations

import argparse
from contextlib import ExitStack
from fractions import Fraction
from math import gcd
from pathlib import Path
import tempfile

import numpy as np

from archive_review import (CAP_SHA,CAPTURE,D,ENDPOINT,HERE,I64,LAYERS,POSITIONS,RAW,ROW,SUBJECT,
    arrays,decoded_words,digest,exact_read,file_hash,grid,manifest,obtain,read,strict_inflate,upper_scores,
    verify_writer,write)
from arithmetic import ExpFloors, T, cheap_dot, ids_digest, issued, scalar_norms
from reader import KINDS, Observer, caps, pass_test, short_prefix, stats


class RowPort:
    def __init__(self, path, n, name, chronology, opened):
        assert path.stat().st_size == n*ROW
        self.file = opened.enter_context(path.open("rb",buffering=0))
        self.cache = {}
        self.n,self.name,self.log = n,name,chronology
        self.max_gather = 0

    def gather(self, indices):
        originals = []
        for idx in indices:
            row = int(idx)
            assert 0 <= row < self.n
            if row not in self.cache:
                self.cache[row] = exact_read(self.file,ROW*row,ROW)
                self.log.append((self.name,row))
            originals.append(self.cache[row])
        self.max_gather = max(self.max_gather,ROW*len(originals))
        return np.frombuffer(b"".join(originals),"<u2").reshape(-1,D)

    def cache_hash(self):
        return digest(b"".join(self.cache[i] for i in sorted(self.cache)))


def conservative_norms(pool_wire, tail):
    tail_codes = scalar_norms(tail)[0]
    codes = np.concatenate((np.frombuffer(pool_wire,"<u2"),tail_codes))
    mag = [0 if c == 65535 else (128+int(c)%128) << (int(c)//128) for c in codes]
    divisor = gcd(*mag) or 1
    return np.array([n//divisor for n in mag],dtype=np.int64),divisor


def opening(q_words, K, home, n, g, seed):
    blocks, index = obtain(home,g)
    tail = K.gather(seed)
    kg = min(index["prefix_grid"],grid(tail)) if blocks else grid(tail)
    qg = grid(q_words)
    q = decoded_words(q_words,qg)
    upper = (np.concatenate([upper_scores(raw,q,kg) for raw in blocks]) if blocks
             else np.empty((0,2),dtype=np.int64))
    dots = np.zeros((n,2),dtype=np.int64)
    seen = np.zeros(n,dtype=bool)

    def buy(ids):
        keys = decoded_words(K.gather(ids),kg)
        bound = int(np.abs(keys).max())*max(sum(abs(int(t)) for t in v) for v in q)
        assert bound < I64
        dots[ids] = keys @ q.T
        seen[ids] = True

    buy(seed)
    searches = []
    ids = np.arange(len(upper))
    for h in (0,1):
        threshold = int(dots[seen,h].max())
        extra = []
        # All 8-bit supports are final, so a single stable sort replaces the updating heap.
        for i in ids[np.lexsort((ids,-upper[:,h]))]:
            if upper[i,h] <= threshold:
                break
            if not seen[i]:
                buy([i])
                extra.append(i)
                threshold = max(threshold,int(dots[i,h]))
        searches.append({"head":h,"new_low_lines":0,"new_pool_keys":len(extra),
                         "source_open_order_sha256":ids_digest(extra)})
    maximum = dots[seen].max(0)
    return blocks,index,kg,qg,q,upper,maximum,searches,dots,seen,buy


def cold(home, kind, n, q_words):
    g = max(0,(n-64)//D)
    pool = g*D
    seed = np.arange(pool,n)
    chronology = []
    with ExitStack() as rows:
        K = RowPort(home/"causal_K",n,"K",chronology,rows)
        V = RowPort(home/"causal_V",n,"V",chronology,rows)
        blocks,index,kg,qg,q,upper,maximum,searches,dots,seen,buy = opening(q_words,K,home,n,g,seed)
        initial = np.flatnonzero(seen)
        unknown = np.flatnonzero(~seen[:pool])
        exp = ExpFloors(kg+qg)
        cap = caps(exp,maximum,upper)[1]
        rank = unknown[np.lexsort((unknown,-cap[unknown].max(1)))]
        initial_ids = ids_digest(initial)
        floor = np.zeros((n,2),dtype=np.int64)
        floor[seen] = caps(exp,maximum,dots[seen])[0]
        tail = V.gather(seed)
        wire = b""
        if kind == KINDS[1]:
            with (home/"norms.bin").open("rb",buffering=0) as side:
                wire = exact_read(side,0,2*pool)
            norm,divisor = conservative_norms(wire,tail)
        else:
            norm,divisor = np.zeros(n,dtype=np.int64),None

        mass = [sum(map(int,cap[unknown,h])) for h in range(2)]
        weighted = [int(cap[unknown,h].astype(object) @ norm[unknown].astype(object)) for h in range(2)]
        initial_bounds = [[mass[h],weighted[h]] for h in range(2)]
        seed_sum = [stats(seed,floor[:,h],norm) for h in range(2)]
        all_sum = [stats(initial,floor[:,h],norm) for h in range(2)]
        stopped = [None,None]
        for step in range(len(rank)+1):
            if step:
                i = int(rank[step-1])
                buy([i])
                for h in (0,1):
                    floor[i,h] = exp.floor(int(maximum[h])-int(dots[i,h]))
                    if stopped[h] is None:
                        all_sum[h].add(floor[i,h],norm[i])
                        tick = int(cap[i,h])
                        mass[h] -= tick
                        weighted[h] -= tick*int(norm[i])
            for h in (0,1):
                if stopped[h] is not None:
                    continue
                a,z = all_sum[h],seed_sum[h]
                # At this checkpoint every unretained purchased row contributes its exact upper.
                seed_u = mass[h]+(a.a+a.err)-(z.a+z.err)
                seed_s = weighted[h]+(a.s+a.es)-(z.s+z.es)
                seed_ok = pass_test(kind,z,seed_u,seed_s)
                all_ok = pass_test(kind,a,mass[h],weighted[h])
                if seed_ok or all_ok:
                    ids,zstar,u,us = short_prefix(kind,seed,np.flatnonzero(seen),dots[:,h],floor[:,h],
                        norm,mass[h],weighted[h],z,a)
                    assert pass_test(kind,zstar,u,us)
                    stopped[h] = (ids,{"additional_K_probes":step,"source_keys_at_stop":int(seen.sum()),
                        "retained_rows":len(ids),"retained_ID_order_sha256":ids_digest(ids),
                        "unknown_mass_bound_at_checkpoint":mass[h],
                        "unknown_norm_mass_bound_at_checkpoint":weighted[h],
                        "unopened_upper_ticks":u,"unopened_upper_weight_times_norm":us,
                        "retained_lower_ticks":zstar.a,"retained_rounding_allowance_ticks":zstar.err,
                        "retained_lower_weight_times_norm":zstar.s,
                        "retained_lower_weight_times_squared_norm":zstar.s2,"retained_rounding_times_norm":zstar.es})
            if all(x is not None for x in stopped):
                break
        assert all(x is not None for x in stopped)
        issued_outputs = []
        for h,(ids,result) in enumerate(stopped):
            fresh = [int(i) for i in ids if int(i) not in V.cache]
            V.gather(fresh)
            paid = np.frombuffer(b"".join(V.cache[int(i)] for i in ids),"<u2").reshape(-1,D)
            words = issued(paid,floor[ids,h])
            result["FP32_sha256"] = digest(words.tobytes())
            result["FP32_words_little_endian_hex"] = words.tobytes().hex()
            issued_outputs.append((ids,words,result))
        last_K = max(j for j,e in enumerate(chronology) if e[0] == "K")
        assert all(j>last_K for j,(name,i) in enumerate(chronology) if name == "V" and i<pool)
        src = {**index["source_bytes"],"external_tape_B":0,"spectral_summary_B":0,
               "value_norm_metadata_B":len(wire),"original_K_B":len(K.cache)*ROW,"original_V_B":len(V.cache)*ROW}
        common = {"raw_native_dot_table_B":n*16,"original_K_seen_bitmap_B":n,
            "retained_lower_upper_tick_tables_B":n*32,"native_support_cap_tickets_B":16*pool,
            "raw_8bit_support_dot_table_B":16*pool,"all_backed_four_row_flags_B":pool//4,
            "probe_order_IDs_B":8*len(rank),"original_V_staging_capacity_B":ROW*n,
            "original_V_seen_bitmap_B":n,"prepaid_decoded_block_payload_B":g*RAW,
            "exact_query_integers_B":16*D,"decoded_norms_B":norm.nbytes if kind==KINDS[1] else 0}
        paid = {"K_first_paid_order":list(K.cache),"V_first_paid_order":list(V.cache),
                "head0_retained_order":issued_outputs[0][0],"head1_retained_order":issued_outputs[1][0]}
        fields = {"status":"issued","method":"cap8","criterion":kind,"cold_B":sum(src.values()),"sources":src,
            "bought_K_ID_sha256":ids_digest(sorted(K.cache)),"retained_ID_union_sha256":ids_digest(sorted(V.cache)),
            "bought_original_K_rows":len(K.cache),"bought_original_V_rows":len(V.cache),"cold_archive":index,
            "postdecision_original_K_words_in_ID_order_sha256":K.cache_hash(),
            "postdecision_original_V_words_in_ID_order_sha256":V.cache_hash(),
            "source_port_cache_payload_B":ROW*(len(K.cache)+len(V.cache)),
            # The original implementation gathers all bought K after issuance to hash its paid words.
            "max_K_gather_payload_B":ROW*len(K.cache),"max_V_gather_payload_B":V.max_gather,
            "initial_unopened_bounds_by_head":initial_bounds,"norm_common_divisor":divisor,"key_grid":kg,"query_grid":qg}
        subject_opening = {"cells_per_coordinate":256,"initial_K":len(initial),"initial_V":len(seed),
            "initial_K_ID_sha256":initial_ids,"pool_hit_IDs":[],"actual_max_dot":maximum.tolist(),
            "max_search":searches,"seed_ID_order_sha256":ids_digest(seed),"probe_order_sha256":ids_digest(rank),
            "prepaid_four_row_groups":pool//4,"base_code_B":index["cold_fine_B"],
            "base_layout":"full_uint8_append_frames","base_wire_sha256":index["stored_prefix_sha256"],
            "external_tape_B":0,"exact_support_dot_table_sha256":digest(upper.tobytes()),
            "support_rows_per_head":pool,"support_heads":2,"support_code_coordinate_visits":pool*D,
            "support_code_by_head_coordinate_terms":2*pool*D,"support_blocks_with_promoted_numerator":0,
            "frozen_firstlevel_source_index_B":index["cold_fine_B"]+ROW*(len(initial)+len(seed))}
        # Confirm every native block is within the subject's fast-path guard using its actual endpoint words.
        max_l1 = max(sum(abs(int(t)) for t in v) for v in q)
        for raw in blocks:
            lo,hi = decoded_words(np.frombuffer(raw,"<u2",count=2*D).reshape(2,D),kg)
            span = max_l1*int((hi-lo).max())
            assert 256*span < I64 and max_l1*int(np.abs(lo).max())+span+1 < I64
        fields["opening"] = subject_opening
        return fields,common,paid,issued_outputs,upper,norm


def compare_case(raw, offset, expected, mine, common, orders, outputs):
    for key,value in mine.items():
        assert expected[key] == value, (key,expected["criterion"])
    assert common == expected["common_scratch"]["named_common_buffers_B"]
    assert sum(common.values()) == expected["common_scratch"]["sum_named_common_buffers_B"]
    for name,ids in orders.items():
        entry = expected["diagnostic_address_streams"][name]
        assert entry["start_B"] == offset
        stop = offset+entry["payload_B"]
        data = strict_inflate(raw[offset:stop],4*len(ids))
        assert data == np.asarray(ids,dtype="<u4").tobytes() and entry["count"] == len(ids)
        assert digest(data) == entry["u32le_sha256"] and len(ids) == len(set(ids))
        offset = stop
    for h,(_,_,computed) in enumerate(outputs):
        for key,v in computed.items():
            assert expected["heads"][h][key] == v,(key,h)
    return offset


def native(layer):
    tag = f"{layer:02}"
    source = arrays(manifest(CAP_SHA),layer)
    historical = read(HERE.parent/"decode-workload"/"native.json")
    assert historical["manifest_sha256"] == CAP_SHA
    matches = {r["position"]:r for r in historical["at_SDPA_and_returned_cache"] if r["layer"] == layer}
    report = read(SUBJECT/"results"/f"receipt-{tag}.json")
    addresses = (SUBJECT/"results"/f"layer-{tag}"/"decision-addresses.zstreams").read_bytes()
    assert digest(addresses) == report["address_streams_sha256"]
    assert file_hash(CAPTURE/f"layer-{tag}.npz") == report["capture_layer_sha256"]
    offset = checkpoint_count = support_count = word_count = equality = 0
    maxima = {k:{"omitted_fraction_upper":Fraction(0),"rms_error_upper_x1e8":0} for k in KINDS}
    decisions = []
    with tempfile.TemporaryDirectory() as temp:
        home = Path(temp)
        archive = verify_writer(home,layer,source)
        for j,(pos,wanted) in enumerate(zip(POSITIONS,report["calls"],strict=True)):
            n,g = pos+1,(pos+1-64)//D
            pool,qwords = D*g,source["query_words"][j]
            assert (wanted["position"],wanted["rows"],wanted["tail_rows"],wanted["eligible_blocks"],
                    wanted["query_B"],wanted["FP32_output_B"]) == (pos,n,n-pool,g,512,1024)
            for k,name in (("key_words","causal_K"),("value_words","causal_V")):
                (home/name).write_bytes(source[k][:n].tobytes())
            # Cold functions receive only the exact-length row ports, archive, norm prefix and this Q.
            cases = [cold(home,kind,n,qwords) for kind in KINDS]
            keys,values = source["key_words"][:n],source["value_words"][:n]
            prior = matches[pos]
            assert file_hash(home/"causal_K") == prior["key_prefix_sha256"]
            assert file_hash(home/"causal_V") == prior["value_prefix_sha256"]
            assert [digest(q.tobytes()) for q in qwords] == prior["query_heads_sha256"]
            kg,qg = grid(keys),grid(qwords)
            q = decoded_words(qwords,qg)
            obs = Observer(keys,q,qg,kg,values,ExpFloors(kg+qg))
            codes,original_norms,norm_gcd = scalar_norms(values)
            assert digest(codes[:pool].tobytes()) == wanted["norm_wire_sha256"]
            upper = cases[0][4]
            assert np.array_equal(cases[1][4],upper) and np.all(upper >= obs.dots[:pool])
            # Blockwise four-bit projection is rebuilt from every native 8-bit code.
            blocks,_ = obtain(home,g)
            coarse = np.concatenate([upper_scores(r,q,kg,levels=16) for r in blocks])
            assert np.all(upper <= coarse)
            eq = int(np.count_nonzero(upper == coarse))
            equality += eq
            support_count += upper.size
            slack = upper-obs.dots[:pool]
            audited = {"checked_original_dots":int(upper.size),"upper_equals_exact":int(np.count_nonzero(slack==0)),
                "minimum_slack_grid_units":int(slack.min()),"maximum_slack_grid_units":int(slack.max()),
                "exact_pool_dots_sha256":digest(obs.dots[:pool].astype("<i8").tobytes()),
                "support_dots_sha256":digest(upper.tobytes()),"found_maxima_equal_dense":True}
            for expected,(fields,common,paid,outputs,_,norm) in zip(wanted["decisions"],cases,strict=True):
                k = fields["criterion"]
                assert fields["opening"]["actual_max_dot"] == obs.maximum.tolist()
                assert audited == expected["dense_support_check"] and expected["postdecision_gate_and_word_checks"]
                offset = compare_case(addresses,offset,expected,fields,common,paid,outputs)
                compact = []
                if k == KINDS[1]:
                    assert np.array_equal(norm,original_norms) and fields["norm_common_divisor"] == norm_gcd
                for h,(ids,words,wr) in enumerate(outputs):
                    truth = expected["heads"][h]
                    omitted,rms = obs.original(h,ids,words)
                    assert omitted == truth["dense_omitted_upper_ticks"] <= wr["unopened_upper_ticks"]
                    assert rms <= truth["dense_original_RMS_error_upper_times_1e8"]
                    assert wr["retained_lower_ticks"] == sum(map(int,obs.lo[ids,h]))
                    assert np.array_equal(words,issued(values[ids],obs.lo[ids,h]))
                    if k==KINDS[1]:
                        missed = np.ones(n,dtype=bool)
                        missed[ids] = False
                        weighted = int(obs.hi[missed,h].astype(object) @ norm[missed].astype(object))
                        assert weighted == truth["dense_omitted_upper_weight_times_norm"] <= wr["unopened_upper_weight_times_norm"]
                        assert rms <= 5000000
                    else:
                        assert 39*omitted <= wr["retained_lower_ticks"]
                    fraction = Fraction(omitted,omitted+wr["retained_lower_ticks"])
                    maxima[k]["omitted_fraction_upper"] = max(maxima[k]["omitted_fraction_upper"],fraction)
                    maxima[k]["rms_error_upper_x1e8"] = max(maxima[k]["rms_error_upper_x1e8"],rms)
                    checkpoint_count += 1+wr["additional_K_probes"]
                    word_count += len(words)
                    compact.append({"checkpoint":wr["additional_K_probes"],"retained":len(ids),
                                    "FP32_sha256":wr["FP32_sha256"],"RMS_upper_x1e8":rms})
                decisions.append({"position":pos,"criterion":k,"sources":fields["sources"],"cold_B":fields["cold_B"],
                    "paid_K":len(paid["K_first_paid_order"]),"paid_V":len(paid["V_first_paid_order"]),"heads":compact,
                    "raw_support_sha256":audited["support_dots_sha256"],"decoded_B":g*RAW,
                    "common_buffers_B":sum(common.values()),"port_cache_payload_B":fields["source_port_cache_payload_B"]})
    assert offset == len(addresses)
    for value in maxima.values():
        frac = value["omitted_fraction_upper"]
        value["omitted_fraction_upper"] = [frac.numerator,frac.denominator]
    return {"layer":layer,"subject_capture_layer_sha256":report["capture_layer_sha256"],"archive":archive,
        "historical_recap_prefix_pairs":len(matches),"support_pairs_once_per_query":support_count,
        "eight_bit_upper_equals_four_bit":equality,"checkpoints":checkpoint_count,"FP32_words":word_count,
        "u32_address_stream_bytes_exhausted":offset,"dense_maxima":maxima,"decisions":decisions}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("layer",type=int,choices=LAYERS)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    write(args.output,native(args.layer))
