"""Standalone debit and gate replay from native stored arrays and receipts."""
import gzip
import hashlib
import json
import math
import struct
import sys
import zlib

import numpy as np
from settings import (WORK,ROOT as REPO,PACKET,DEV_CAPS,DEV_STORES,FOURTH_CAPS,FOURTH_STORES,
                      FIFTH_CAPS,FIFTH_STORES)

METHOD = "drop4-keep24-budget0.005"


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def align(n):
    return -(-n//128)*128


def packed_cost(array):
    totals = []
    for i in range(0, len(array), 512):
        x = np.ascontiguousarray(array[i:i+512])
        if x.dtype == np.uint8:
            extra = (x.T//16).tobytes()+(x.T%16).tobytes()
        else:
            assert x.dtype == np.dtype("<u2")
            extra = (x.T%256).astype("u1").tobytes()+(x.T//256).astype("u1").tobytes()
        opts = [x.nbytes]+[len(zlib.compress(w,6)) for w in (x.tobytes(),x.T.tobytes(),extra)]
        totals.append(align(1+min(opts)))
    return align(8*(len(totals)+1))+sum(totals)


def codec(words, drop, protect, rank):
    lowmask = (1<<drop)-1
    missing = np.ones(128, dtype=bool)
    if protect:
        missing[rank[:protect]] = missing[64+rank[:protect]] = False
    coarse = words.copy()
    coarse[:,missing] &= 65535-lowmask
    lows = (coarse&255).astype("u1")
    lows[:,missing] >>= drop
    hi_cost = packed_cost((words//256).astype("u1"))
    rbytes = int(missing.sum())*drop//8
    streams = [packed_cost(coarse), hi_cost+align(len(words)*(128-rbytes)), hi_cost+packed_cost(lows)]
    cost, mode = min((v,i) for i,v in enumerate(streams))
    page_size = 128 if protect else math.lcm(128,rbytes)
    max_rows = page_size//rbytes
    page_costs = [align(min(len(words)-r,max_rows)*rbytes) for r in range(0,len(words),max_rows)]
    return (cost, mode, page_costs)


def bits(hexdata, limit):
    val=int.from_bytes(bytes.fromhex(hexdata),"little")
    assert val >> limit == 0
    return [i for i in range(limit) if val & (1 << i)]


def nr(xs, frac):
    return sorted(xs)[math.ceil(frac*len(xs))-1]


def compare(path, panel):
    fourth=panel in {"fourth","fifth"}
    receipt=json.loads(gzip.decompress(path.read_bytes()))
    geom = REPO/"artifacts"
    manifest = geom/(f"rekv-solve/directional/resident/{panel}/pins/manifest.json" if fourth
                     else "kv-cache-reuse/greedy-manifest.json")
    assert hash_file(manifest) == receipt["manifest_sha256"]
    base=json.loads(manifest.read_bytes())
    assert receipt["offsets"]==base["primary_offsets"]
    rows={x["id"]:x for x in base["prompts"]}
    assert list(rows)==[x["id"] for x in receipt["histories"]]
    source={"fourth":FOURTH_STORES,"fifth":FIFTH_STORES,"dev":DEV_STORES}[panel]
    captures={"fourth":FOURTH_CAPS,"fifth":FIFTH_CAPS,"dev":DEV_CAPS}[panel]
    data, breakdown = [], []
    for h in receipt["histories"]:
        ident=h["id"]
        classified=rows[ident]
        folder=source/ident
        assert hash_file(captures/ident/"layer_00.npz")==classified["layer_file_sha256"]["layer_00.npz"]
        assert h["operand_sha256"]==classified["operand_sha256_le_u16"]["0"]
        assert {k:hash_file(folder/k) for k in h["store_sha256"]}==h["store_sha256"]
        hdr=(folder/"header.bin").read_bytes()
        tag,m,c,stride=struct.unpack_from("<8sIII",hdr)
        assert (tag,stride,len(hdr),m)==(b"JOINTKV2",1024,128,h["pool"])
        ids=np.fromfile(folder/"indices.bin","<u2",count=m)
        multiplicity=np.bincount(ids,minlength=c)
        assert len(multiplicity)==c and np.all(multiplicity>0)
        bank=np.fromfile(folder/"prototypes.bin","<u2").reshape(c,2,2,128)
        ids_bytes=packed_cost(ids[:,None])
        nbytes=2*align(8*c)
        expected_source=128+align(2*m)+c*1024
        expected_fields={"header.bin":128,"indices.bin":align(2*m),"prototypes.bin":c*1024}
        assert all((folder/k).stat().st_size==v for k,v in expected_fields.items())
        keys=[]; vals=[]; pair=None; priv=None
        for g in range(2):
            words=bank[:,0,g]; v=bank[:,1,g]
            pre=(words.astype("<u4")<<16).view("<f4").astype("f8")
            rank=np.argsort(-np.hypot(pre[:,:64],pre[:,64:]).max(axis=0),kind="stable")
            exact=[packed_cost(words)]
            for d in range(1,5):
                a,b,pg=codec(words,d,0,rank)
                exact.append(a+sum(pg))
            if g==1:
                pair=codec(words,4,24,rank)
                priv=sorted(rank[:24].tolist())
            keys.append(min(exact))
            vals.append(packed_cost(v))
            if fourth:
                fmt=h["key_and_value_formats"][g]
                assert (fmt["value_norms"],fmt["value_raw"],fmt["value_packed"])==(nbytes,c*256,vals[-1])
                assert fmt["full"]=={"mode":exact.index(min(exact)),"bytes":min(exact),
                                      "complete_layout_bytes":{str(i):x for i,x in enumerate(exact)}}
            else:
                fmt=h["keys_by_group"][g]
                assert fmt["full_comparator_keys"]==min(exact)
                assert fmt["published_keys"]==exact[0] and fmt["value_bank_bytes"]==vals[-1]
                assert min([fmt["published_keys"],*fmt["control_layout_keys"].values()])==min(exact)
        coarse_cost,mode,page_costs=pair
        cfmt=(h["key_and_value_formats"][1]["stage"] if fourth else h["keys_by_group"][1]["staged"]["drop4-keep24"])
        assert (cfmt["coarse_bytes"],cfmt["mode"],cfmt["complete_residual_bytes"],cfmt["protected_planes"])==(
            coarse_cost,mode,sum(page_costs),priv)
        if fourth:
            sm,sd,rw,cl,cc,rc,pg,mask=struct.unpack("<BBHIIIIQ",bytes.fromhex(cfmt["stage_descriptor_hex"]))
            assert (sm,sd,rw,cl,cc,rc,pg)==(mode,4,40,c,coarse_cost,sum(page_costs),128)
            assert [i for i in range(64) if mask&(1<<i)]==priv
        pub_common=128+ids_bytes+sum(vals)+c*512+2*nbytes+keys[0]
        published=[pub_common+keys[1],pub_common+coarse_cost+sum(page_costs)]
        if fourth:
            assert h["source_read"]==expected_fields
            for j,name in enumerate(("full","staged")):
                assert sum(h["publication_writes"][name].values())==published[j]
                assert h["publication_writes"][name]["raw_values"]==c*512
                assert h["publication_writes"][name]["packed_values"]==sum(vals)
        assert receipt["offsets"]==[c["offset"] for c in h["calls"]]
        by_hist=[]
        for call in h["calls"]:
            off=call["offset"]; n=classified["query_positions"][off]+1
            assert call["dense_bytes"]==1024*n and call["n"]==n
            if fourth:
                arms=[call["full"]["groups"],call["staged"]["groups"]]
                assert arms[0][0]==arms[1][0]
            else:
                original=call["methods"]
                arms=[original["full"]["groups"],[original["full"]["groups"][0],original[METHOD]["groups"][1]]]
            bills=[]; bkeys=[]; bvalues=[]; bounds=[]; observed=[]
            for j,groups in enumerate(arms):
                keybill=vbill=0
                for g,group in enumerate(groups):
                    comp=group["components"]
                    assert (comp["header"],comp["ids"],comp["value_norms"],comp["exact_tail"])==(
                        128,ids_bytes,nbytes,512*(n-m))
                    bound,actual=group["bound"],group["observed"]
                    assert len(bound)==len(actual)==6
                    assert all(0<=y<=b+1e-13 and b<.05 for b,y in zip(bound,actual))
                    bounds.extend(bound);observed.extend(actual)
                    selected=bits(group["value_mask"],c)
                    assert len(selected)==group["used_value_classes"]
                    choice=min(256*len(selected),vals[g])
                    assert group["read_value_bytes"]==choice
                    assert group["value_policy"]==("sparse_raw" if 256*len(selected)<vals[g] else "complete_packed")
                    assert comp["values"]==choice
                    if fourth:
                        assert group["retry_reason"] is None and group["dense_retry"] is False
                        assert comp["retry_values"]==comp["retry_keys"]==0
                        assert group["total_value_bytes"]==choice
                        assert group["initial_raw_value_bytes"]==(choice if group["value_policy"]=="sparse_raw" else 0)
                        assert group["initial_packed_value_bytes"]==(choice if group["value_policy"]=="complete_packed" else 0)
                    vbill+=choice
                    if j==0 or g==0:
                        assert comp["keys"]==keys[g]
                        keybill+=keys[g]
                    else:
                        if fourth:assert group["paid_page_mask"]==group["initial_page_mask"]
                        paid=bits(group["paid_page_mask" if fourth else "opened_page_mask"],len(page_costs))
                        assert len(paid)==group["paid_pages" if fourth else "opened_pages"]
                        missing=np.ones(c,dtype=bool)
                        for p in paid:missing[3*p:3*p+3]=False
                        assert group["all_pages"]==len(page_costs)
                        assert group["unopened_classes"]==int(missing.sum())
                        assert group["unopened_repeating_classes"]==int((missing & (multiplicity>1)).sum())
                        assert max(group["final_key_pressure"])<=.005 or len(paid)==len(page_costs)
                        assert comp["coarse_keys"]==coarse_cost and comp["residual_keys"]==sum(page_costs[i] for i in paid)
                        keybill+=coarse_cost+sum(page_costs[i] for i in paid)
                bill=128+ids_bytes+2*nbytes+1024*(n-m)+keybill+vbill
                bkeys.append(keybill);bvalues.append(vbill);bills.append(bill)
                if fourth:
                    original=call["staged" if j else "full"]
                    assert (original["layer_bytes"],original["key_bytes"],original["value_bytes"])==(bill,keybill,vbill)
            d=bills[1]-bills[0]
            assert d==(bkeys[1]-bkeys[0])+(bvalues[1]-bvalues[0])
            item=dict(id=ident,workload=h["workload"],off=off,n=n,full=bills[0],stage=bills[1],d=d,
                      pp=100*d/(1024*n),k_save=bkeys[0]-bkeys[1],v_extra=bvalues[1]-bvalues[0],b=max(bounds),
                      e=max(observed),closed=group["unopened_classes"],reps=group["unopened_repeating_classes"])
            by_hist.append(item);data.append(item)
        lifetime=[expected_source+published[j]+sum(t[name] for t in by_hist) for j,name in enumerate(("full","stage"))]
        cold=[expected_source+published[j]+by_hist[0][name] for j,name in enumerate(("full","stage"))]
        if panel=="fourth":
            for j,name in enumerate(("full","staged")):
                assert h["aggregates"][name]==dict(publication_bytes=published[j],transcode_bytes=expected_source+published[j],
                    cold_first_call_bytes=cold[j],transcode_and_warm_queries_bytes=lifetime[j])
        breakdown.append(dict(id=ident,workload=h["workload"],wins=sum(x["d"]<0 for x in by_hist),
            p95pp=nr([x["pp"] for x in by_hist],.95),worst= max(x["d"] for x in by_hist),
            pub=published[1]-published[0],cold=cold[1]-cold[0],all=lifetime[1]-lifetime[0],
            publications=published,source=expected_source,
            tail_append=1024*(by_hist[-1]["n"]-by_hist[0]["n"])))
    for workload in ("all","pg19","ruler"):
        a=[x for x in data if workload in ("all",x["workload"])]
        print(workload,len(a),dict(wins=sum(x["d"]<0 for x in a),ties=sum(x["d"]==0 for x in a),
             p95pp=nr([x["pp"] for x in a],.95),medianK=nr([x["k_save"] for x in a],.5),
             medianV=nr([x["v_extra"] for x in a],.5),maxBound=max(x["b"] for x in a),
             maxObs=max(x["e"] for x in a),unopened=(min(x["closed"] for x in a),max(x["closed"] for x in a)),
             repeating=(min(x["reps"] for x in a),max(x["reps"] for x in a))))
    for row in breakdown:print(row)
    (WORK/(panel+"-ledger.json")).write_text(json.dumps({"calls":data,"histories":breakdown},indent=2))


if __name__=="__main__":
    panel=sys.argv[1]
    assert panel in {"dev","fourth","fifth"}
    compare(PACKET/"development.json.gz" if panel=="dev" else WORK/(panel+".json.gz"),panel)
