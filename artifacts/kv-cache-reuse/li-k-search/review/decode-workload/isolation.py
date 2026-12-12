"""Cold file-backed source isolation for all calls. Source bytes outside each purchased port cannot be indexed by the issuing kernel."""
import argparse
import gc
from math import gcd
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

from sources import ARMS, HERE, KINDS, POSITIONS, arrays, file_hash, manifest, read, sha, write
from backing import descriptor, directory, fetch, prior
sys.path.insert(0,str(HERE.parent/"small-scratch"))
import ports
from ports import PaidRows, Unpaid, Wire, decode_archive, screen
from arithmetic import ExpFloors, block_writer, cheap_dot, decode, grid, ids_digest, issued, scalar_norms, summary_wire
from reader import caps, pass_test, stats
import adaptive_closure as eager_operator


class Summary:
    def __init__(self, path, pool):
        self.path=path
        self.mean_size=2*pool
        self.count=0

    @property
    def size(self):
        return self.path.stat().st_size

    def decode(self):
        self.count+=1
        b=self.path.read_bytes()
        return Wire(b[:128],b[128:128+self.mean_size],b[128+self.mean_size:]).decode()


def prepare(work, source, frames, enc, pools):
    # The writer alone can access full native arrays. Future rows never enter the operator-facing files.
    key=source["key_words"]
    val=source["value_words"]
    ends=[]
    with (work/"all_frames").open("wb") as stream:
        for b in frames["blocks"]:
            first=b["first_row"]
            code=b["winner"]["id"]
            frame=enc.publish(key[first:first+128].tobytes(),code)
            assert sha(frame)==b["winner"]["frame_sha256"]
            stream.write(frame)
            ends.append(stream.tell())
    for pool in pools:
        count=pool//128
        key0=key[:pool]
        kg=grid(key0)
        ki=decode(key0,kg)
        blocks=[block_writer(key0[g:g+128],ki[g:g+128]) for g in range(0,pool,128)]
        selected,form=ports.archive(blocks,kg)
        # Pin the observed convention of the earlier CPython evidence. No layer/query selector reaches a reader.
        assert form=="nibbles" and sha(selected)==frames["fine_snapshots"][count-1]["selected_sha256"]
        (work/f"fine-{pool}").write_bytes(selected)
        (work/f"spectrum-{pool}").write_bytes(summary_wire(blocks,16))
        (work/f"norms-{pool}").write_bytes(scalar_norms(val[:pool])[0].tobytes())
        for g in (count,count+1):
            (work/f"root-{g}").write_bytes(descriptor(ends[:g]))
            (work/f"ends-{g}").write_bytes(directory(ends[:g]))


def parse_fine(path):
    return decode_archive(path,"nibbles")


def compact(work,layer,n,query,kind,arm,kernel):
    pool=((n-64)//128)*128
    events=[]
    kk=PaidRows(work/"causal_K",events,"K")
    vv=PaidRows(work/"causal_V",events,"V")
    assert len(kk)==len(vv)==n
    summary=Summary(work/f"spectrum-{pool}",pool) if arm!="cap" else Unpaid()
    norm=(work/f"norms-{pool}").read_bytes() if kind==KINDS[1] else Unpaid()
    opens=[]
    def published(packet,layout):
        opens.append(1)
        return parse_fine(work/f"fine-{pool}")
    old=screen.p.global_eager
    try:
        screen.p.global_eager=published
        count=SimpleNamespace(blocks=[None]*(pool//128))
        info,answers,_=screen.cold(arm,kind,count,Unpaid(),summary,kk,vv,query,norm,layer,n,kernel,False)
    finally:
        screen.p.global_eager=old
        kk.io.close()
        vv.io.close()
    assert opens==[1] and (arm=="cap" or summary.count==1)
    expected={"globally_packed_fine_index_B":(work/f"fine-{pool}").stat().st_size,
              "spectral_summary_B":summary.size if arm!="cap" else 0,"value_norm_metadata_B":len(norm) if kind==KINDS[1] else 0,
              "original_K_B":256*len(kk.fetched),"original_V_B":256*len(vv.fetched),"external_tape_B":0}
    assert info["charged_sources"]==expected and sum(expected.values())==info["cold_source_index_B"]
    assert len(events)==len(kk.fetched)+len(vv.fetched)
    paid={label:ids_digest(sorted(port.fetched)) for label,port in (("K",kk),("V",vv))}
    assert paid["K"]==info["bought_K_ID_sha256"] and paid["V"]==info["retained_ID_union_sha256"]
    first=next((j for j,(port,i) in enumerate(events) if port=="V" and i<pool),len(events))
    assert all(port!="K" for port,i in events[first:])
    assert {i for port,i in events[:first] if port=="V"}==set(range(pool,n))
    return {"arm":arm,"criterion":kind,"sources":expected,"paid_IDs":paid,"all_keys_before_first_pool_value":True,
            "FP32_sha256":[sha(w.tobytes()) for _,w in answers]}


def eager(work,n,query,kind):
    pool=((n-64)//128)*128
    events=[]
    kk=PaidRows(work/"causal_K",events,"K")
    vv=PaidRows(work/"causal_V",events,"V")
    packet,bytes_B,wire,form=parse_fine(work/f"fine-{pool}")
    assert form=="nibbles"
    norms=[(work/f"norms-{pool}").read_bytes()] if kind==KINDS[1] else []
    raw_total=128+8704*(pool//128)
    # The legacy lazy-size diagnostic cancels in the reported global-eager price. Give it the raw size
    # so no unrelated lazy directory or writer layout can be consulted during the cold decision.
    layout={"occupied_index_B":raw_total,"best_global_full_index_B":bytes_B}
    try:
        qg=grid(query)
        tail_grid=grid(kk[pool:n])
        result,info,_,_=eager_operator.execute(kind,True,packet,layout,raw_total,kk,vv,decode(query,qg),tail_grid,qg,norms)
    finally:
        kk.io.close()
        vv.io.close()
    k,v=len(kk.fetched),len(vv.fetched)
    normB=sum(map(len,norms))
    assert k*256==info["original_K_B"] and v*256==info["original_V_B"]
    assert bytes_B+(k+v)*256+normB==info["best_global_eager_index_and_KV_B"]
    return {"criterion":kind,"fine_sha256":wire,"single_fine_fetch_B":bytes_B,"norm_B":normB,
            "paid_K_rows":k,"paid_V_rows":v,"K_IDs":ids_digest(sorted(kk.fetched)),"V_IDs":ids_digest(sorted(vv.fetched)),
            "cold_B":bytes_B+(k+v)*256+normB,"FP32_sha256":[sha(words.tobytes()) for ids,words,detail in result]}


def full(work,n,query,kind,label,enc):
    g=n//128 if label=="append_complete_blocks" else (n-64)//128
    p=128*((n-64)//128)
    root=(work/f"root-{g}").read_bytes()
    ends=(work/f"ends-{g}").read_bytes()
    extent=int.from_bytes(root[16:24],"little")
    assert int.from_bytes(root[8:16],"little")==g
    with (work/"all_frames").open("rb") as fp:
        frames=fp.read(extent)
    with (work/"causal_K").open("rb") as fp:
        fp.seek(32768*g)
        tailK=fp.read()
    original,keybill=fetch(root,ends,frames,tailK,enc)
    assert len(original)==n*256
    key=np.frombuffer(original,"<u2").reshape(n,128)
    kg,qg=grid(key),grid(query)
    dots=cheap_dot(decode(key,kg),decode(query,qg).T)
    oracle=ExpFloors(kg+qg)
    lo,hi=caps(oracle,dots.max(axis=0),dots)
    port=PaidRows(work/"causal_V",[],"V")
    tail=np.arange(p,n)
    outputs=[]
    try:
        tail_values=port[tail]
        if kind==KINDS[1]:
            norm=(work/f"norms-{p}").read_bytes()
            vt=scalar_norms(tail_values)[0]
            codes=np.r_[np.frombuffer(norm,"<u2"),vt]
            # Weight code uses the published uint16 exponent/significand convention.
            weights=[0 if int(c)==65535 else (128+int(c)%128)<<(int(c)//128) for c in codes]
            unit=max(gcd(*weights),1)
            nw=np.array([x//unit for x in weights],dtype="i8")
        else:
            norm=b""
            nw=np.zeros(n,dtype="i8")
        for h in (0,1):
            ranked=np.lexsort((np.arange(p),-dots[:p,h]))
            z=stats(tail,lo[:,h],nw)
            u=sum(map(int,hi[:p,h]))
            us=int(hi[:p,h].astype(object) @ nw[:p].astype(object))
            taken=0
            while not pass_test(kind,z,u,us):
                i=int(ranked[taken])
                taken+=1
                u-=int(hi[i,h])
                us-=int(hi[i,h])*int(nw[i])
                z.add(lo[i,h],nw[i])
            ids=np.r_[ranked[:taken],tail]
            words=issued(port[ids],lo[ids,h])
            outputs.append({"retained_ID_order_sha256":ids_digest(ids),"FP32_sha256":sha(words.tobytes())})
    finally:
        port.io.close()
        ExpFloors.factor.cache_clear()
    return {"criterion":kind,"key_storage":label,"cold_K_sources":keybill["sources"],"key_sha256":sha(original),
            "norm_B":len(norm),"paid_V_rows":len(port.fetched),"V_IDs":ids_digest(sorted(port.fetched)),"heads":outputs,
            "cold_B":keybill["cold_K_B"]+len(norm)+256*len(port.fetched)}


def run(layer,digest):
    a=arrays(manifest(digest),layer)
    reference=read(HERE/f"decisions-{layer:02}.json")
    backing=read(HERE/f"backing-{layer:02}.json")
    out=[]
    with tempfile.TemporaryDirectory(prefix="li-k-decode-port-review-") as tmp:
        work=Path(tmp)
        enc=prior.Layouts(work)
        kernel=screen.Kernel()
        prepare(work,a,backing,enc,(31*128,127*128))
        for j,pos in enumerate(POSITIONS):
            n=pos+1
            query=a["query_words"][j].copy()
            for name,field in (("K","key_words"),("V","value_words")):
                (work/f"causal_{name}").write_bytes(a[field][:n].tobytes())
            ordinary,baselines=[],[]
            for kind in KINDS:
                for arm in ARMS:
                    rc=compact(work,layer,n,query,kind,arm,kernel)
                    independent=next(z for z in reference["calls"][j]["compact"] if (z["criterion"],z["arm"])==(kind,arm))
                    assert rc["sources"]==independent["charged_sources"]
                    assert rc["paid_IDs"]=={"K":independent["bought_K_ID_sha256"],"V":independent["retained_ID_union_sha256"]}
                    assert rc["FP32_sha256"]==[h["FP32_sha256"] for h in independent["head_results"]]
                    ordinary.append(rc)
                re=eager(work,n,query,kind)
                direct=reference["calls"][j]["controls"][kind]
                assert re["K_IDs"]==direct["eager"]["K_IDs"] and re["V_IDs"]==direct["eager"]["V_IDs"]
                assert re["cold_B"]==direct["eager"]["cold_B"] and re["FP32_sha256"]==[h["FP32_sha256"] for h in direct["eager"]["heads"]]
                baselines.append({"method":"fine_eager",**re})
                for label in ("append_complete_blocks","append_frozen_pool"):
                    rf=full(work,n,query,kind,label,enc)
                    known=backing["calls"][j][label]
                    assert rf["key_sha256"]==known["decoded_K_sha256"] and rf["cold_K_sources"]==known["sources"]
                    assert rf["V_IDs"]==direct["full"]["V_IDs"] and rf["paid_V_rows"]==direct["full"]["V_rows"]
                    assert [h["FP32_sha256"] for h in rf["heads"]]==[h["FP32_sha256"] for h in direct["full"]["heads"]]
                    assert [h["retained_ID_order_sha256"] for h in rf["heads"]]==[h["order"] for h in direct["full"]["heads"]]
                    baselines.append({"method":label,**rf})
            out.append({"position":pos,"compact":ordinary,"controls":baselines})
            gc.collect()
            print(f"Layer {layer}, {n}: fresh file ports for all six compact, both eager, four append calls",flush=True)
    return {"layer":layer,"capture_manifest_sha256":digest,"calls":out,
            "fine_format_constant":"nibbles","original_value_or_key_rows_are_reopened_between_every_call":True}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=(0,13,27))
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    write(a.output or HERE/f"isolation-{a.layer:02}.json",run(a.layer,a.manifest_sha256))
