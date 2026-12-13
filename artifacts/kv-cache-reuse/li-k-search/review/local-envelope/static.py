"""Actual single-criterion traces of static cells, shared finite marks and original FP32 words."""
import argparse
import copy
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from common import (DIM, LINE, ROW, SUBJECT, T, Port, Source, Tickets, decode, digest, dumps,
                    grid, ids_hash, integer_dot, read_layer, tape)
from nested import codec, copied_port
from probability import POW_SCALE, S_CODES, ValueObserver, fp_nearest, in_published, occupancy, weight_bounds
from static_wire import decode_bounds, subject_digest, wire_set


def copy_source(source):
    out=copy.copy(source)
    out.k,out.v=copied_port(source.k),copied_port(source.v)
    out.seen,out.bought_v=dict(source.seen),dict(source.bought_v)
    return out


class Read:
    def __init__(self,source,q,fields,dot):
        self.s,self.q,self.dot=source,q,dot
        self.p=(source.n-64)//128*128
        self.tail=list(range(self.p,source.n))
        tail_words=self.s.tail(self.p)
        if fields is None:
            self.e=min(grid(tail_words),dot.pool_grid)
            self.index=Port(b"")
            for i in range(self.p):
                self.s.row(i)
            self.actual={i:dot(self.e,w.tobytes()) for i,w in self.s.seen.items()}
            self.upper=np.stack([self.actual[i] for i in range(self.p)])
        else:
            self.upper,self.e,self.index=decode_bounds(fields,q,grid(tail_words))
            self.actual={i:dot(self.e,w.tobytes()) for i,w in self.s.seen.items()}
        self.openings=[]
        for h in range(len(q)):
            m=max(int(a[h]) for a in self.actual.values())
            candidates=sorted((i for i in range(self.p) if i not in self.actual),
                              key=lambda i:(-int(self.upper[i,h]),i))
            order=[]
            for i in candidates:
                if self.upper[i,h]<=m:
                    break
                m=max(m,int(self.get(i)[h]));order.append(i)
            self.openings.append(order)
        self.maximum=np.array([max(int(a[h]) for a in self.actual.values()) for h in range(len(q))])
        self.effective=np.empty((source.n,len(q)),dtype=np.int64)
        self.effective[:self.p]=self.upper
        for i,v in self.actual.items():
            self.effective[i]=v

    def get(self,i):
        if i not in self.actual:
            self.actual[i]=self.dot(self.e,self.s.row(i).tobytes())
        return self.actual[i]

    def fork(self):
        out=copy.copy(self)
        out.s=copy_source(self.s)
        out.actual=dict(self.actual)
        return out


def mark_trace(base,num,cap,true,marks,tau,old):
    r=base.fork();p=r.p
    proposals=np.flatnonzero((cap[:p].max(axis=1)//tau)>=marks)
    hits=[[],[]]
    exact=cap.copy()
    for i in map(int,proposals):
        original=r.get(i)
        for h in range(2):
            exact[i,h]=num.point(int(r.maximum[h])-int(original[h]))[0]
            if marks[i]<=exact[i,h]//tau:
                hits[h].append(i)
    for h in range(2):
        assert hits[h]==np.flatnonzero(marks<=true[:p,h]//tau).tolist()
    retained=sorted(set(r.tail).union(*hits))
    words=r.s.values(retained)
    value_ids=set(retained)
    for h in range(2):
        inc=sum(int(exact[i,h]) for i in retained)
        miss=sum(min(T,int(x)+1) for i,x in enumerate(exact[:,h]) if i not in value_ids)
        assert (miss,inc,39*miss<=inc)==tuple(old["shared_retained_missing_mass"][h][x] for x in (
            "unopened_upper_ticks","retained_lower_ticks","passes_one_fortieth"))
    compare={"threshold":tau,"pool_proposals":len(proposals),"extra_original_keys":len(r.actual)-len(base.actual),
             "bought_original_keys":len(r.actual),"bought_original_values":len(retained),
             "pool_hits_by_head":[len(x) for x in hits],"distinct_pool_hits":len(retained)-len(r.tail),
             "ID_sha256_by_head":[ids_hash(x) for x in hits],"value_words_sha256":digest(words),
             "exact_original_dot_sha256_by_head":[digest(np.array([r.actual[i][h] for i in ids],dtype="<i8").tobytes())
                                                 for h,ids in enumerate(hits)],
             "source_index_B":r.index.charged+r.s.k.charged+r.s.v.charged}
    for key,val in compare.items():
        assert val==old[key],(key,val,old[key])
    return compare["source_index_B"]


def expected(base,cap,true,tau):
    union=[int(max(x))//tau for x in true[:base.p]]
    prop=[int(max(x))//tau for x in cap[:base.p]]
    extra=sum(a for i,a in enumerate(prop) if i not in base.actual)
    fixed=base.index.charged+base.s.k.charged+ROW*len(base.tail)
    total=fixed*T+ROW*(sum(union)+extra)
    return (sum(union),sum(prop),extra,total)


def read_norms(wire,n):
    port=Port(wire)
    code=np.frombuffer(port.read(0,len(wire)),"<u2",count=n)
    return np.array([0 if c==65535 else S_CODES[int(c)] for c in code],dtype=object),port


def stop_test(kind, a, u, round_error, b=0, norm_error=0, s1=0, s2=0):
    if a<=0:
        return False
    if kind=="mass_1_over_40":
        return a>=39*u
    e=u+round_error
    if kind=="RMS_mass":
        return a>=512*e
    left=129*(a*(b+norm_error)+e*s1)
    return e<=a and s2>0 and (500*left)**2 <= 23**2*128**2*a**3*s2


def issue(wire,lo):
    words=np.frombuffer(wire,"<u2").reshape(len(lo),DIM)
    eg=grid(words)
    v=decode(words,eg)
    numerator=np.array(lo,dtype=object) @ v
    den=sum(lo) << max(0,-eg)
    return np.asarray([fp_nearest(int(t)<<max(0,eg),den) for t in numerator],dtype="<u4")


def closure(base,num,cap,kind,vobs,dense_audits,old=None,rank_dots=False,pool_norms=False):
    r=base.fork()
    size=0
    norm=None
    if kind=="RMS_value":
        if pool_norms:
            pooled,port=read_norms(vobs.codes[:r.p].tobytes(),r.p)
            tail=np.frombuffer(r.s.values(r.tail),"<u2").reshape(len(r.tail),DIM)
            norm=np.concatenate((pooled,ValueObserver(tail).norm))
        else:
            norm,port=read_norms(vobs.wire,r.s.n)
        size=port.charged
    heads=[]
    for h in range(len(r.q)):
        low=cap[:,h]
        high=np.minimum(T,low+1)
        ranking=r.effective[:r.p,h] if rank_dots else high[:r.p]
        order=sorted(range(r.p),key=lambda i:(-int(ranking[i]),i))
        retained=list(r.tail)
        weights=[int(low[i]) for i in retained]
        a=sum(weights)
        opened_error=sum(int(high[i])-int(low[i]) for i in retained)
        u=sum(map(int,high[:r.p]))
        b=se=s1=s2=0
        if norm is not None:
            s1=sum(w*norm[i] for i,w in zip(retained,weights))
            s2=sum(w*norm[i]**2 for i,w in zip(retained,weights))
            se=sum((int(high[i])-w)*norm[i] for i,w in zip(retained,weights))
            b=sum(int(high[i])*norm[i] for i in order)
        count=0
        while not stop_test(kind,a,u,opened_error,b,se,s1,s2):
            assert count<r.p
            i=order[count];count+=1
            row=r.get(i)
            w=num.point(int(r.maximum[h])-int(row[h]))[0]
            err=int(w<T)
            assert w+err<=int(high[i])
            retained.append(i);weights.append(w)
            a+=w;u-=int(high[i]);opened_error+=err
            if norm is not None:
                s=norm[i]
                b-=int(high[i])*s;se+=err*s;s1+=w*s;s2+=w*s*s
        # Subject digests order the chosen pool prefix first and the retained tail last.
        chosen=order[:count]+r.tail
        weights=weights[len(r.tail):]+weights[:len(r.tail)]
        wire=r.s.values(chosen)
        state={"new_pool_retained":count,"a_ticks":a,"unopened_upper_ticks":u,
               "full_error_upper_ticks":u+opened_error,"source_ID_sha256":ids_hash(chosen)}
        if norm is not None:
            state.update({"remaining_error_norm_product_units":b+se,"retained_lower_norm_sum_units":s1,
                          "retained_lower_norm_square_sum_units2":s2})
        rr=None
        if kind.startswith("RMS"):
            out=issue(wire,weights)
            state["FP32_word_sha256"]=digest(out.tobytes())
            rr=dense_audits[h].ceiling(out)
        if old:
            for key,val in state.items():
                assert val==old["heads"][h][key],(kind,key,val,old["heads"][h][key])
            if rr is not None:
                assert rr<=10000*old["heads"][h]["normalized_error_upper_times_1e8"]
        heads.append({"rows":count+len(r.tail),"pool_retained":count,"original_ID_sha256":ids_hash(chosen),
                      **({"FP32_sha256":state["FP32_word_sha256"],"RMS_error_upper_times_1e12":rr} if rr is not None else {})})
    bill=r.index.charged+r.s.k.charged+r.s.v.charged+size
    if old:
        assert (bill,len(r.actual),len(r.s.bought_v),size)==tuple(old[x] for x in (
            "source_index_B","raw_keys","raw_values","norm_B"))
    return {"index_B":r.index.charged,"norm_B":size,"K_B":r.s.k.charged,"V_B":r.s.v.charged,
            "K_ID_sha256":ids_hash(sorted(r.s.seen)),"V_ID_sha256":ids_hash(sorted(r.s.bought_v)),
            "source_index_B":bill,"heads":heads}


def scan_catalog(layer,ds):
    old=json.loads((SUBJECT/f"screen-{layer:02}.json").read_text())["layer_result"]
    close=json.loads((SUBJECT/f"closure-{layer:02}.json").read_text())["result"]
    prog=json.loads((SUBJECT/f"progressive-{layer:02}.json").read_text())["result"]
    index_by_pool={}
    calls=[]
    for j,pos in enumerate(ds["query_positions"]):
        n=int(pos)+1;p=(n-64)//128*128
        k,v=ds["key_words"][:n],ds["value_words"][:n]
        qwords=ds["query_words"][j];qg=grid(qwords);q=decode(qwords,qg)
        src=Source(k.astype("<u2").tobytes(),v.astype("<u2").tobytes(),n)
        @lru_cache(maxsize=None)
        def dp(eg,rawword):
            return integer_dot(decode(np.frombuffer(rawword,"<u2")[None],eg),q)[0]
        dp.pool_grid=grid(k[:p])
        if p not in index_by_pool:
            index_by_pool[p]=list(wire_set(k[:p]))
            controls=next(g["variants"] for g in prog["original_codec_controls"] if g["pool"]==p)
            for name,fields,permutation,axes in index_by_pool[p]:
                if not name.endswith("-cell"):
                    z=next(g for g in old["index_publications"] if g["name"]==name and g["pool"]==p)
                    assert subject_digest(fields)==z["sha256"]
                    assert {k:len(v) for k,v in fields.items()}==z["buffers_B"]
                    assert permutation==z["permutation_sha256"] and axes==z["internal_split_axes"]
                assert codec(b"".join(fields.values()))==controls[name]["whole_source_index"]
                if "row_codes" in fields:
                    assert codec(fields["row_codes"])==controls[name]["codes_only"]
        first,follow=old["calls"][j],close["calls"][j]
        marks,tape_B,_=tape(layer,n,p)
        assert tape_B==follow["external_packed_53bit_tape_B"]
        assert digest(marks.astype("<u8").tobytes())==follow["example_marks_sha256"]
        vo=ValueObserver(v)
        vo.check_extrema(first["value_extrema"])
        assert digest(vo.wire)==follow["value_norm_wire_sha256"] and len(vo.wire)==follow["value_norm_B"]
        group={"rows":n,"pool":p,"variants":{}}
        for name,fields,perm,axes in index_by_pool[p]:
            r=Read(copy_source(src),q,fields,dp)
            z=follow["variants"][name]
            assert subject_digest(fields)==z["wire_sha256"]
            assert r.index.charged==z["summary_B"] and len(r.actual)==z["original_keys_after_max"]
            for a,b in zip(r.openings,z["max_prep"]["per_head"]):
                assert len(a)==b["new_pool_keys"] and ids_hash(a)==b["opening_order_sha256"]
            if not group["variants"]:
                num=Tickets(qg+r.e)
                dense=integer_dot(decode(k,r.e),q)
                m=dense.max(axis=0)
                truth=num.floors(dense,m)
                wl,wh=weight_bounds(num,dense,m)
                vlo,vhi=occupancy(wl,wh,None,[vo.draws]*2,set())
                audits=[vo.dense_audit(wl[:,h],wh[:,h]) for h in range(2)]
                assert first["dot_unit_exponent_before_div_sqrt128"]==qg+r.e
                assert first["exact_raw_maxima"]==m.tolist()
                assert first["exact_weight_floor_ticks_per_head"]==[sum(map(int,c)) for c in truth.T]
            assert np.array_equal(r.maximum,m) and np.all(r.upper>=dense[:p])
            if j in (0,2):
                inspected,_,_=decode_bounds(fields,q,grid(k[p:]),all_words=k[:p])
                assert np.array_equal(inspected,r.upper)
            cap=num.floors(r.effective,m)
            assert np.all(cap>=truth)
            obill=z.get("expectations") if name.endswith("-cell") else first["variants"][name]["mark_bill"]
            out={"max_keys":len(r.actual),"max_original_ID_sha256":ids_hash(sorted(r.actual)),
                 "index_B":r.index.charged,"marks":[],"closure":{}}
            for t,tau in enumerate((1,8)):
                fixed=mark_trace(r,num,cap,truth,marks,tau,z["fixed_tape"][t])
                expected_fields=expected(r,cap,truth,tau)
                assert expected_fields==tuple(obill[t][key] for key in ("shared_hits_numerator","shared_proposals_numerator",
                        "additional_original_keys_numerator","expected_source_index_B_numerator"))
                out["marks"].append({"tau":tau,"fixed_B":fixed,"expected_B_numerator_over_T":expected_fields[-1]})
            if not name.endswith("-cell"):
                cat=first["variants"][name]["categorical_bill"]
                kl,kh=occupancy(wl,wh,np.minimum(T,cap+1),[vo.draws]*2,set(r.actual))
                in_published((kl,kh),cat["extra_original_key_occupancy_ticks"])
                in_published((vlo,vhi),cat["value_occupancy_ticks"])
                basebill=r.index.charged+r.s.k.charged+LINE
                clh=tuple(basebill*POW_SCALE+ROW*(v0+k0) for v0,k0 in ((vlo,kl),(vhi,kh)))
                in_published(clh,[cat["expected_source_index_B_lower_ticks"],cat["expected_source_index_B_upper_ticks"]])
                out["categorical_outward_B"]=[clh[0]//POW_SCALE,-(-clh[1]//POW_SCALE)]
            for kind in ("mass_1_over_40","RMS_mass","RMS_value"):
                out["closure"][kind]=closure(r,num,cap,kind,vo,audits,z["closure"][kind])
            group["variants"][name]=out
        # Additional matched budget: buy all exact K, sort original true weights, retain tail + values to the same gate.
        raw=Read(copy_source(src),q,None,dp)
        assert np.array_equal(raw.effective,dense)
        group["all_K_sorted_exact_scores_control"]={kind:closure(raw,num,truth,kind,vo,audits)
                                                   for kind in ("mass_1_over_40","RMS_mass","RMS_value")}
        calls.append(group)
    return {"layer":layer,"calls":calls}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    dumps(args.output,scan_catalog(args.layer,read_layer(args.layer)))
