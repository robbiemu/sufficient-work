"""Independent tournament-tree eager/lazy replay of the full deterministic query."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from common import (BLOCK, DIM, LINE, ROW, SUBJECT, T, Port, Source, Tickets, decode, digest,
                    dumps, grid, ids_hash, integer_dot, read_layer, unpack)
from nested import Online, Read
from packet import PacketWriter
from probability import S_CODES, ValueObserver, weight_bounds
from static import issue, stop_test


class Winner:
    """Tournament of (-upper_cap, original_ID), supporting single-leaf updates."""
    def __init__(self,high):
        n=len(high)
        self.size=1<<((n-1).bit_length())
        self.gone=(T+1,n)
        self.nodes=[self.gone]*(2*self.size)
        self.nodes[self.size:self.size+n]=[(-int(x),i) for i,x in enumerate(high)]
        for k in range(self.size-1,0,-1):
            self.nodes[k]=min(self.nodes[2*k],self.nodes[2*k+1])

    def change(self,i,key=None):
        k=i+self.size
        self.nodes[k]=self.gone if key is None else (-key,i)
        k//=2
        while k:
            v=min(self.nodes[2*k],self.nodes[2*k+1])
            if self.nodes[k]==v:
                break
            self.nodes[k]=v;k//=2


def min_descendants(r):
    qpos,qneg=np.maximum(r.q,0),np.minimum(r.q,0)
    scores=np.empty_like(r.upper)
    for b,(end,high) in enumerate(r.fields):
        mn,mx=end
        c=unpack(high,2,BLOCK).astype(np.int64)
        # At positive q minimize the fine cell's upper face; at negative q maximize its lower face.
        plus=16*mn+(4*c+1)*(mx-mn)
        negative=16*mn+(4*c+3)*(mx-mn)
        scores[b*BLOCK:(b+1)*BLOCK]=-(-(integer_dot(plus,qpos)+integer_dot(negative,qneg))//16)
    return scores


def head_walk(r,num,h,m,prior_max,kind,norm,expected_fine):
    n,p=r.s.n,r.pool
    tail=list(range(p,n))
    scorelo=min_descendants(r)
    for page in r.paid:
        sl=slice(4*page,4*page+4)
        scorelo[sl]=r.upper[sl]
    assert np.all(scorelo<=expected_fine) and np.all(r.upper>=expected_fine)
    def caps(rows):
        return np.minimum(T,num.floors(rows[:,h:h+1],m[h:h+1])[:,0]+1)
    low,high=caps(scorelo),caps(r.upper)
    for i in prior_max:
        if i<p:
            true=min(T,num.point(int(m[h])-int(r.dots[i][h]))[0]+1)
            low[i]=high[i]=true
    win=Winner(high)
    remaining=set(range(p))
    choices=sorted(range(p//4),key=lambda j:(-sum(int(high[i])-int(low[i]) for i in range(4*j,4*j+4)),j))
    cursor=0
    weights=[num.point(int(m[h])-int(r.dots[i][h]))[0] for i in tail]
    a=sum(weights);rounding=sum(x<T for x in weights)
    ulo,uhi=sum(map(int,low)),sum(map(int,high))
    wl=wh=wr=s1=s2=0
    if norm is not None:
        s1=sum(w*norm[i] for i,w in zip(tail,weights));s2=sum(w*norm[i]**2 for i,w in zip(tail,weights))
        wr=sum((w<T)*norm[i] for i,w in zip(tail,weights))
        wl=sum(int(v)*s for v,s in zip(low,norm[:p]));wh=sum(int(v)*s for v,s in zip(high,norm[:p]))
    ambiguous=rank=0;kept=[]
    def tighten(j):
        nonlocal ulo,uhi,wl,wh
        assert j not in r.paid
        r.page(j)
        for i in range(4*j,4*j+4):
            if i in prior_max:
                x=int(high[i])
            else:
                x=min(T,num.point(int(m[h])-int(r.upper[i,h]))[0]+1)
            assert low[i]<=x<=high[i]
            if i in remaining:
                a0,a1=x-int(low[i]),x-int(high[i])
                ulo+=a0;uhi+=a1
                if norm is not None:
                    wl+=a0*norm[i];wh+=a1*norm[i]
                win.change(i,x)
            low[i]=high[i]=x
    while True:
        if stop_test(kind,a,uhi,rounding,wh,wr,s1,s2):
            break
        if stop_test(kind,a,ulo,rounding,wl,wr,s1,s2):
            while choices[cursor] in r.paid:
                cursor+=1
            j=choices[cursor];cursor+=1
            assert any(low[i]<high[i] for i in range(4*j,4*j+4))
            tighten(j);ambiguous+=1
            continue
        _,i=win.nodes[1]
        if low[i]!=high[i]:
            tighten(i//4);rank+=1
            continue
        remaining.remove(i);win.change(i)
        dots=r.key(i);r.s.values([i])
        w=num.point(int(m[h])-int(dots[h]))[0];err=int(w<T)
        cap=int(high[i]);assert w+err<=cap
        kept.append(i);weights.append(w)
        a+=w;rounding+=err;ulo-=cap;uhi-=cap
        if norm is not None:
            s=norm[i];wl-=cap*s;wh-=cap*s;wr+=err*s;s1+=w*s;s2+=w*s*s
    ordered=kept+tail
    outf=issue(r.s.values(ordered),weights[len(tail):]+weights[:len(tail)])
    out={"pool_retained":len(kept),"retained_order_sha256":ids_hash(ordered),"FP32_sha256":digest(outf.tobytes()),
         "eager_unopened_cap_lower_ticks":ulo,"sound_unopened_mass_upper_ticks":uhi,
         "retained_weight_floor_ticks":a,"retained_rounding_error_upper_ticks":rounding,
         "uncertain_stop_line_reads":ambiguous,"next_row_order_line_reads":rank}
    if norm is not None:
        out.update({"unopened_cap_norm_product_upper":wh,"retained_error_norm_product_upper":wr,
                    "retained_lower_norm_product":s1,"retained_lower_squared_norm_product":s2})
    return ordered,outf,out


def run(layer):
    old=json.loads((SUBJECT/f"adaptive-{layer:02}.json").read_text())["result"]
    data=read_layer(layer)
    online=Online();packed=PacketWriter();norm_blocks=[];groups=[]
    for j,pos in enumerate(data["query_positions"]):
        n=int(pos)+1
        k,v=data["key_words"][:n],data["value_words"][:n]
        while online.n<n:
            online.append(k[online.n].astype("<u2").tobytes())
            if len(online.seals)>packed.blocks:
                start=packed.blocks*BLOCK
                packed.append_block(online.seals[-1])
                norm_blocks.append(ValueObserver(v[start:start+BLOCK]).wire)
        p=packed.blocks*BLOCK;prev=old["calls"][j]
        layout,best=packed.check(online,prev["writer"])
        normwire=b"".join(norm_blocks)
        assert len(normwire)==2*p==prev["optional_norm_resident_and_publish_B"]
        assert p*ROW==prev["optional_norm_original_value_refetch_B"]
        qwords=data["query_words"][j];qg=grid(qwords);q=decode(qwords,qg)
        vobs=ValueObserver(v)
        assert normwire==vobs.codes[:p].tobytes()
        dataout={"rows":n,"pool":p,"criteria":{}}
        num=audits=None
        for kind in ("mass_1_over_40","RMS_mass","RMS_value"):
            variants={}
            for name in ("eager","lazy"):
                r=Read(packed.port(online.headers[-1]),Source(k.astype("<u2").tobytes(),v.astype("<u2").tobytes(),n),q,name=="eager")
                m=r.max_search();maxseen=set(r.dots)
                if name=="eager":
                    target_fine=r.upper.copy()
                if num is None:
                    num=Tickets(qg+r.e)
                    dense=integer_dot(decode(k,r.e),q)
                    lo,hi=weight_bounds(num,dense,m)
                    audits=[vobs.dense_audit(lo[:,h],hi[:,h]) for h in range(2)]
                    floors=num.floors(dense,m)
                    assert np.array_equal(m,dense.max(axis=0))
                tail=r.s.values(range(p,n))
                norms=None;normB=0
                if kind=="RMS_value":
                    port=Port(normwire)
                    codes=np.frombuffer(port.read(0,len(normwire)),"<u2")
                    n_tail=ValueObserver(np.frombuffer(tail,"<u2").reshape(n-p,DIM)).norm
                    norms=np.concatenate((np.array([0 if c==65535 else S_CODES[c] for c in codes],dtype=object),n_tail))
                    normB=port.charged
                pub=prev["criteria"][kind][name]
                details=[]
                for h in range(2):
                    ids,word,stats=head_walk(r,num,h,m,maxseen,kind,norms,target_fine)
                    for key,val in stats.items():
                        assert val==pub["heads"][h][key],(layer,n,kind,name,h,key,val,pub["heads"][h][key])
                    chosen=set(ids)
                    u=sum(int(floors[i,h]) for i in range(n) if i not in chosen)
                    unext=sum(min(T,int(floors[i,h])+1) for i in range(n) if i not in chosen)
                    assert [u,unext]==pub["heads"][h]["dense_true_omitted_mass_tick_sums"]
                    sel=sum(int(floors[i,h]) for i in ids)
                    selhi=sum(min(T,int(floors[i,h])+1) for i in ids)
                    assert [sel,selhi]==pub["heads"][h]["dense_retained_tick_sums"]
                    if kind=="mass_1_over_40":
                        assert 39*unext<=sel
                    err=audits[h].ceiling(word,require_target=kind.startswith("RMS"))
                    assert err<=10000*pub["heads"][h]["dense_original_RMS_error_upper_times_1e8"]
                    details.append({"rows_retained":len(ids),"original_ID_sha256":ids_hash(ids),"FP32_sha256":digest(word.tobytes()),
                                    "RMS_error_upper_times_1e12":err,"ordinary_mass_upper":float(Fraction(unext,sel+unext)),
                                    "ambiguous_stop_low_lines":stats["uncertain_stop_line_reads"],
                                    "next_ID_low_lines":stats["next_row_order_line_reads"]})
                keyside=normB+r.index.charged+r.s.k.charged
                charge=keyside+r.s.v.charged
                checking={"original_keys_after_max":len(maxseen),"original_key_rows":len(r.dots),"original_value_rows":len(r.s.bought_v),
                          "original_K_B":r.s.k.charged,"original_V_B":r.s.v.charged,"value_norm_metadata_B":normB,
                          "source_key_ID_sha256":ids_hash(sorted(r.dots)),"source_value_ID_sha256":ids_hash(sorted(r.s.bought_v)),
                          "all_low_lines":p//4,"bought_low_lines":len(r.paid),"score_index_B":r.index.charged,
                          "all_gate_metadata_plus_original_K_B":keyside,"cold_index_and_original_KV_B":charge,
                          "fixed_query_input_B":qwords.nbytes,"fixed_FP32_output_B":2*DIM*4}
                for key,actual in checking.items():
                    assert actual==pub[key],(key,actual,pub[key])
                result={"source_index_B":charge,"key_side_B":keyside,"K_B":r.s.k.charged,"V_B":r.s.v.charged,
                        "norm_B":normB,"index_B":r.index.charged,"low_pages":len(r.paid),"total_pages":p//4,
                        "physical_body_line_sha256":ids_hash(sorted(r.index.body.lines)),"heads":details}
                if name=="eager":
                    result["global_eager_B"]=charge-r.index.charged+best
                    assert result["global_eager_B"]==pub["best_global_eager_index_and_KV_B"]
                variants[name]=result
            eager,lazy=variants["eager"],variants["lazy"]
            for h in range(2):
                for field in ("original_ID_sha256","FP32_sha256"):
                    assert eager["heads"][h][field]==lazy["heads"][h][field]
            dataout["criteria"][kind]=variants
        groups.append(dataout)
    return {"layer":layer,"calls":groups}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    dumps(a.output,run(a.layer))
