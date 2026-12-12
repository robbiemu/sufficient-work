"""A standalone unweighted, cap-only cold run with separate K and V stores."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from arithmetic import D, ROW, T, ExpFloors, digest, grid, decode, ids_digest, issued, upward
from reader import KeyPort, open_stage
from types import SimpleNamespace


def isolated(capture,receipts,layer,n,bins,per_key,marked):
    j=[4097,4098,16385,16386].index(n)
    with np.load(capture/f"layer-{layer:02}.npz",allow_pickle=False) as z:
        kw=z["key_words"][:n]
        vw=z["value_words"][:n]
        qw=z["query_words"][j]
    ke,qe=grid(kw),grid(qw)
    q=decode(qw,qe)
    p=((n-64)//128)*128
    # Only the standard min/span/fine cell IDs exist in this writer.
    blocks=[]
    for g in range(0,p,D):
        v=decode(kw[g:g+D],ke)
        lo=v.min(0)
        span=v.max(0)-lo
        blocks.append(SimpleNamespace(lo=lo,span=span,code=np.minimum(15,16*(v-lo)//np.maximum(1,span))))
    oracle=ExpFloors(ke+qe)
    st=open_stage(blocks,bins,KeyPort(kw,ke,q),oracle,layer,n,marked)
    src=st.source
    lower=st.floor.copy()
    seed=st.seed
    rem=st.rank
    # The mass-only operator sees no values until after choosing both outputs.
    pending=set((0,1))
    chosen={}
    stops={}
    seed_a=[sum(map(int,lower[seed,h])) for h in range(2)]
    total=[sum(map(int,lower[src.seen,h])) for h in range(2)]
    capsum=[sum(map(int,st.cap[rem,h])) for h in range(2)]
    offseed=np.setdiff1d(np.flatnonzero(src.seen),seed)
    off=[sum(int(l)+int(l<T) for l in lower[offseed,h]) for h in range(2)]
    points=range(len(rem)+1) if per_key else sorted({0,len(rem),*(min(len(rem),upward(p,d)) for d in (2,4,8,16,32,64,128,256))})
    prev=0
    for count in points:
        more=rem[prev:count]
        src.read(more)
        for h in list(pending):
            if len(more):
                l=oracle.ticks(int(st.maximum[h]),src.dots[more,h])
                lower[more,h]=l
                capsum[h]-=sum(map(int,st.cap[more,h]))
                total[h]+=sum(map(int,l))
                off[h]+=sum(int(w)+int(w<T) for w in l)
            a=seed_a[h]
            u=capsum[h]+off[h]
            if 39*u<=a and a>0:
                chosen[h]=seed
            elif 39*capsum[h]<=total[h] and total[h]>0:
                extra=np.setdiff1d(np.flatnonzero(src.seen),seed)
                order=extra[np.lexsort((extra,-src.dots[extra,h]))]
                for j0,i in enumerate(order,start=1):
                    w=int(lower[i,h])
                    a+=w
                    u-=w+int(w<T)
                    if 39*u<=a and a>0:
                        chosen[h]=np.r_[seed,order[:j0]]
                        break
                assert h in chosen
            if h in chosen:
                stops[h]=count
                pending.remove(h)
        prev=count
        if not pending:
            break
    assert not pending
    selected=sorted(set(chosen[0])|set(chosen[1]))
    # This is the sole original-V access, addressed only by the final shared set.
    returned_rows=vw[selected].copy()
    if per_key:
        file=json.loads((receipts/f"incremental-{layer:02}.json").read_text())
        sub=next(x for x in file["calls"][j]["modes"] if x["mark_stage"]==marked)["results"]["cap"]["mass_1_over_40"]
    else:
        file=json.loads((receipts/f"receipt-{layer:02}.json").read_text())
        sub=next(x for x in file["calls"][j]["arms"] if x["cells"]==bins)["closures"]["mass_1_over_40"]["cap"]
    assert ids_digest(np.flatnonzero(src.seen))==sub["bought_K_ID_sha256"]
    assert ids_digest(selected)==sub["bought_V_ID_sha256"]
    for h in (0,1):
        ids=chosen[h]
        words=issued(returned_rows[np.searchsorted(selected,ids)],lower[ids,h])
        assert stops[h]==sub["heads"][h]["additional_K_probes"] and digest(words.tobytes())==sub["heads"][h]["FP32_sha256"]
    return {"rows":n,"layer":layer,"cells":bins,"per_key":per_key,"marked":marked,
            "original_K_cold_bytes":int(src.seen.sum())*ROW,"original_V_cold_bytes":len(selected)*ROW,
            "moment_or_norm_field_bytes":0,"tape_B":st.tape_B,"probes_per_head":[stops[h] for h in (0,1)]}


if __name__=="__main__":
    out={}
    for panel,capture,receipt in (("alice","../../native-screen/capture","../../aggregate-mass"),
                                  ("code","../../aggregate-native/capture","../../aggregate-native/results")):
        out[panel]=[isolated(Path(capture),Path(receipt),27,16385,b,pk,m)
                    for b,pk,m in ((4,False,True),(16,False,True),(16,True,True),(16,True,False))]
    print(json.dumps(out,indent=2,sort_keys=True))
