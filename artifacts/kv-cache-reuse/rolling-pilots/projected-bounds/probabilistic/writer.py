"""An actual append-run, single-probe Gaussian-signature posting writer and lookup."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


TABLES, BITS, LINE, ROW = 64, 12, 128, 256
SEED = 0xAAA37802
FLAGS=np.left_shift(np.uint16(1),np.arange(BITS,dtype=np.uint16))


def sig(dot):
    return np.sum((dot>=0).astype(np.uint16)*FLAGS,axis=-1,dtype=np.uint16)


def write_run(keys,base,center,planes):
    delta=keys-center
    n=len(keys)
    assert n<=2**16 and n%128==0
    r2=np.einsum("nd,nd->n",delta,delta)
    # The diagnostic supports radii through 60 in 4-unit L2 bins.
    bins=np.ceil(np.sqrt(r2)/4.).astype(np.uint16)
    assert np.all(bins<16), "need overflow spill handling outside this replay"
    radii=4.*bins.astype(float)
    assert np.all(radii*radii>=r2)
    lift=np.column_stack((delta,np.sqrt(radii*radii-r2)))
    runs=[]
    local=np.arange(n,dtype=np.uint32)
    for plane in planes:
        code=(bins<<BITS)|sig(lift@plane)
        records=np.sort((code.astype(np.uint32)<<16)|local,kind="stable")
        runs.append(records)
    return dict(base=base,n=n,bins=np.unique(bins).tolist(),data=runs)


def locate(records,value,touched,lane):
    lo,hi=0,len(records)
    while lo<hi:
        i=(lo+hi)//2
        touched.add((lane,i//32))
        if int(records[i])<value:
            lo=i+1
        else:
            hi=i
    return lo


def lookup(runs,center,q,cut,query_sigs):
    touched=set()
    candidates=[set() for _ in q]
    for ri,run in enumerate(runs):
        for h in range(len(q)):
            norms=np.linalg.norm(q[h])
            for b in run["bins"]:
                if (q[h]@center+4.*b*norms)/math.sqrt(128)<cut[h]-1e-10:
                    continue
                for lt in range(len(query_sigs)):
                    lane=(ri,lt)
                    records=run["data"][lt]
                    code=(b<<BITS)|int(query_sigs[lt,h])
                    lo=locate(records,code<<16,touched,lane)
                    hi=locate(records,(code+1)<<16,touched,lane)
                    for line in range(lo//32,(hi+31)//32) if hi>lo else ():
                        touched.add((lane,line))
                    candidates[h].update((run["base"]+(records[lo:hi]&0xffff)).tolist())
    return candidates,len(touched)*LINE+1024+LINE*(1+len(runs))


def main():
    p=argparse.ArgumentParser()
    for arg in ("geom","split","out"):
        p.add_argument(arg,type=Path)
    args=p.parse_args()
    schedule=json.loads(args.split.read_text())["results"]
    with np.load(args.geom/"g383.npz",allow_pickle=False) as z:
        key=z["keys"]
    center=key[:4096].mean(0)
    planes=np.random.Generator(np.random.Philox(SEED)).normal(size=(TABLES,129,BITS))
    runs=[]
    ends=[65024,65152,65280,65408]
    results=[]
    for start,stop in zip([0]+ends[:-1],ends):
        runs.append(write_run(key[start:stop],start,center,planes))
        if stop not in (ends[0],ends[-1]):
            continue
        off=0 if stop==ends[0] else 383
        with np.load(args.geom/f"g{off}.npz",allow_pickle=False) as z:
            q,sc,ma,tail,j = (z[nm] for nm in ("q","unshifted","maxima","tail","stops"))
        signs=sig(np.stack([q@plane[:128] for plane in planes]))
        matched=next(x for x in schedule if x["offset"]==off)["min_expected"]
        cuts=[("pivot",ma),("tau",ma-j*math.log(2)/4),("hybrid",np.asarray(matched["per_head_logit_cutoff"])),
              ("audit18",ma-18*math.log(2))]
        rows=[]
        for tgt,cut in cuts:
            heads,idxbytes=lookup(runs,center,q,cut,signs)
            union=set().union(*heads)
            truth=sc>=cut[:,None]
            if tgt=="hybrid":
                truth=sc>cut[:,None]+1e-10
                assert truth.sum(1).tolist()==matched["per_head_above_cutoff"]
            mask=np.array([np.isin(np.arange(stop),list(x)) for x in heads])
            u=np.isin(np.arange(stop),list(union))
            rows.append(dict(target=tgt,exact_per_head=truth.sum(1).tolist(),missed_own_head=(truth&~mask).sum(1).tolist(),
                             missed_after_shared_row_bank=(truth&~u).sum(1).tolist(),potential_sealed_union=len(union),
                             table_read_B=idxbytes,paid_K_with_raw_candidates_B=idxbytes+(len(union)+int(tail))*ROW))
        records=[x for run in runs for x in run["data"]]
        sha=hashlib.sha256()
        for x in records:
            sha.update(x.astype("<u4",copy=False).tobytes())
        results.append(dict(offset=off,num_sealed=stop,runs=len(runs),K_backing_B=stop*ROW,
                            publication_index_B=sum(x.nbytes for x in records)+1024+LINE*(1+len(runs)),
                            added_record_write_B=(stop-start)*TABLES*4,added_header_B=LINE+(1024+LINE if start==0 else 0),
                            standalone_K_input_reread_B=(stop-start)*ROW,table_SHA256=sha.hexdigest(),rows=rows))
        print(off,results[-1]["publication_index_B"],rows,flush=True)
    with args.out.open("x") as f:
        json.dump(results,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
