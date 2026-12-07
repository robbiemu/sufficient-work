"""Development-only exact-weight, exact-spectral and paid-wire headroom."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import gzip
import json
from pathlib import Path
import sys

from replay import WORK, load, prepare
import numpy as np

DIM=TILE=128
HEADS=6
ETA=.049
LIMIT=.048
METADATA=640
DEVELOPMENT=("pg19-test-30312-32768","ruler-niah_multikey_1-seed-38-32768")
TOLERANCES=(.065,.08,.095,.12,.17)


def run(job):
    repo,captures,base_path,out_path,tolerances=job
    growing=load("growing_reader",repo/"artifacts/kv-cache-reuse/growing-layer13/replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(repo/"artifacts/kv-cache-reuse/growing-layer13"))
    import hybrid_engine as e
    from growing_wire import Values

    with gzip.open(base_path,"rt") as f:
        base=json.load(f)
    source=base["source"]
    name=f"layer_{source['layer']:02d}.npz"
    with np.load(captures/source["id"]/name,allow_pickle=False) as data:
        k,v,q=(data[key] for key in ("k","v","q"))
    result={"source":source,"tolerances":list(tolerances),"rows":[],"publication":[]}
    for group in (0,1):
        control=[r for r in base["rows"] if r["group"]==group]
        kk,vv,qq=(e.decode(x) for x in (k[:,group],v[:,group],q[:,group*HEADS:(group+1)*HEADS]))
        max_pool=max(r["sealed"] for r in control)
        rows_high=vv[:max_pool].reshape(-1,TILE,DIM)
        energy=np.einsum("tdr,tdr->td",rows_high,rows_high)
        exact=Values(ETA)
        exact.append(v[:max_pool,group])
        fine_bytes=np.diff(exact.entries)
        caches={}
        for eta in tolerances:
            tape=Values(eta)
            coded,_=tape.append(v[:max_pool,group])
            coded=coded.reshape(-1,TILE,DIM)
            err=rows_high-coded
            center=e.decode(e.words(err.mean(1).astype("f4"))).astype("f8")
            # Use true real-arithmetic mean to avoid conflating geometry with physical rounding.
            center_exact=err.mean(1)
            residual=err-center_exact[:,None,:]
            gram=residual.transpose(0,2,1)@residual
            spectral=np.sqrt(np.maximum(0.,np.linalg.eigvalsh(gram)[:,-1]))
            coarse_bytes=np.diff(tape.entries)
            gain=fine_bytes-coarse_bytes
            # u64 offsets alongside aligned coarse value records.
            candidate=gain>METADATA
            caches[eta]=(residual,spectral,gain,candidate,coarse_bytes)
            counts=dict(group=group,eta=eta,eligible=int(candidate.sum()),pages=len(candidate),
                        total_physical_gain_B_if_selected=int(gain[candidate].sum()),
                        paid_extra_persistent_B=int((coarse_bytes[candidate]+METADATA).sum())+e.align(32+8*(len(candidate)+1)))
            result["publication"].append(counts)
        for row in control:
            # Use the frozen selection positions from the baseline screen.
            offset,n,pool=row["offset"],row["rows"],row["sealed"]
            pages=pool//TILE
            qh=qq[offset]
            scores=qh@kk[:n].T / np.sqrt(DIM)
            w=np.exp(scores-scores.max(1,keepdims=True)); w/=w.sum(1,keepdims=True)
            within=w[:,:pool].reshape(HEADS,pages,TILE)
            mass=within.sum(-1)
            weight_sd=np.linalg.norm(within-mass[:,:,None]/TILE,axis=2)
            qweight=np.einsum("htr,tr->ht",within,energy[:pages])
            local_scale=np.sqrt(mass*qweight)
            values=row["arms"]["complete_0.049"]["bill"]["value_read"]
            assert values==int(fine_bytes[:pages].sum())+e.align(32+8*(pages+1))+256*(n-pool)
            outcome={"group":group,"offset":offset,"phase":row["phase"],"rows":n,"cases":{}}
            for eta,(residual,sigma,gain,candidate,coarse) in caches.items():
                ortho=np.einsum("htr,trd->htd",within,residual[:pages])
                realized=np.linalg.norm(ortho,axis=2)
                good_actual=np.all(realized<=LIMIT*local_scale,axis=0)
                good_spectral=np.all(sigma[None,:pages]*weight_sd<=LIMIT*local_scale,axis=0)
                assert np.all(~good_spectral | good_actual)
                relevant=candidate[:pages]
                paid_record_delta=-(gain[:pages][good_spectral&relevant].sum())+METADATA*int(relevant.sum())+e.align(32+8*(pages+1))
                try_publish=max(0,((pool-TILE) if row["phase"]=="seal" else 0))//TILE
                caps=coarse[:pages][relevant].sum() + METADATA*int(relevant.sum())+e.align(32+8*(pages+1))
                receipt=dict(
                    eligible=int(relevant.sum()),certified=int((good_spectral&relevant).sum()),
                    oracle_actual_value_B_saved=int(gain[:pages][good_actual&(gain[:pages]>0)].sum()),
                    oracle_spectral_value_B_saved=int(gain[:pages][good_spectral&(gain[:pages]>0)].sum()),
                    estimated_paid_warm_delta_B=int(paid_record_delta),
                    max_optional_capacity_B=int(caps),
                )
                outcome["cases"][str(eta)]=receipt
            result["rows"].append(outcome)
    (out_path/base_path.name).write_bytes(gzip.compress((json.dumps(result,separators=(",",":"))+"\n").encode(),mtime=0))
    return source



def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","captures","base","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--case",action="append")
    ap.add_argument("--tolerance",type=float,action="append")
    ap.add_argument("--jobs",type=int,default=8)
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    prepare(args.repo)
    cases=args.case or DEVELOPMENT
    indexed=[p for p in sorted(args.base.glob("*.json.gz")) if p.name.rsplit("-L",1)[0] in cases]
    assert indexed
    jobs=[(args.repo,args.captures,p,args.out,args.tolerance or TOLERANCES) for p in indexed]
    with ProcessPoolExecutor(max_workers=args.jobs) as workers:
        pending=[workers.submit(run,j) for j in jobs]
        for f in as_completed(pending):
            r=f.result()
            print(r["id"],r["layer"],flush=True)


if __name__=="__main__":
    main()
