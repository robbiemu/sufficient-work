"""Independent physical-length recost of the fixed 896 B two-level V frontier.

The intervals here are the parent's binary64 diagnostic. In particular this
does not replace the final outward arithmetic or physical sidecar replay.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import gzip
import json
from pathlib import Path
import sys

from replay import WORK, file_hash, load, prepare
import numpy as np

TILE, DIM, HEADS, ETA, SIDECAR = 128, 128, 6, .049, 896
GROUPS=(0,1)
MODES=("pilot_sign","signed_high_nibble","sign_magnitude_canonical_zero")


def align(n):
    return ((n+127)//128)*128


def directories(pages):
    original=align(32+8*(pages+1))
    nested=align(32+16*(pages+1))
    return original,nested


def recost_job(job):
    repo,capture,control,output=job
    packet=repo/"artifacts/kv-cache-reuse/growing-layer13"
    growing=load("nested_recost_growing",packet/"replay.py")
    growing.setup(WORK)
    sys.path.insert(0,str(packet))
    import hybrid_engine as e
    import greedy_baselines as value
    from growing_wire import Values

    with gzip.open(control,"rt") as stream:
        baseline=json.load(stream)
    source=baseline["source"]
    pt=source["id"]
    layer=source["layer"]
    name=f"layer_{layer:02d}.npz"
    raw_capture=capture/pt/name
    assert file_hash(raw_capture)==source["capture_npz_sha256"]
    with np.load(raw_capture,allow_pickle=False) as t:
        qword,kword,vword=(t[name] for name in ("q","k","v"))
    calls=[]
    for group in GROUPS:
        rows=[r for r in baseline["rows"] if r["group"]==group]
        q=e.decode(qword[:,HEADS*group:HEADS*(group+1)])
        k=e.decode(kword[:,group])
        v=e.decode(vword[:,group])
        pool_final=rows[-1]["sealed"]
        raw=v[:pool_final]
        complete=Values(ETA)
        vv, widths=complete.append(vword[:pool_final,group])
        raw_peak=np.abs(raw).max(1)
        coarse={mode:vv.copy() for mode in MODES}
        exact_sizes=align(32+((DIM//8)*widths.astype("i8")+4*(widths<16)).reshape(-1,TILE).sum(1))
        prefix_sizes=align(32+np.where(widths==16,2*DIM,DIM//2+4).reshape(-1,TILE).sum(1))
        low_width=np.where(widths==16,0,widths.astype("i8")-4)
        refinement_sizes=align(((DIM//8)*low_width).reshape(-1,TILE).sum(1))
        assert np.array_equal(exact_sizes,np.diff(complete.entries))
        for width in (6,8):
            rows_at=widths==width
            code, scale=value.quantize(raw[rows_at],raw_peak[rows_at],width)
            step=1<<(width-4)
            integer=code.astype("i8")
            assert np.array_equal(integer*scale[:,None],vv[rows_at])

            prefix=(integer//step)&15
            signed_high=(prefix^8)-8
            low=integer&(step-1)
            assert np.array_equal(signed_high*step+low,integer)
            midpoint=signed_high*step+(step-1)/2
            coarse["signed_high_nibble"][rows_at]=midpoint*scale[:,None]
            # The original arithmetic diagnostic has a different convention at
            # zero. Include it for comparison with the physically possible code.
            pilot=np.sign(integer)*(np.abs(integer)//step*step+(step-1)/2)
            sign_magnitude=np.where(integer<0,-1,1)*(np.abs(integer)//step*step+(step-1)/2)
            coarse["sign_magnitude_canonical_zero"][rows_at]=sign_magnitude*scale[:,None]
            coarse["pilot_sign"][rows_at]=pilot*scale[:,None]
        paired={}
        for mode,point in coarse.items():
            er=(raw-point).reshape(-1,TILE,DIM)
            mean=er.mean(1)
            published=e.decode(e.words(mean))
            a=er-mean[:,None,:]
            gram=a.transpose(0,2,1)@a
            g=np.sqrt(np.abs(gram).sum(-1).max(1))
            radius=np.linalg.norm(mean-published,axis=1)
            paired[mode]=(point+np.repeat(published,TILE,axis=0),g,radius)
        full_error=np.linalg.norm(raw-vv,axis=1).reshape(-1,TILE)
        raw_energy=np.einsum("nd,nd->n",v,v)
        previous=0
        for item in rows:
            pos,n,pool=item["offset"],item["rows"],item["sealed"]
            horizon=pool//TILE
            fine=item["arms"]["complete_0.049"]
            assert not fine["fallback"]
            before=previous
            previous=horizon
            od,nd=directories(horizon)
            key=fine["bill"]["key_read"]
            packed=fine["bill"]["value_read"]
            assert packed==od+exact_sizes[:horizon].sum()+2*DIM*(n-pool)
            scores=q[pos]@k[:n].T/np.sqrt(DIM)
            w=np.exp(scores-scores.max(1,keepdims=True))
            w/=w.sum(1,keepdims=True)
            tile_w=w[:,:pool].reshape(HEADS,horizon,TILE)
            tile_z=tile_w.sum(2)
            tile_e=np.einsum("hti,ti->ht",tile_w,raw_energy[:pool].reshape(-1,TILE))
            wt_norm=np.linalg.norm(tile_w-tile_z[:,:,None]/TILE,axis=2)
            baseline_error=np.einsum("hti,ti->ht",tile_w,full_error[:horizon])
            tail=w[:,pool:]
            z0=tail.sum(1)
            e0=tail@raw_energy[pool:n]
            z_prefix=z0[:,None]+np.cumsum(tile_z[:,::-1],axis=1)
            energy_prefix=e0[:,None]+np.cumsum(tile_e[:,::-1],axis=1)
            capacity=ETA*np.sqrt(z_prefix*energy_prefix)
            reference=w@v[:n]
            norm=np.sqrt(w@raw_energy[:n])
            nested_write=0
            if item["phase"]!="warm":
                assert horizon>before and (before==0 or horizon==before+1)
                nested_write=int((prefix_sizes[before:horizon]+refinement_sizes[before:horizon]+SIDECAR-exact_sizes[before:horizon]).sum())
                nested_write+=(nd-od)*(2 if before else 1)
            call=dict(id=pt,layer=layer,group=group,offset=pos,phase=item["phase"],rows=n,
                      full_bytes=fine["bytes"],full_k=key,full_v=packed,nested_extra_write=nested_write,arms={})
            for mode,(point,spec,mean_rad) in paired.items():
                estimate=tile_z*mean_rad[None,:horizon]+wt_norm*spec[None,:horizon]
                used=np.zeros(HEADS)
                chosen=np.zeros(horizon,dtype=bool)
                for i,index in enumerate(reversed(range(horizon))):
                    coarse_ok=refinement_sizes[index]>0 and np.all(used+estimate[:,index]<=capacity[:,i])
                    chosen[index]=coarse_ok
                    used+=estimate[:,index] if coarse_ok else baseline_error[:,index]
                    assert np.all(used <= capacity[:,i]+1.e-10)
                corrupted=vv[:pool].copy()
                choose_rows=np.repeat(chosen,TILE)
                corrupted[choose_rows]=point[:pool][choose_rows]
                reconstructed=w[:,:pool]@corrupted+w[:,pool:]@v[pool:n]
                observed=np.linalg.norm(reconstructed-reference,axis=1)/norm
                assert np.all(observed<=used/norm+1.e-10)
                nested_bytes=nd+int((prefix_sizes[:horizon]+np.where(chosen,0,refinement_sizes[:horizon])+SIDECAR).sum())+2*DIM*(n-pool)
                total=nested_bytes-packed+nested_write
                call["arms"][mode]=dict(kept_coarse=int(chosen.sum()),delta_B=total,nested_value_B=nested_bytes,
                                         warm_delta_B=nested_bytes-packed,bytes=fine["bytes"]+total,
                                         max_observed=float(observed.max()),max_estimated=float((used/norm).max()),
                                         mask_hex=np.packbits(chosen,bitorder="little").tobytes().hex(),
                                         suffix_bytes_avoided=int(refinement_sizes[:horizon][chosen].sum()))
            calls.append(call)
    rec=dict(source=source,variant=dict(sidecar=SIDECAR,eta=ETA,source_sha256=file_hash(Path(__file__)),modes=MODES),rows=calls)
    dest=output/control.name
    dest.write_bytes(gzip.compress((json.dumps(rec,separators=(",",":"))+"\n").encode(),mtime=0))
    return pt,layer,len(calls)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for nm in ("repo","capture","control","output"):
        ap.add_argument(nm,type=Path)
    ap.add_argument("--jobs",type=int,default=9)
    ap.add_argument("--case",action="append")
    ap.add_argument("--layer",type=int,action="append")
    args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    prepare(args.repo)
    indexed=[]
    for path in sorted(args.control.glob("*.json.gz")):
        case,layer=path.name.split(".json.gz")[0].rsplit("-L",1)
        if (args.case and case not in args.case) or (args.layer and int(layer) not in args.layer):
            continue
        indexed.append(path)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        jobs=[pool.submit(recost_job,(args.repo,args.capture,path,args.output)) for path in indexed]
        for result in as_completed(jobs):
            print(*result.result(),flush=True)


if __name__=="__main__":
    main()
