#!/usr/bin/env python3
"""Fresh PG-19 capture: price the frozen key layouts on earned sample levels."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
import math
from pathlib import Path

import numpy as np

import progressive_rows as learner
import progressive_cadence as terminal
import transfer

prior,ref,wire=learner.prior,learner.ref,learner.wire
PAGE,ROW,D,LINE,GRID=learner.PAGE,learner.ROW,learner.D,learner.LINE,learner.GRID
END=wire.END
ROOT=Path.cwd()
ARCHIVED=ROOT/"artifacts/kv-cache-reuse/rolling-generalization"
SCHEDULE=(0,1,16,48,80,112,126,127,128,144,176,208,240,254,255,256,272,304,336,368,382,383)


def imported(path,label):
    spec=importlib.util.spec_from_file_location(label,path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_pin(root):
    inputs=root/"inputs"/"smollm3"/"pg19-65536-later"
    raw=root/"raw"/"smollm3"/"pg19-65536-later"
    spec=json.loads((inputs/"input.json").read_bytes())
    manifest=json.loads((raw/"manifest.json").read_bytes())
    assert spec in json.loads((root/"inputs/manifest.json").read_text())["cases"]
    assert all(manifest[k]==v for k,v in spec.items())
    assert manifest["frozen_inputs_sha256"]==prior.digest(root/"inputs/manifest.json")
    assert manifest["source_token_start"]==100000 and manifest["source_token_stop"]==165088
    assert not manifest["extrapolates_configured_max"] and manifest["nominal_context"]==65536
    assert prior.digest(inputs/"prefill.npy")==manifest["prefill_npy_sha256"]
    pins=json.loads((ARCHIVED/"models/smollm3.json").read_bytes())
    assert manifest["checkpoint_sha256"]==pins["checkpoint_sha256"] and manifest["revision"]==pins["revision"]
    return raw, manifest


def loaded_group(raw,manifest,layer,group):
    archive=raw/f"layer_{layer:02}.npz"
    digest=prior.digest(archive)
    assert digest==manifest["layer_file_sha256"][archive.name]
    with np.load(archive,allow_pickle=False) as z:
        seen={name:z[name] for name in ("q","k","v")}
        for name,data in seen.items():
            assert data.dtype==np.dtype("<u2")
            assert prior.sha(data.tobytes(order="C"))==manifest["operand_sha256_le_u16"][str(layer)][name]
        positions=z["query_positions"]
    assert positions.tolist()==manifest["query_positions"]
    g=seen["q"].shape[1]//seen["k"].shape[1]
    assert g==4
    return (seen["q"][:,g*group:g*(group+1)].copy(),seen["k"][:,group].copy(),
            seen["v"][:,group].copy(),positions,digest)


def optional_rolling(args,qword,kword,vword,positions,offsets,group):
    repo,work=args
    historical=imported(ARCHIVED/"replay.py","rolling_native_comparison")
    historical.modules(repo,work)
    phases=np.flatnonzero(np.diff((positions+1-64)//PAGE))+1
    scheduled=sorted({*offsets,0,*map(int,phases)})
    rows,_=historical.group_trial(qword,kword,vword,positions,scheduled,["spectral-rolling"],group)
    return {r["offset"]:r["arms"]["spectral-rolling"] for r in rows}


def run(job):
    args,layer,group,offsets=job
    raw,manifest=read_pin(args.root)
    qword,kword,vword,positions,digest=loaded_group(raw,manifest,layer,group)
    q,k,v=map(prior.decode,(qword,kword,vword))
    kabs=np.abs(k).max(1)
    vv=np.einsum("ij,ij->i",v,v)
    cuts=((positions+1-64)//PAGE)*PAGE
    physical=prior.SignedPlan.encode(kword[:cuts[-1]])
    writer=learner.Writer(learner.load_producer(args.producer))
    p={}
    for m in np.unique(cuts).tolist():
        state=writer.advance(kword,vword,m)
        p[m]=dict(progressive=state["index_and_backing_B"],signed=transfer.packed_capacity(physical,m),
            vmax=writer.vmax)
    signed=transfer.load_cadence(args.cadence)
    signed_atlas=signed.signed_atlas(kword[:cuts[-1]])
    alt=imported(args.short_screen,"frozen_split_prefix")
    boxes,starts,ends=terminal.payload_atlas(writer)
    four={**boxes,**alt.shallow(writer)},starts,ends
    if args.rolling and layer in (0,17,35):
        roll=optional_rolling((ROOT,args.output),qword,kword,vword,positions,offsets,group)
    else:
        roll={}
    identity=("smollm3","pg19-later-window-100000",65536,layer,group)
    data=q,k,positions,cuts
    report=[]
    for off in offsets:
        m,n=int(cuts[off]),int(positions[off])+1
        marks=ref.ClockForest(ref.dyadic_roots(m),ref.seed_for((*identity,n-1),0)).complete(m)
        s,lo,hi=signed.matrix_dot(q[off],k[:n],kabs[:n])
        levels,first,w=signed.stopping(s,marks,v[:n],vv[:n],m,p[m]["vmax"])
        raw=physical.raw_pages[:m//PAGE]
        fixed=p[m]["signed"]-int((~raw).sum())*PAGE*D*7//8 + (n-m)*ROW
        signed_K,_,_,hashes=signed.signed_prices(q[off],signed_atlas,lo,hi,s,marks,levels,raw,fixed)
        dense=(w@v[:n])/w.sum(1)[:,None]
        rms=np.sqrt(w@vv[:n]/w.sum(1))
        fallback=bool(np.any(levels==END))
        stages=np.minimum(levels,END-1)
        digest_ref=prior.transcript(np.where(first<=levels[:,None],first,END),w[:,:m]>=GRID[stages,None])
        if not fallback:
            assert hashes==digest_ref
            reference=dict(pool=m,tail=n-m,offset=off,stop=levels.tolist(),signed_query_B=signed_K,
                mark_sha256=prior.sha(marks.astype("<f8").tobytes()),transcript=hashes,fallback=False)
            prog=terminal.call(data,reference,(boxes,starts,ends),identity,
                               {j:val["progressive"] for j,val in p.items()})
            cap3=terminal.box_upper(q[off],boxes[3],m)
            best_lower=lo[np.arange(len(q[off])),s.argmax(1)]
            hit3,_=terminal.sampled_proposals(cap3,best_lower,marks,levels)
            witnesses=(cap3>=best_lower[:,None]).any(0)
            three_K=(m//PAGE)*learner.BASE_B + (int((hit3|witnesses).sum())+n-m)*ROW
            coeff=np.concatenate((np.where(first<=levels[:,None],np.maximum(GRID[levels,None],w[:,:m]),0.),
                                  w[:,m:]),axis=1)
        else:
            prog=dict(offset=off,pool=m,tail=n-m,stops=levels.tolist(),signed_K_B=signed_K,
                      paid_K_B=p[m]["progressive"]+(n-m)*ROW,common_V_B=n*ROW,transcript=digest_ref)
            three_K=(m//PAGE)*learner.BASE_B+n*ROW
            coeff=w
        prog["fallback"]=fallback
        split=alt.query(q[off],k,prog,identity,p,four)["variants"]["base2-checkpoint8"]
        issued=((coeff@v[:n])/coeff.sum(1)[:,None]).astype(np.float32).astype(np.float64)
        error=np.divide(np.linalg.norm(issued-dense,axis=1),rms,out=np.zeros_like(rms),where=rms>0)
        report.append(dict(offset=off,progressive=prog,shorter_prefix=split,three_bit_K_B=three_K,
            observed_FP32_RMS=error.tolist(),rolling=roll.get(off)))
    return dict(layer=layer,group=group,archive_sha256=digest,phase=p,rows=report,
                analytic=True,fresh_capture=manifest["id"],offsets=offsets)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("root","producer","cadence","short_screen","output"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--layers",type=int,nargs="+",default=list(range(36)))
    ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--rolling",action="store_true")
    args=ap.parse_args()
    args.output.mkdir(exist_ok=True)
    jobs=[]
    for l in args.layers:
        for g in ((0,3) if l in (0,17,35) else (0,)):
            if not (args.output/f"L{l:02d}-G{g}.json").exists():
                jobs.append((args,l,g,SCHEDULE if l in (0,17,35) else (0,383)))
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for result in pool.map(run,jobs):
            output=args.output/f'L{result["layer"]:02d}-G{result["group"]}.json'
            part=output.with_suffix(".tmp")
            part.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
            part.replace(output)
            print(result["layer"],result["group"],len(result["rows"]),flush=True)


if __name__=="__main__":
    main()
