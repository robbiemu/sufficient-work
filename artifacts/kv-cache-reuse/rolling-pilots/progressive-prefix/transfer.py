#!/usr/bin/env python3
"""Price the frozen progressive-key transfer panel on authenticated PR #16 archives."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

import progressive_rows as progressive
import progressive_cadence as terminal
from replay_split_prefix import directory_bytes

prior, ref, wire = progressive.prior, progressive.ref, progressive.wire
ROOT = Path.cwd()
PANEL = ROOT / "artifacts/kv-cache-reuse/rolling-generalization"
PAGE, ROW, D = progressive.PAGE, progressive.ROW, progressive.D
END, GRID = wire.END, wire.GRID


def load_cadence(path):
    sys.path.insert(0,str(path.parent))
    spec = importlib.util.spec_from_file_location("signed_comparison",path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def packed_capacity(plan, m):
    pages = m//PAGE
    raw = plan.raw_pages[:pages]
    return directory_bytes(m,"signed") + int(raw.sum())*PAGE*ROW + (
        int(plan.bytes_by_page[:pages][~raw].sum()) + int((~raw).sum())*PAGE*D*7//8)


def verify_case(capture_root, model, history, layer):
    suffix = Path(model)/history
    frozen = PANEL/"capture-manifests"/"raw"/suffix/"manifest.json"
    staged = capture_root/suffix/"manifest.json"
    assert frozen.read_bytes() == staged.read_bytes()
    receipt = json.loads(frozen.read_bytes())
    assert not receipt["extrapolates_configured_max"]
    assert receipt["nominal_context"] <= receipt["config_max_position_embeddings"]
    file = f"layer_{layer:02}.npz"
    archive = staged.parent/file
    digest = prior.digest(archive)
    assert digest == receipt["layer_file_sha256"][file]
    return archive, receipt, digest


def run(job):
    capture_root, producer_path, cadence_path, model, history, layer, group, offsets = job
    archive, manifest, archive_hash = verify_case(capture_root,model,history,layer)
    producer = progressive.load_producer(producer_path)
    comparison = load_cadence(cadence_path)
    nominal = manifest["nominal_context"]
    workload = manifest["workload"]
    identity = model,workload,nominal,layer,group
    rolling = PANEL/"holdout"/f"{model}-{history}-L{layer:02}.json.gz"
    rolling = prior.read_json_gz(rolling)
    assert rolling["capture_sha256"] == archive_hash
    prior_rolling = {r["offset"]:r["arms"]["spectral-rolling"]["bill"]
                     for r in rolling["rows"] if r["group"]==group}
    with np.load(archive,allow_pickle=False) as z:
        positions=z["query_positions"]
        g=z["q"].shape[1]//z["k"].shape[1]
        q=prior.decode(z["q"][:,g*group:g*(group+1)])
        kword,vword=z["k"][:,group].copy(),z["v"][:,group].copy()
    assert positions.tolist()==manifest["query_positions"] and len(positions)==384
    pools=((positions+1-64)//PAGE)*PAGE
    w=progressive.Writer(producer)
    phase={}
    values=prior.decode(vword)
    values2=np.einsum("ij,ij->i",values,values)
    physical=prior.SignedPlan.encode(kword[:pools[-1]])
    for m in np.unique(pools).tolist():
        native=w.advance(kword,vword,m)
        phase[m]=dict(progressive=native["index_and_backing_B"],
                      signed=packed_capacity(physical,m),vmax=w.vmax)
    atlas=terminal.payload_atlas(w)
    k=prior.decode(kword)
    abs_k=np.abs(k).max(1)
    signed_atlas=comparison.signed_atlas(kword[:pools[-1]])
    results=[]
    for off in offsets:
        m,n=int(pools[off]),int(positions[off])+1
        tape=ref.ClockForest(ref.dyadic_roots(m),ref.seed_for((*identity,n-1),0)).complete(m)
        logits,lo,hi=comparison.matrix_dot(q[off],k[:n],abs_k[:n])
        levels,first,weights=comparison.stopping(logits,tape,values[:n],values2[:n],m,phase[m]["vmax"])
        fallback=bool(np.any(levels==END))
        full=np.exp(logits-logits.max(1,keepdims=True))
        signed_fixed=(phase[m]["signed"] - int((~physical.raw_pages[:m//PAGE]).sum())*
                      PAGE*D*7//8 + (n-m)*ROW)
        signed,pivot_B,counts,hashes=comparison.signed_prices(q[off],signed_atlas,lo,hi,
            logits,tape,levels,physical.raw_pages[:m//PAGE],signed_fixed)
        expected=prior.transcript(np.where(first<=levels[:,None],first,END),
                                  weights[:,:m]>=GRID[np.minimum(levels,END-1),None])
        if not fallback:
            assert hashes==expected
            compare=dict(offset=off,pool=m,tail=n-m,mark_sha256=prior.sha(tape.astype("<f8").tobytes()),
                         stop=levels.tolist(),signed_query_B=signed,transcript=expected,fallback=False)
            pay=terminal.call((q,k,positions,pools),compare,atlas,identity,
                              {k:s["progressive"] for k,s in phase.items()})
            weight=GRID[levels,None]
            retained=np.where(first<=levels[:,None],np.maximum(weight,full[:,:m]),0.)
            a=np.concatenate((retained,full[:,m:]),axis=1)
            x=((a @ values[:n])/a.sum(1)[:,None]).astype(np.float32).astype(np.float64)
        else:
            # Conservatively fund every already-possible fine line and complete
            # all rank records. The candidate need not rely on a clear sparse stop.
            pay=dict(offset=off,pool=m,tail=n-m,stops=levels.tolist(),
                     paid_K_B=phase[m]["progressive"]+(n-m)*ROW,signed_K_B=signed,
                     common_V_B=n*ROW,transcript=expected)
            x=((full@values[:n])/full.sum(1)[:,None]).astype(np.float32).astype(np.float64)
        dense=(full@values[:n])/full.sum(1)[:,None]
        rms=np.sqrt(full @ values2[:n]/full.sum(1))
        rms_error=np.divide(np.linalg.norm(x-dense,axis=1),rms,out=np.zeros_like(rms),where=rms>0.)
        old=prior_rolling[off]
        old_query=sum(old.get(key,0) for key in ("key_read","value_read","certificate_read","fallback_read"))
        pay.update(fallback=fallback,observed_FP32_original_RMS_max=float(rms_error.max()),
                   progressive_joint_query_B=pay["paid_K_B"]+pay["common_V_B"]+LINE,
                   signed_joint_query_B=signed+pay["common_V_B"]+LINE,
                   rolling_joint_query_B=old_query,
                   rolling_cold_and_append_B=sum(old.values())-old_query)
        results.append(pay)
    return dict(case=f"{model}-{history}",layer=layer,group=group,heads=g,archive_sha256=archive_hash,
                phase=phase,rolling_unsampled_append_B=rolling["unmeasured_append_B"],
                rows=results)


LINE = progressive.LINE


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("freeze","capture_root","producer","cadence","output"):
        p.add_argument(a,type=Path)
    p.add_argument("--jobs",default=1,type=int)
    args=p.parse_args()
    freeze=json.loads(args.freeze.read_bytes())
    pins=freeze["source_sha256"]
    for path in (args.producer,args.cadence,Path(progressive.__file__),Path(terminal.__file__)):
        assert prior.digest(path)==pins[path.name]
    names=set()
    jobs=[]
    for case in freeze["cases"]:
        model,history=case["model"],case["history"]
        if case["layers"]=="all":
            manifest=PANEL/"capture-manifests"/"raw"/model/history/"manifest.json"
            layers=range(json.loads(manifest.read_bytes())["layers"])
        else:
            layers=case["layers"]
        for layer in layers:
            for group in case["groups"]:
                jobs.append((args.capture_root,args.producer,args.cadence,model,history,layer,
                             group,freeze["offsets"][case["offsets"]]))
                names.add((f"{model}-{history}",layer,group))
    assert len(names)==len(jobs)
    args.output.mkdir(exist_ok=True)
    done=set()
    for path in args.output.glob("*.json"):
        data=json.loads(path.read_text())
        assert data["freeze_sha256"]==prior.digest(args.freeze)
        done.add((data["case"],data["layer"],data["group"]))
    assert done<=names
    pending=[j for j in jobs if (f"{j[3]}-{j[4]}",j[5],j[6]) not in done]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for r in pool.map(run,pending):
            r["freeze_sha256"]=prior.digest(args.freeze)
            output=args.output/f'{r["case"]}-L{r["layer"]:02}-G{r["group"]}.json'
            temp=output.with_suffix(".tmp")
            temp.write_text(json.dumps(r,indent=2,sort_keys=True)+"\n")
            temp.replace(output)
            print(r["case"],r["layer"],r["group"],len(r["rows"]),flush=True)


if __name__=="__main__":
    main()
