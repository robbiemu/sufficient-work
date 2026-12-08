"""Match the compact physical anchors; reproduce retry fixtures and a real first-tile decision."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
import replay as r
from report import data


def anchors(repo, receipts):
    old=repo/"artifacts/kv-cache-reuse/cross-layer-rolling"
    prices=data(old/"review/wire-prices.json.gz")["files"]
    prices={(v["case"],v["layer"]):v for v in prices}
    n=0
    largest=0.
    output=[]
    for path in sorted(receipts.glob("*.json.gz")):
        x=data(path)
        archived=data(old/"compact/physical"/path.name)
        match=prices[x["case"],x["layer"]]
        assert match["capture_sha256"]==x["capture_sha256"]==archived["source"]["capture_sha256"]
        reference={(i["group"],i["offset"]):i for i in archived["rows"]}
        prior={}
        for wire in x["wire"]:
            g=wire["group"]
            assert wire["keys"]==match["keys"][g] and wire["values"]==match["banks"][g]
        for row in x["rows"]:
            g,i,p=row["group"],row["offset"],row["pages"]
            ref=reference[g,i]
            a=ref["rolling"]
            b=row["arms"]["spectral-rolling"]
            assert a["bill"]==b["bill"] and a["bytes"]==b["bytes"]
            assert a["coarse_mask_hex"]==b["mask_hex"] and a["coarse_tiles"]==b["omitted_refinements"]
            assert a["bound"]==b["bound"] and a["output_sha256"]==b["output_sha256"]
            baseline=row["arms"]["complete"]
            assert ref["complete"]["output_sha256"]==baseline["output_sha256"]
            largest=max(largest,max(abs(u-v) for u,v in zip(ref["complete"]["bound"],baseline["bound"],strict=True)))
            oldb=dict(ref["complete"]["bill"])
            costs=np.asarray(match["banks"][g])
            gain=costs[:,0]-np.minimum.reduce((costs[:,0],costs[:,1]+costs[:,2],costs[:,3]))
            oldb["value_read"]-=int(gain[:p].sum())
            before=prior.get(g,0)
            if p!=before:oldb["seal_value_data_write"]-=int(gain[before:p].sum())
            assert oldb==baseline["bill"] and sum(oldb.values())==baseline["bytes"]
            prior[g]=p
            n+=1
        output.append(dict(case=x["case"],layer=x["layer"],matched_group_calls=len(x["rows"])))
    assert n
    return dict(group_calls=n,anchors=output,complete_bound_max_abs_difference=largest,
                checks=["every per-tile encoded length and key price","spectral mask, serialized-output SHA256, per-head bounds and all compact line items",
                        "complete output SHA256 and cheapest-of-three per-tile baseline line items"])


def word(x):
    return (x.astype("<f4").view("<u4")>>16).astype("<u2")


def fixtures(repo,work):
    root=work/"fixture-inputs"
    result={}
    for which in ("zero","terminal","offset"):
        folder=root/which
        folder.mkdir(exist_ok=True,parents=True)
        q=np.zeros((1,2,128));k=np.zeros((192,1,128));v=np.zeros_like(k)
        if which=="terminal":
            q[:,:,0]=8
            k[0,0,0]=-128
            v[:,:,0]=1
            v[0,0,0]=2.**35
        if which=="offset":
            q[:,:,0]=2.**60
            q[:,:,1]=1
            k[:,:,0]=2.**60
            k[0,:,1]=128
            v[0,:,0]=1
        arrays={k:word(a) for k,a in (("q",q),("k",k),("v",v))}
        path=folder/"layer_00.npz"
        np.savez(path,**arrays,query_positions=np.array([191]))
        manifest=dict(id=which,model="fixture",workload="fixture",query_positions=[191],
                      layer_file_sha256={path.name:r.file_hash(path)},
                      operand_sha256_le_u16={"0":{key:sha256(a.tobytes()).hexdigest() for key,a in arrays.items()}})
        (folder/"manifest.json").write_text(json.dumps(manifest))
        output=work/"fixture-receipts"
        output.mkdir(exist_ok=True)
        r.trial(repo,work,folder,0,output,list(r.ARMS),None)
        arms=data(output/f"{which}-L00.json.gz")["rows"][0]["arms"]
        for name,arm in arms.items():
            b=arm["bill"]
            assert b["fallback_read"]>0 or (which=="zero" and name=="complete")
            if which=="terminal":
                assert arm["terminal_uncertified"]=="excess pressure" and "output_sha256" not in arm
                assert arm["exact_score_retry"] and arm["fallback"]
            else:
                assert arm["terminal_uncertified"] is None
                assert arm["bound"]==[0.,0.] if which=="zero" else max(arm["bound"])<=.05
            if name!="complete" and which=="zero":
                assert b["fallback_read"]==41472
        result[which]={k:arms[k] for k in ("complete","spectral-rolling")}
    return result


def first_tile(repo,work,captures):
    """No prior sealed-page history: plain dots, centered dots and spectral term compete directly."""
    r.modules(repo,work)
    case="pg19-test-30312-32768"
    fn=captures/case/"layer_00.npz"
    with np.load(fn) as f:
        q=r.roll.decode(f["q"][16,:6]); keys=r.roll.decode(f["k"][:,0]); values=f["v"][:,0]
        n=int(f["query_positions"][16])+1
    p=(n-64)//128
    end=p*128
    lo,hi=r.ci.scores(q,keys[end-128:n])
    shift=hi[:,128:].max(1,keepdims=True)
    lo,hi=r.ci.exp_bounds(r.ci.down(lo-shift),r.ci.up(hi-shift))
    vl,vh=r.ci.norm_bounds(r.roll.decode(values[end:n]))
    zl=r.ci.positive_sum_bounds(lo[:,128:])[0]
    ql=r.positive_weights(lo[:,128:],np.maximum(0.,r.ci.down(vl*vl)))
    wl,wu=lo[:,:128],hi[:,:128]
    a=r.Pages(word(keys[end-128:end]),values[end-128:end],1,set(r.STRIDE))
    f=a.fields
    zl_t,zh_t,ql_t,_,spectral=r.roll.blend_margin(wl,wu,f["spectral"]["energy"][0],f["spectral"]["full"][0],
                     f["spectral"]["gamma"][0],f["spectral"]["sigma"][0])
    scale=r.low_root(r.roll.add(zl,zl_t,r.ci.down),r.roll.add(ql,ql_t,r.ci.down))
    local=r.low_root(zl_t,ql_t)
    vectors={"spectral":spectral}
    for name in ("plain","centroid"):
        vectors[name]=r.positive_weights(wu,f[name]["coarse"][0],True)
    out={}
    for name,e in vectors.items():
        test=r.ci.up(e)<=np.maximum(0.,r.ci.down(r.ci.down(.049)*scale))
        out[name]=dict(rolling_all_heads=bool(np.all(test)),rolling_normalized_head_pressure=(e/scale).tolist(),
                       local_all_heads=bool(np.all(e<=np.maximum(0.,r.ci.down(r.ci.down(.049)*local)))),
                       local_normalized_head_pressure=(e/local).tolist())
    assert out["spectral"]["rolling_all_heads"] and not out["centroid"]["rolling_all_heads"] and not out["plain"]["rolling_all_heads"]
    return dict(case=case,layer=0,group=0,offset=16,page=p-1,refinement_bytes=int(a.prices[0,2]),policies=out)


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    for name in ("repo","anchors","development_captures","work","output"):cli.add_argument(name,type=Path)
    args=cli.parse_args()
    repo,refs,dev,work,out=(p.resolve() for p in (args.repo,args.anchors,args.development_captures,args.work,args.output))
    work.mkdir(exist_ok=True,parents=True)
    result=dict(physical=anchors(repo,refs),fallbacks=fixtures(repo,work),first_tile=first_tile(repo,work,dev))
    out.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")
    print(result["physical"],result["first_tile"],flush=True)
