"""Reissue the old globally packed eager and full-K controls for all three historical gates."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from arithmetic import D, ROW, T, ExpFloors, decode, digest, grid, ids_digest, issued, scalar_norms
from reader import KINDS, KeyPort, Observer, open_stage, pass_test, stats


def run(panel, capture, baseline):
    data=[]
    for layer in (0,13,27):
        older={}
        for kind in ("adaptive","allkeys"):
            f=json.loads((baseline/f"{kind}-{layer:02}.json").read_text())
            older[kind]=f["result"]
        p=capture/f"layer-{layer:02}.npz"
        assert all(v["source_sha256"]==digest(p.read_bytes()) for v in older.values())
        with np.load(p,allow_pickle=False) as f:
            words={k:f[k] for k in f.files}
        for j,pos in enumerate(words["query_positions"]):
            n=int(pos)+1
            pool=(n-64)//128*128
            kw,vw,qw=words["key_words"][:n],words["value_words"][:n],words["query_words"][j]
            ke,qe=grid(kw),grid(qw)
            q=decode(qw,qe)
            oracle=ExpFloors(ke+qe)
            obs=Observer(kw,q,qe,ke,vw,oracle)
            _,norms,_=scalar_norms(vw)
            blocks=[]
            for g in range(0,pool,D):
                kk=decode(kw[g:g+D],ke)
                lo=kk.min(0)
                span=kk.max(0)-lo
                blocks.append(SimpleNamespace(lo=lo,span=span,code=np.minimum(15,16*(kk-lo)//np.maximum(1,span))))
            stage=open_stage(blocks,16,KeyPort(kw,ke,q),oracle,layer,n,False)
            tail=np.arange(pool,n)
            for mode in ("adaptive","allkeys"):
                ref=older[mode]["calls"][j]
                for kind in (KINDS[0],"RMS_mass",KINDS[1]):
                    out=ref["criteria"][kind]["eager"] if mode=="adaptive" else ref["criteria"][kind]
                    selected=set()
                    bought=set(np.flatnonzero(stage.before_marks)) if mode=="adaptive" else set(range(n))
                    for h in (0,1):
                        ct=(obs.hi[:pool,h] if mode=="allkeys" else stage.cap[:,h]).copy()
                        if mode=="adaptive":
                            known=np.flatnonzero(stage.before_marks[:pool])
                            ct[known]=obs.hi[known,h]
                        order=np.lexsort((np.arange(pool),-obs.dots[:pool,h] if mode=="allkeys" else -ct))
                        z=stats(tail,obs.lo[:,h],norms)
                        u=sum(map(int,ct))
                        us=sum(int(w)*int(s) for w,s in zip(ct,norms))
                        def done():
                            if kind=="RMS_mass":
                                return z.a>0 and 512*(u+z.err)<=z.a
                            return pass_test(kind,z,u,us)
                        steps=0
                        while not done():
                            i=int(order[steps])
                            w=int(ct[i])
                            u-=w
                            us-=w*int(norms[i])
                            z.add(obs.lo[i,h],norms[i])
                            steps+=1
                        ids=np.r_[order[:steps],tail]
                        selected.update(ids)
                        bought.update(ids)
                        head=out["heads"][h]
                        label="retained_order_sha256" if mode=="adaptive" else "retained_ID_order_sha256"
                        assert ids_digest(ids)==head[label] and len(ids)-len(tail)==head["pool_retained"]
                        emitted=issued(vw[ids],obs.lo[ids,h])
                        assert digest(emitted.tobytes())==head["FP32_sha256"]
                        actual,rms=obs.original(h,ids,emitted)
                        assert rms<=head["dense_original_RMS_error_upper_times_1e8"] and actual<=u
                        if kind=="mass_1_over_40":
                            assert 39*actual<=z.a
                        else:
                            assert rms<=5_000_000
                    assert out["original_V_B"]==len(selected)*ROW
                    kfield="original_K_B" if mode=="adaptive" else "all_original_K_B"
                    assert out[kfield]==len(bought)*ROW
                    if mode=="adaptive":
                        assert ids_digest(sorted(selected))==out["source_value_ID_sha256"]
                        assert ids_digest(sorted(bought))==out["source_key_ID_sha256"]
                    data.append({"layer":layer,"rows":n,"mode":mode,"criterion":kind,"checked_heads":2,
                                 "K_bytes":len(bought)*ROW,"V_bytes":len(selected)*ROW})
    return {"panel":panel,"checked_vectors":2*len(data),"runs":data}


if __name__=="__main__":
    root=Path(__file__).resolve().parent
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=root)
    args=parser.parse_args()
    for label,cap,prior in (("alice","../../native-screen/capture","../../local-envelope"),
                            ("code","../../aggregate-native/capture","../../aggregate-native/results/baselines")):
        result=run(label,root/cap,root/prior)
        print(label,result["checked_vectors"],flush=True)
        (args.output_dir/f"{label}-historical.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
