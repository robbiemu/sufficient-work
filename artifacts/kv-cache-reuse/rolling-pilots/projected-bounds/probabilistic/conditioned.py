"""Frozen external query features and conditional angular-hash lower screens."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from collision import certain_floor, pbit
from geometry import decode


NOMINAL_BANK_PHASE = 65024
FREQUENCY = np.float32(1.) / np.float32(5e6) ** (np.arange(0,128,2,dtype=np.float32)/128)


def rephase(q, pos):
    phase=(NOMINAL_BANK_PHASE-pos.astype(float))[:,None]*FREQUENCY[None,:]
    c,s=np.cos(phase)[:,None],np.sin(phase)[:,None]
    x,y=np.split(q,2,axis=-1)
    return np.concatenate((c*x-s*y,c*y+s*x),axis=-1)


def external(archives):
    a,ar=[],[]
    for history in ("pg19-16384","pg19-32768","ruler-16384","ruler-32768"):
        with np.load(archives/history/"layer_17.npz",allow_pickle=False) as z:
            queries=decode(z["q"][:,:4])
            pos=z["query_positions"]
        a.append(queries)
        ar.append(rephase(queries,pos))
    return np.concatenate(a),np.concatenate(ar)


def closest(q, a):
    qnorm2=q@q
    s=a@q
    f=np.maximum(0,s)/np.einsum("bd,bd->b",a,a)
    j=int(np.argmin(qnorm2-f*s))
    return a[j],j


def power(z, a):
    e,p=np.linalg.eigh(z)
    floor=max(e)/1e5
    return (p*np.maximum(e,floor)**a)@p.T


def metric(qbank, key_cov, reg=.005):
    qcov=qbank.T@qbank/len(qbank)
    qcov+=np.eye(len(qcov))*qcov.trace()/len(qcov)*reg
    kroot=power(key_cov,.5)
    kinv=power(key_cov,-.5)
    gram=kinv@power(kroot@qcov@kroot,.5)@kinv
    return power(gram,.5),power(gram,-.5)


def bound(actual, bias, prod, absolute, rmax, risk):
    z=(actual-bias)/prod
    theta=(absolute-bias)/prod
    true=actual>absolute+1e-10
    upper=pbit(np.maximum(0.,theta))
    ratio=np.minimum(1.,pbit(z)/np.maximum(np.finfo(float).tiny,pbit(theta)))
    floor=certain_floor(true,upper,ratio,theta<=1,risk,rmax)
    return floor,theta<=1


def main():
    p=argparse.ArgumentParser()
    for arg in ("path","archives","split","out"):
        p.add_argument(arg,type=Path)
    args=p.parse_args()
    schedule=json.loads(args.split.read_text())["results"]
    ext,rot=external(args.archives)
    with np.load(args.archives/"pg19-65536"/"layer_17.npz",allow_pickle=False) as z:
        prior=decode(z["q"][:,:4])
    entries=[]
    for srow in schedule:
        off=srow["offset"]
        with np.load(args.path/f"g{off}.npz",allow_pickle=False) as g:
            keys,q,actual,ma,tail,stops=(g[nm] for nm in ("keys","q","unshifted","maxima","tail","stops"))
        m=len(keys)
        budget=3609984 if off==0 else 3418240
        rmax=(budget-int(tail)*256-1)//128
        mu=keys[:4096].mean(0)
        resk=keys-mu
        kcov=resk[:4096].T@resk[:4096]/4096
        kcov+=np.eye(128)*kcov.trace()/128*.005
        av=4
        raw = np.zeros((av,128))
        external_single=ext[::48]
        schedules=[("raw",raw,ext,False),("raw-phase-balanced",raw,rot,True),
                   ("ext32",external_single,ext,False),("phase-ext32",rot[::48],rot,False),
                   ("phase-mean",rot.mean(0),rot,False),("phase-mean-balanced",rot.mean(0),rot,True),
                   ("phase-ext32-balanced",rot[::48],rot,True),
                   ("phase-full-balanced",rot,rot,True)]
        if off:
            schedules += [("prior32", prior[off-32:off], rot,False),("prior32-balanced",prior[off-32:off],rot,True)]
        for name,anchors,bank,balanced in schedules:
            lower={r:[] for r in (.05,.0025)}
            deterministic=[]
            relatives=[]
            gains=[]
            ids=[]
            cutoff=np.asarray(srow["min_expected"]["per_head_logit_cutoff"])
            assert ((actual>cutoff[:,None]+1e-10).sum(1).tolist()
                    ==srow["min_expected"]["per_head_above_cutoff"])
            for h in range(4):
                if anchors.ndim==3:
                    a, idx=closest(q[h],anchors[:,h])
                else:
                    a, idx=anchors[h],-1
                ids.append(idx)
                if balanced:
                    W,V=metric(bank[:,h],kcov)
                    kk=resk@W
                    qq=q[h]@V
                    aa=a@V
                else:
                    kk=resk
                    qq=q[h]
                    aa=a
                vhat=aa/np.linalg.norm(aa) if np.linalg.norm(aa)>0 else aa*0
                along=qq@vhat
                kproj=kk@vhat
                residualq=qq-along*vhat
                # The exact-anchor grant gets the same key's projected score and norm for
                # free; the statistical residual uses an independently sampled hash index.
                residualk2=np.einsum("jd,jd->j",kk,kk)-kproj*kproj
                size=np.linalg.norm(residualq)*np.sqrt(np.maximum(0,residualk2))/math.sqrt(128)
                bias=q[h]@mu/math.sqrt(128)+along*kproj/math.sqrt(128)
                assert np.max(np.abs(qq@kk.T/math.sqrt(128)+q[h]@mu/math.sqrt(128)-actual[h]))<1e-9
                assert np.all(np.abs(actual[h]-bias)<=size+1e-10)
                relatives.append(float(np.linalg.norm(residualq)/np.linalg.norm(qq)))
                gains.append(float(np.median(size)))
                for r in lower:
                    f,det=bound(actual[h],bias,size,cutoff[h],rmax,r)
                    lower[r].append(f)
                deterministic.append(det)
            do=np.any(deterministic,axis=0)
            row=dict(offset=off,bank=name,conditional_median_radius=gains,relative_query_residual=relatives,
                     chosen=ids,deterministic_possible=int(do.sum()),
                     deterministic_raw_B=(int(do.sum())+int(tail))*256,
                     hash_expectation_floor_B={str(r):(np.array(f).max(0).sum()+int(tail))*256 for r,f in lower.items()})
            entries.append(row)
            print(off,name,relatives, int(do.sum()),{r:round(v) for r,v in row["hash_expectation_floor_B"].items()}, flush=True)
    with args.out.open("x") as f:
        json.dump(entries,f,sort_keys=True,indent=2); f.write("\n")


if __name__=="__main__":
    main()
