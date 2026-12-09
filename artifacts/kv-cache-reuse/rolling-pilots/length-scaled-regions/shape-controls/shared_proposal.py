"""Post-hoc screening of shared positive importance sampling across heads."""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import sys

import numpy as np


HEADS = {127:(0,3),255:(0,1,3)}


def population(root,source,x,head,q,cap):
    a,c,M,_,total,scale,*_=root.recover((source/f"header{head}.bin").read_bytes())
    z=np.rint(((x-c)@M)*root.KEYPH/(2*np.pi))*(2*np.pi/root.KEYPH)
    u=np.rint(np.linalg.solve(M,q-a)*root.QPH/(2*np.pi))*(2*np.pi/root.QPH)
    ell=x@a+(z*z).sum(axis=1)/2
    B=np.ceil(np.ldexp(root.iv.exp_bounds(ell,root.iv.up(ell+1e-6))[1],-scale)).astype("u8")
    assert int(B.sum(dtype="u8"))==total
    sample=cap*np.exp(-np.sum((z-u)**2,axis=1)/2)
    return B.astype(float)/total,sample


def assess(alpha,f,proposal,allowed):
    x=alpha*f/proposal
    mean=float(proposal@x)
    # Use the actual population max here as a grant. A paid reader
    # would need another proof for a query-specific observation range.
    upper=float(x.max())*1.01
    if upper<=allowed:
        return (0.,mean,upper,0.)
    delta=.002
    average_log=float(proposal@np.log1p(-x/upper))
    denominator=average_log-math.log1p(-allowed/upper)
    count=math.log(1/delta)/denominator if denominator>0. else None
    return count,mean,upper,float(proposal@(x*x))


def native(root,aligned,cal,off):
    phase=int(off==255)
    stage=aligned/f"65536-{cal}"
    source=stage/f"physical-7000-{phase}"
    caps=json.loads((stage/f"paid-{off}.json").read_bytes())["per_head"]
    grant=json.loads((aligned/f"grant-{cal}.json").read_bytes())
    last=max((v for v in next(r for r in grant["rows"] if r["offset"]==off)["profiles"][1]["variants"]
              if v["issued"]),key=lambda v:v["slack"])
    allowances=[v["ordinary_allowance_lower"] for v in last["checks"]]
    with np.load(root.RAW/"pg19-65536/layer_17.npz",allow_pickle=False) as archive:
        k=root.native(archive["k"][:root.M0,0])
        q=root.native(archive["q"][off,:4])/np.sqrt(128)
    ids=np.fromfile(source/"rank.bin",dtype="<u2").astype(int)
    outside=np.ones(root.M0,dtype=bool)
    outside[ids]=False
    key=k[outside]
    heads=HEADS[off]
    pop=[population(root,source,key,h,q[h],caps[h]["C"]) for h in heads]
    alphas=np.stack([a for a,_ in pop])
    max_a=alphas.max(axis=0)
    factor=float(max_a.sum())
    average=alphas.mean(axis=0)
    options={"independent":[assess(a,f,a,allowances[h]) for h,(a,f) in zip(heads,pop,strict=True)],
             "equal_mixture":[assess(a,f,average,allowances[h]) for h,(a,f) in zip(heads,pop,strict=True)],
             "max_mixture":[assess(a,f,max_a/factor,allowances[h]) for h,(a,f) in zip(heads,pop,strict=True)]}
    counts={name:[v[0] for v in s] for name,s in options.items()}
    isolated=sum(counts["independent"]) if all(v is not None for v in counts["independent"]) else None
    merged={k:max(v) if all(t is not None for t in v) else None for k,v in counts.items() if k!="independent"}
    print(cal,off,factor,isolated,merged,flush=True)
    return dict(calibration=cal,offset=off,heads=heads,max_proposal_inflation=factor,
                smallest_pair_overlap=min(float(np.minimum(a,b).sum()) for a in alphas for b in alphas),
                allowed=[allowances[h] for h in heads],separate_mean_log_draws=isolated,shared_mean_log_draws=merged,
                per_head=dict(columns=["draw_count","target_mean","range_grant","second_moment"],profiles=options))


def main():
    p=ArgumentParser(description=__doc__)
    for label in ("packet","aligned","out"):
        p.add_argument(label,type=Path)
    args=p.parse_args()
    sys.path.insert(0,str(args.packet))
    import finite_root as root
    cases=[native(root,args.aligned,cal,off) for cal in ("all","ruler") for off in (127,255)]
    args.out.write_text(json.dumps(dict(scope="nominal positive mean statistics with an exact range grant",cases=cases),
                                   indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
