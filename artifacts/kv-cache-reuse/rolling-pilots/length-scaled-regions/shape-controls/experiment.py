"""Screen stratified positive Fourier targets with distances from regional shells."""
from argparse import ArgumentParser
from pathlib import Path
import json
import math
import sys

import numpy as np


def axes(z,alpha):
    center=alpha@z
    x=z-center
    cov=(x*alpha[:,None]).T@x
    _,orthogonal=np.linalg.eigh(cov)
    return orthogonal[:,::-1]


def cuts(score,alpha,n):
    sorted_ids=np.argsort(score,kind="stable")
    weight=np.cumsum(alpha[sorted_ids])
    separators = np.searchsorted(weight,np.arange(1,n)*weight[-1]/n)
    return [g for g in np.split(sorted_ids,np.unique(separators)) if len(g)]


def kdtree(z,alpha,levels,variance_scale):
    result=[np.arange(len(z))]
    for _ in range(levels):
        groups=[]
        for g in result:
            weights=alpha[g]
            zc=z[g]
            m=(weights@zc)/weights.sum()
            var=(weights@((zc-m)**2))/weights.sum()
            coordinate=int(np.argmax(var*variance_scale))
            groups.extend(g[a] for a in cuts(zc[:,coordinate],weights,2))
        result=groups
    return result


def ellipsoid(delta,d):
    # Any nonnegative multiplier makes the displayed dual value a lower
    # bound. The stationary-proposal search only improves its value.
    if np.sum(delta**2/d) <= 1:
        return 0.
    lower,upper=0.,np.linalg.norm(delta)*math.sqrt(float(d.max()))+1
    for _ in range(24):
        t=(lower+upper)/2
        derivative=np.sum(delta**2*d/(t+d)**2)-1
        if derivative<0:
            upper=t
        else:
            lower=t
    return max(0.,float(np.sum(delta**2*lower/(lower+d))-lower))


def regions(z,u,alpha,groups,band):
    output=[]
    for g in groups:
        x=z[g]
        w=alpha[g]
        m=w.sum()
        center=w@x/m
        x=x-center
        diff=u-center
        reconstructed_arr=[]
        for start in range(0,x.shape[1],band):
            a=x[:,start:start+band]
            b=diff[start:start+band]
            left,right=a.min(0),a.max(0)
            gap=np.maximum(0., np.maximum(left-b,b-right))
            by_box=float(gap@gap)
            radii=np.linalg.norm(a,axis=1)
            r=np.linalg.norm(b)
            by_shell=float(max(0.,r-radii.max(),radii.min()-r)**2)
            var=np.maximum(w@(a*a)/m,2**-40)
            d=np.maximum(np.max(np.sum(a*a/var,axis=1))*var,2**-40)
            by_ellipse=ellipsoid(b,d)
            reconstructed_arr.append((by_box,by_shell,by_ellipse))
        collection=np.array(reconstructed_arr)
        output.append((g,m,collection.max(1).sum(),collection.sum(0)))
    return output


def required_draws(mean,second,allowance,delta=.001):
    # Lower-tail upper mean at the expected empirical mean. Positivity
    # gives E exp(-tX) <= 1 - t E X + t^2 E[X^2]/2.
    if allowance<=mean:
        return None
    return math.ceil(2*second*math.log(1/delta)/(allowance-mean)**2)


def run(root,cal,off,aligned):
    phase=int(off==255)
    stage=aligned/f"65536-{cal}"
    source=stage/f"physical-7000-{phase}"
    ref=json.loads((stage/f"paid-{off}.json").read_bytes())
    with np.load(root.RAW/"pg19-65536/layer_17.npz",allow_pickle=False) as archive:
        keys=root.native(archive["k"][:root.M0,0])
        q=root.native(archive["q"][off,0])/np.sqrt(128)
    ids=np.fromfile(source/"rank.bin",dtype="<u2").astype(int)
    omitted=np.ones(root.M0,dtype=bool)
    omitted[ids]=False
    x=keys[omitted]
    a,c,M,_,total,exponent,*_=root.recover((source/"header0.bin").read_bytes())
    zk=np.rint(((x-c)@M)*(root.KEYPH/(2*np.pi))).astype(np.int32)
    z=(2*np.pi/root.KEYPH)*zk
    logr=x@a + (z*z).sum(1)/2
    w=np.ceil(np.ldexp(root.iv.exp_bounds(logr,root.iv.up(logr+1e-6))[1],-exponent)).astype("u8")
    assert int(w.sum(dtype="u8"))==total
    alpha=w.astype(float)/total
    u=np.linalg.solve(M,q-a)
    u=(np.rint(u*(root.QPH/(2*np.pi))))*(2*np.pi/root.QPH)
    C=ref["per_head"][0]["C"]
    exact_positive=C*np.exp(-np.sum((z-u)**2,axis=1)/2)
    mean=float(alpha@exact_positive)
    exp_norms = np.linalg.norm(z,axis=1)
    results=[]
    for basis,transform in (("firmware",np.eye(128)),("key-covariance",axes(z,alpha))):
        zz,uu=z@transform,u@transform
        splits=[("whole",[np.arange(len(zz))])]
        for leaves in (8,32,128):
            splits.append((str(leaves)+"-norm-bins",cuts(exp_norms,alpha,leaves)))
            splits.append((str(leaves)+"-coordinate-tree",kdtree(zz,alpha,leaves.bit_length()-1,np.ones(128))))
        for labels,groups in splits:
            for band in (4,16,128):
                regs=regions(zz,uu,alpha,groups,band)
                alpha_groups=np.array([A for _,A,_,_ in regs])
                upper=C*np.exp(-np.array([d for _,_,d,_ in regs])/2)
                exact_upper=np.array([exact_positive[g].max() for g,_,_,_ in regs])
                assert np.all(upper>=exact_upper-1e-10)
                total_range=float(alpha_groups@upper)
                simple_sq=float(alpha_groups@(upper**2))
                exact_second_under_proposal=0.
                for maximum,(g,A,_,_) in zip(upper,regs,strict=True):
                    exact_second_under_proposal += float(alpha[g]@(exact_positive[g]**2))/maximum
                exact_second_under_proposal *= total_range
                target=.42 if off==127 else .09
                results.append(dict(frame=basis,partition=labels,band=band,regions=len(regs),weighted_range=total_range,
                    max_range=float(upper.max()),oracle_within_strata_range=float(alpha_groups@exact_upper),
                    alpha_second_upper_from_ranges=simple_sq,oracle_second_after_importance=exact_second_under_proposal,
                    nominal_draws_at_budget=required_draws(mean,total_range**2,target),
                    oracle_draws_same_proposal=required_draws(mean,exact_second_under_proposal,target)))
    baseline=dict(analytic_positive_mean=mean,nominal_second=float(alpha@(exact_positive**2)),
                  pointwise_range=float(exact_positive.max()), trivial_range=C)
    print(cal,off,baseline,min((r["weighted_range"],r["frame"],r["partition"],r["band"]) for r in results),flush=True)
    return dict(calibration=cal,offset=off,head=0,baseline=baseline,results=results)


def main():
    a=ArgumentParser(description=__doc__)
    for n in ("packet","aligned","out"):
        a.add_argument(n,type=Path)
    args=a.parse_args()
    sys.path.insert(0,str(args.packet))
    import finite_root as rewritten
    reports=[run(rewritten,cal,off,args.aligned) for cal in ("all","ruler") for off in (127,255)]
    args.out.write_text(json.dumps(dict(scope="post-hoc nominal distance screen over exact paid-profile populations",
                                         reports=reports),indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
