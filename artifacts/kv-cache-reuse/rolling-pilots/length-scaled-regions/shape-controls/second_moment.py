"""Check a sharp second-moment exponential majorant for the same native masks."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

import numpy as np

from experiment import axes,cuts,kdtree


def phi(variance,b):
    valid=(variance>0)&(b>0)
    result=np.ones_like(variance,dtype=float)
    v=variance[valid]; z=b[valid]
    result[valid]=(v*np.exp(z)+z*z*np.exp(-v/z))/(v+z*z)
    return result


def case(root,base,cal,off):
    folder=base/f"65536-{cal}"/f"physical-7000-{int(off==255)}"
    ids=np.fromfile(folder/"rank.bin",dtype="<u2").astype(int)
    outside=np.ones(root.M0,dtype=bool)
    outside[ids]=False
    with np.load(root.RAW/"pg19-65536/layer_17.npz",allow_pickle=False) as f:
        keys=root.native(f["k"][:,0])
        q=root.native(f["q"][off,0])/np.sqrt(128)
        n=int(f["query_positions"][off])+1
    visible=np.r_[ids,np.arange(root.M0,n)]
    p=(keys[visible]@q).max()
    k=keys[:root.M0][outside]
    a,c,M,*_=root.recover((folder/"header0.bin").read_bytes())
    delta=q-a
    z=(k-c)@M
    weights=np.exp(k@a-p)
    weights_normalized=weights/weights.sum()
    real=np.exp(k@q-p).sum()
    optic=axes(z,weights_normalized)
    fixed=z@optic
    groups=[("whole",[np.arange(len(k))])]
    for cells in (4,16,64,256):
        groups.append((f"radial-{cells}",cuts(np.linalg.norm(z,axis=1),weights_normalized,cells)))
        groups.append((f"axis-{cells}",kdtree(fixed,weights_normalized,cells.bit_length()-1,np.ones(128))))

    # For the paid-type support test, rotate the residual and rows in a
    # single cold, orthonormal PCA frame. Published supports are per group.
    frame=axes(k,weights_normalized)
    X=k@frame
    residual_axis=frame.T@delta
    outputs=[]
    for label,regions in groups:
        rows=[]
        for g in regions:
            w=weights[g]
            local=k[g]@delta
            center=float(w@local/w.sum())
            residual=local-center
            var=float(w@(residual**2)/w.sum())
            Xg=X[g]
            mid=w@Xg/w.sum()
            box=Xg-mid
            axis_upper=np.where(residual_axis>=0.,box.max(0),box.min(0))
            max_box=float(residual_axis@axis_upper)
            exact_upper=float(residual.max())
            q1=float(max(var,0.))
            assert max_box>=exact_upper-1e-5
            rows.append((w.sum()*np.exp(center),q1,exact_upper,max_box))
        H,variance,granted_b,published_b = np.asarray(rows).T
        hypothetical_mass=float(H@phi(variance,granted_b))
        actual_box_mass=float(H@phi(variance,published_b))
        outputs.append(dict(
            partition=label,regions=len(rows),actual_mass=float(real),
            jensen_lower=float(H.sum()),with_granted_support=hypothetical_mass,box_upper=actual_box_mass,
            covariance_payload_B_per_head=len(rows)*(4*(128*129//2)+4*128+128),
        ))
    print(cal,off,float(real),[(r["partition"],round(r["with_granted_support"],4),round(r["box_upper"],3))
                              for r in [outputs[0],outputs[3],outputs[-1]]],flush=True)
    return dict(calibration=cal,offset=off,head=0,results=outputs)


def main():
    p=ArgumentParser(description=__doc__)
    for n in ("packet","aligned","out"):
        p.add_argument(n,type=Path)
    args=p.parse_args()
    sys.path.insert(0,str(args.packet))
    import finite_root as root
    results=[case(root,args.aligned,cal,off) for cal in ("all","ruler") for off in (127,255)]
    args.out.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
