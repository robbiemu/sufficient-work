"""Expected-query and publication screen for an L2 near-row range certificate."""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import sys

import numpy as np


def p(stretch):
    y=np.asarray(stretch,dtype=float)
    erf=np.fromiter((math.erf(float(z)/math.sqrt(2)) for z in y.flat),
                    dtype=float,count=y.size).reshape(y.shape)
    return erf + math.sqrt(2/math.pi)*np.expm1(-y*y/2)/y


def distances(root,folder,offset):
    i=int(offset==255)
    source=folder/f"physical-7000-{i}"
    report=json.loads((folder/f"paid-{offset}.json").read_bytes())
    ids=np.fromfile(source/"rank.bin",dtype="<u2").astype(int)
    mask=np.ones(root.M0,dtype=bool)
    mask[ids]=False
    with np.load(root.RAW/"pg19-65536/layer_17.npz",allow_pickle=False) as f:
        x=root.native(f["k"][:root.M0,0])[mask]
        q=root.native(f["q"][offset,0])/math.sqrt(128)
    a,c,M,*_=root.recover((source/"header0.bin").read_bytes())
    z=(np.rint(((x-c)@M)*root.KEYPH/(2*np.pi)))*(2*np.pi/root.KEYPH)
    u=(np.rint(np.linalg.solve(M,q-a)*root.QPH/(2*np.pi)))*(2*np.pi/root.QPH)
    return np.linalg.norm(z-u,axis=1),report["per_head"][0]["C"]


def fits(d,C,base_cut):
    range_ceiling=C*np.exp(-min(base_cut,float(d.min()))**2/2)
    cutoff_sizes={}
    for width_ratio in (.5,1.,2.,3.,4.,6.,8.):
        width=base_cut*width_ratio
        c0=float(p(np.array(width_ratio)))
        chances=p(width/d)
        for hashes in (4,8,12,16,24,32,48,64):
            success=c0**hashes
            T=math.ceil(math.log(.001)/math.log1p(-success)) if success<1 else 1
            if T>10000000:
                continue
            collisions=chances**hashes
            # Nominal analytic expectation of complete bucket reads, with no
            # physical cost assigned to reading the Gaussian coefficients.
            hits=float(np.sum(-np.expm1(T*np.log1p(-collisions))))
            id_bytes=2.*T*float(collisions.sum())
            directory_B=128*T
            cheapest_K_B=128*hits+id_bytes+directory_B
            cutoff_sizes[width_ratio,hashes]=dict(
                bucket_width=width,hashes=hashes,tables=T,estimated_unique_keys=hits,
                nominal_K_and_lookup_B=cheapest_K_B,expected_persistent_id_bytes=id_bytes,
                direct_index_id_publication_B=T*len(d)*2,range_upper_on_coverage=range_ceiling,
            )
    best_query=min(cutoff_sizes.values(),key=lambda k:k["nominal_K_and_lookup_B"])
    return dict(radius=base_cut,ball_row_count=int((d<=base_cut).sum()),
                best_query_at_any_publication=best_query,
                less_than_2MB_id_publication=min((x for x in cutoff_sizes.values() if x["direct_index_id_publication_B"]<2e6),
                                                key=lambda x:x["nominal_K_and_lookup_B"],default=None))


def main():
    a=ArgumentParser(description=__doc__)
    for name in ("packet","aligned","out"):
        a.add_argument(name,type=Path)
    args=a.parse_args()
    sys.path.insert(0,str(args.packet))
    import finite_root as root
    data=[]
    for cal in ("all","ruler"):
        for offset in (127,255):
            d,C=distances(root,args.aligned/f"65536-{cal}",offset)
            results=[fits(d,C,r) for r in (2.5,3.,3.5,4.,4.5,5.)]
            data.append(dict(calibration=cal,offset=offset,nearest=float(d.min()),median=float(np.median(d)),C=C,results=results))
            print(cal,offset,[(v["radius"],int(v["best_query_at_any_publication"]["nominal_K_and_lookup_B"]),
                                  v["best_query_at_any_publication"]["direct_index_id_publication_B"])
                               for v in results],flush=True)
    args.out.write_text(json.dumps(dict(scope="ideal Gaussian shifted buckets, modeled key and index lower costs",
                                         series=data),indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
