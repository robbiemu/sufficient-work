#!/usr/bin/env python3
"""Compare phase-band head-specific and joint support shapes."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","fine_packet","config","out"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    sys.path.insert(0,str(args.fine_packet))
    from phase_band import band_axes,bounds
    from rank_screen import CALIBRATION,decode,digest
    from rotary_screen import rotate

    packet=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    ledger=json.loads((packet/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())
    case=next(x for x in ledger["cases"] if x["nominal"]==65536)
    inputs={}
    source=args.raw/"pg19-65536/layer_17.npz"
    assert digest(source)==case["archive_sha256"]
    cfg=json.loads(args.config.read_bytes())
    assert digest(args.config)==json.loads(source.with_name("manifest.json").read_bytes())["checkpoint_sha256"]["config.json"]
    freq=(np.float32(1.)/np.float32(cfg["rope_theta"])**(np.arange(0,128,2,dtype="f4")/128)).astype("f8")
    samples=[]
    for name in CALIBRATION:
        path=args.raw/name/"layer_17.npz"
        inputs[name]=digest(path)
        with np.load(path,allow_pickle=False) as z:
            samples.append(rotate(decode(z["q"][:,:4]),-z["query_positions"][:,None],freq))
    decanon=np.concatenate(samples)
    covariance=np.transpose(decanon,(1,2,0))@np.transpose(decanon,(1,0,2))/len(decanon)
    with np.load(source,allow_pickle=False) as z:
        k=decode(z["k"][:,0]); q=decode(z["q"][:,:4]); pos=z["query_positions"]
    begin=int(pos[0])
    records=[]
    for ref in case["rows"]:
        off=ref["offset"]
        m,n=ref["pool"],ref["visible"]
        query=q[off]/np.sqrt(128)
        live=query@k[:n].T
        pivot=live.max(axis=1)
        live=live[:,:m]
        tau=np.exp2(-np.asarray(ref["stops"])/4)
        rows=[]
        for window in (512,128,16):
            center=begin if window==512 else (int(pos[off])//window)*window
            phases=np.arange(center,center+window,8)
            shared=band_axes(covariance.mean(axis=0),phases,freq)[1]
            separate=np.asarray([band_axes(c,phases,freq)[1] for c in covariance])
            for label,axis in (("shared",np.broadcast_to(shared,(4,128,128))),("separate",separate)):
                for r in (8,16,24,32,48,64):
                    features=axis[:,:,:r]
                    residual=q[off]-np.einsum("har,hbr,hb->ha",features,features,q[off])
                    emitted=np.einsum("hr,hnr->hn",np.einsum("ha,har->hr",query,features),
                                      np.einsum("na,har->hnr",k[:m],features))
                    rmse=np.sqrt(np.mean((emitted-live)**2,axis=1)).tolist()
                    for width in (16,64,128):
                        exact=np.concatenate([bounds(k[:m],query[h:h+1],features[h],width)[0]["pure"]
                                              for h in range(4)],axis=0)
                        raw_peak=live.reshape(4,-1,width).max(axis=2)
                        assert (exact>=raw_peak-1.e-10).all()
                        reachable=(exact>=pivot[:,None]+np.log(tau[:,None]/32)).any(axis=0)
                        rows.append(dict(phase_window=window,kind=label,rank=r,dot_RMSE=rmse,region_rows=width,
                                         residual_norm_fraction=(np.linalg.norm(residual,axis=1)/np.linalg.norm(q[off],axis=1)).tolist(),
                                         high_regions=int(reachable.sum()),regions=len(reachable),
                                         slack=np.quantile(exact-raw_peak,[.5,.95]).tolist()))
        records.append(dict(offset=off,cases=rows))
        print(off,[(x["kind"],x["phase_window"],max(x["dot_RMSE"]),x["high_regions"])
                   for x in rows if x["rank"]==32 and x["region_rows"]==128],flush=True)
    with args.out.open("x") as f:
        json.dump(dict(results=records,archive_sha256=case["archive_sha256"],calibration=inputs,
                       scope="granted exact projection and exact residual center; no basis fit uses evaluated PG-19 64K keys or queries"),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
