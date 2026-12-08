#!/usr/bin/env python3
"""Combine upper region caps, chronological small marks and the 32-byte row cells."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np


WIDTHS = (16, 32, 64, 128)
T_CHOICES = (1/128, 1/64, 1/32, 1/16, 1/8, 1/4)


def assess(parent, rows, live, mark, pivot, tau, observed, t, width, suffix, budget):
    heads, pool = rows.shape
    assert parent.shape == (heads,pool//width)
    # An optimistic addressed terminal ledger, with exact archived stops,
    # pivot and clocks. A region below t*tau is irrelevant for all U>t.
    threshold = pivot[:,None]+np.log(t*tau[:,None])
    reaches = np.repeat((parent >= threshold).any(axis=0),width)
    row_upper = np.minimum(rows,np.repeat(parent,width,axis=1))
    row_proposals = (row_upper >= (pivot+np.log(tau))[:,None]+np.log(mark[None])).any(axis=0)
    minimum = mark <= t
    proposals = (reaches & row_proposals) | (~reaches & minimum)
    assert not np.any(observed & ~proposals)
    # Pivot rows possible under the same caps all lie in reached regions.
    # The exact pivot is already granted, but buy every still possible
    # challenger and row 0 to account for a simple funded implementation.
    pivot_possible = (row_upper >= pivot[:,None]).any(axis=0)
    assert np.all(~pivot_possible | reaches)
    proposals |= pivot_possible
    proposals[0] = True
    fine_B = int(reaches.sum())*32
    raw_B = (int(proposals.sum())+suffix)*256
    budget_left = budget-(fine_B+raw_B)-33408
    return dict(width=width,t=t,coarse_regions=int(reaches[::width].size),
                coarse_reached=int(reaches[::width].sum()),row_cells_B=fine_B,direct_keys_B=raw_B,
                pivot_possible=int(pivot_possible.sum()),skip_clock_keys=int((~reaches&minimum).sum()),
                sealed_raw_rows=int(proposals.sum()),max_B_per_coarse_logical_record=int(budget_left//(pool//width)),
                headroom_before_all_coarse_B=budget_left,actual_ordinary_unopened_fraction=
                (np.exp(live[:,~proposals]-pivot[:,None]).sum(1)).tolist())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","row_packet","region_caps","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    sys.path.insert(0,str(a.row_packet))
    import physical_rows as phys
    capture=a.raw/"pg19-65536/layer_17.npz"
    basis,widths=phys.train(a.raw,"external-ends",256)
    pub=phys.Records(basis,widths)
    data=[]
    with np.load(a.region_caps,allow_pickle=False) as grant:
        for writer,q,k,v,src,native,split,directed,seals in phys.prepared(capture):
            for seal in seals[len(pub.history):]:
                pub.write(k[pub.m:seal["pool"]])
            sidecar=phys.Reader(pub,q)
            off,m=src["offset"],src["m"]
            n=src["n"]
            assert m==pub.m
            rows=np.transpose(np.stack([sidecar.block(j)[0] for j in range(m//phys.wire.LEAF)]),(1,0,2)).reshape(4,m)
            lo,hi=phys.prior.scores(q,phys.prior.decode(k))
            live=q@phys.prior.decode(k).T/math.sqrt(128)
            assert (rows >= live[:,:m]).all()
            pivot,tau,mark=tuple(grant[f"{field}_{off}"] for field in ("pivot","tau","marks"))
            assert np.all(pivot <= live.max(axis=1)+(1e-12))
            assert np.array_equal(tau,phys.wire.GRID[np.asarray(directed["stops"])])
            observed=(np.exp(live[:,:m]-live.max(axis=1,keepdims=True)) >= tau[:,None]*mark).any(axis=0)
            out=dict(offset=off,raw_true_hits=int(observed.sum()),split_K_B=split["paid_K_B"],endpoints={})
            for variant in ("exact","exact_plus1","exact_plus2","covariance","band48","band64","paid_existing_rails"):
                options=[]
                for w in WIDTHS:
                    if variant=="paid_existing_rails":
                        if w != phys.wire.PAGE:
                            continue
                        parent=sidecar.pages
                    else:
                        parent=grant[f"{variant}_{off}_{w}"]
                    assert np.all(parent >= live[:,:m].reshape(4,-1,w).max(axis=2)-1e-9)
                    for t in T_CHOICES:
                        result=assess(parent,rows,live[:,:m],mark,pivot,tau,observed,t,w,n-m,split["paid_K_B"])
                        # Convert reported unnormalized unseen weight to ordinary fraction.
                        den=np.exp(live-pivot[:,None]).sum(1)
                        result["actual_ordinary_unopened_fraction"]=(np.asarray(result["actual_ordinary_unopened_fraction"])/den).tolist()
                        if variant=="paid_existing_rails":
                            result["existing_rails_K_B"]=split["paid_K_B"]-result["headroom_before_all_coarse_B"]+sidecar.page_B
                        options.append(result)
                out["endpoints"][variant]=options
                best=max(options,key=lambda z:z["headroom_before_all_coarse_B"])
                print(off,variant,{k:best[k] for k in ("width","t","coarse_reached","coarse_regions",
                                                    "headroom_before_all_coarse_B","max_B_per_coarse_logical_record")},flush=True)
            data.append(out)
    with a.out.open("x") as f:
        json.dump(dict(results=data,capture_sha256=phys.prior.TEST_SHA,region_caps_sha256=phys.prior.digest(a.region_caps),
                       protocol="lookup floor with original terminal marks, pivot and stops; grant unless existing paid rails; full region scan and no adaptive proof in this diagnostic"),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
