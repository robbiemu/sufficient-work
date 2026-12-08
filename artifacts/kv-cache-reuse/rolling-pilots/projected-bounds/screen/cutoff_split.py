#!/usr/bin/env python3
"""Price a high-score exclusion followed by shared small-mark discovery."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from block_support import COMPARATORS, D, LEVELS, integers


def exact_cutoff_grant(ratios, marks):
    # A row can be excluded without a key read for t in [r_i, U_i).
    candidates = np.r_[0., ratios[ratios < 1.], marks, 1.]
    cutoffs = np.unique(candidates)
    low = ratios < marks
    events = np.zeros(len(cutoffs), dtype=np.int64)
    np.add.at(events,np.searchsorted(cutoffs,ratios[low]),1)
    np.add.at(events,np.searchsorted(cutoffs,marks[low]),-1)
    disallowed = len(ratios)-np.cumsum(events)
    high = len(ratios)-np.searchsorted(np.sort(ratios),cutoffs,side="right")
    uniform_expectation = high+(len(ratios)-high)*cutoffs
    return cutoffs,disallowed,high,uniform_expectation


def endpoint(q,k,m,n,off,p):
    qi,qe=integers(q)
    ki,ke=integers(k)
    assert 2*D*int(np.abs(qi).max())*int(np.abs(ki).max())<1<<63
    raw=qi@ki.T
    pivot=raw.max(axis=1)
    known=raw[:,np.r_[0,np.arange(m,n)]].max(axis=1)
    exact_relative=np.ldexp((raw[:,:m]-pivot[:,None]).astype(np.float64),qe+ke)/math.sqrt(D)
    exact_absolute=np.ldexp(pivot.astype(np.float64),qe+ke)/math.sqrt(D)
    tau=p.GRID[np.asarray(LEVELS[off])]
    ratio=np.exp(exact_relative)/tau[:,None]
    r=ratio.max(axis=0)
    seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    mark=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
    true=r>=mark
    t,counts,high,theory=exact_cutoff_grant(r,mark)
    assert np.all(counts >= true.sum())

    def compute(j):
        cutoff=float(t[j])
        w=(cutoff*tau).tolist()
        assert cutoff > 0.
        winners=r>cutoff
        marked=mark<=cutoff
        needed=winners | marked
        assert np.all(needed | ~true)
        assert int(needed.sum()) == counts[j]
        price=(int(needed.sum())+n-m)*p.ROW
        return dict(cutoff=cutoff,per_head_weight_cutoff=w,per_head_logit_cutoff=(exact_absolute+np.log(w)).tolist(),
                    per_head_above_cutoff=(ratio>cutoff).sum(axis=1).tolist(),above_cutoff_rows=int(high[j]),
                    low_marks_rows=int(marked.sum()),union_raw_rows=int(counts[j]),
                    expected_union_given_fixed_t=float(theory[j]),raw_query_K_B=price,
                    room_before_split_query_B=COMPARATORS[off][0]-price)
    return dict(offset=off,pool=m,levels=LEVELS[off],true_union_rows=int(true.sum()),
                exact_pivot_funded_by_row0_and_tail=bool(np.all(known==pivot)),true_pivots=raw.argmax(axis=1).tolist(),
                min_realized=compute(int(counts.argmin())),min_expected=compute(int(theory.argmin())))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("repo","archive","output"):
        ap.add_argument(field,type=Path)
    args=ap.parse_args()
    sys.path.insert(0,str(args.repo/"artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix"))
    import progressive_rows as p
    assert p.prior.digest(args.archive)==p.prior.TEST_SHA
    output=[]
    with np.load(args.archive,allow_pickle=False) as z:
        keys=p.prior.decode(z["k"][:,0]); q=p.prior.decode(z["q"][[0,383],:4])
        for off,query in zip(LEVELS,q,strict=True):
            n=int(z["query_positions"][off])+1
            m=(n-64)//128*128
            output.append(endpoint(query,keys[:n],m,n,off,p))
    with args.output.open("x") as stream:
        json.dump(dict(archive_sha256=p.prior.TEST_SHA,results=output),stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__=="__main__":
    main()
