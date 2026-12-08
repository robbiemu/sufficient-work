#!/usr/bin/env python3
"""Measure the candidate cost of exact subspace support without joint association."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import numpy as np


D = 128
WIDTHS = (1, 2, 4, 8, 16, 32, 64, 128)
LEAVES = (8, 16, 32, 128)
LEVELS = {0: (39, 39, 31, 38), 383: (32, 36, 32, 43)}
COMPARATORS = {0: (3609984, 4611840), 383: (3418240, 4534272)}


def integers(x):
    """Return exact integers and their power-of-two unit for native words."""
    if not np.any(x):
        return np.zeros(x.shape, dtype=np.int64), 0
    min_exp = int(np.frexp(np.abs(x[x != 0.]))[1].min()) - 8
    scaled = np.ldexp(x, -min_exp)
    assert np.isfinite(scaled).all() and (np.abs(scaled) < (1 << 63)).all()
    words = scaled.astype(np.int64)
    assert np.array_equal(words, scaled)
    # Strip common powers of two to tighten the accumulation check.
    all_bits = int(np.bitwise_or.reduce(np.abs(words).ravel()))
    power = (all_bits & -all_bits).bit_length()-1
    return words >> power, min_exp + power


def exact_grid(levels):
    cuts = p.GRID[np.asarray(levels)].copy()
    for h,j in enumerate(levels):
        while Fraction(float(cuts[h]))**4 > Fraction(1, 1 << j):
            cuts[h] = np.nextafter(cuts[h],0.)
    return cuts


def test_order(terms, groups, width, lens, args):
    pivot, den_exp, m, n, u, cuts, truth = args
    subscore = terms[:, :, groups].reshape(len(terms), m, D//width, width).sum(axis=-1)
    data = {}
    for leaf in lens:
        caps = subscore.reshape(len(terms), m//leaf, leaf, D//width).max(axis=2).sum(axis=-1)
        truth_leaf = truth.reshape(len(terms), -1, leaf).max(axis=-1)
        assert (caps >= truth_leaf).all()
        shift = np.ldexp((np.minimum(caps, pivot[:, None])-pivot[:,None]).astype(np.float64),den_exp)
        # Positive width. As in the directed issuer, a rounded negative dot
        # difference and lower positive scale give an upper shifted score.
        inv = p.prior.inv_sqrt(D)
        log = iv.up(iv.up(shift) * inv[0])
        w = np.minimum(1., iv.exp_bounds(log, log)[1])
        probabilities = np.minimum(1., iv.up(w/cuts[:,None]))
        rows = np.repeat(probabilities.max(axis=0),leaf)
        proposed = rows >= u
        pivot_required = (caps > pivot[:,None]).any(axis=0)
        covered = int(np.count_nonzero(proposed | np.repeat(pivot_required,leaf)))
        gaps = np.ldexp((caps-truth_leaf).astype(np.float64),den_exp) / math.sqrt(D)
        data[leaf] = dict(proposal_rows=int(proposed.sum()), pivot_live_regions=int(pivot_required.sum()),
                          expected_upper_proposals=float(rows.sum()),
                          all_read_raw_K_B=(covered+n-m)*p.ROW,
                          proposal_only_raw_K_B=(int(proposed.sum())+n-m)*p.ROW,
                          max_slack_logits=float(gaps.max()),median_slack_logits=float(np.median(gaps)),
                          p95_slack_logits=float(np.quantile(gaps,.95)))
    return data


def main():
    global p, iv
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","archive","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--offset",type=int,choices=tuple(LEVELS),required=True)
    args = parser.parse_args()
    sys.path.insert(0,str(args.repo/"artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    assert p.prior.digest(args.archive)==p.prior.TEST_SHA
    off=args.offset
    with np.load(args.archive,allow_pickle=False) as z:
        n=int(z["query_positions"][off])+1
        q,keys=map(p.prior.decode,(z["q"][off,:4],z["k"][:n,0]))
    m=(n-64)//128*128
    assert m % max(LEAVES)==0 and D==q.shape[1]
    qi,qe=integers(q)
    ki,ke=integers(keys)
    assert 2*D*int(np.abs(qi).max())*int(np.abs(ki).max()) < 1 << 63
    exact=qi@ki.T
    den_exp=qe+ke
    pivot=exact.max(axis=1)
    seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    mark=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
    u=iv.down(mark)
    cuts=exact_grid(LEVELS[off])
    args_tuple = pivot, den_exp, m, n, u, cuts, exact[:, :m]
    terms = qi[:,None,:] * ki[None,:m,:]
    raw=np.ldexp((exact[:,:m]-pivot[:,None]).astype(np.float64),den_exp)/math.sqrt(D)
    observed=(np.exp(raw)/mark >= p.GRID[np.asarray(LEVELS[off]),None]).any(axis=0)
    data={}
    orders={"contiguous":np.arange(D),"rotary_pairs":np.arange(D).reshape(2,-1).T.ravel()}
    for name,order in orders.items():
        data[name]={}
        for width in WIDTHS:
            result=test_order(terms,order,width,LEAVES,args_tuple)
            assert min(r["proposal_rows"] for r in result.values())>=int(observed.sum())
            data[name][width]=result
            print(off,name,width,result[16]["proposal_rows"],round(result[16]["median_slack_logits"],2),flush=True)
    with args.output.open("x") as stream:
        json.dump(dict(archive_sha256=p.prior.TEST_SHA,offset=off,pool=m,levels=LEVELS[off],
                       actual_sample_rows=int(observed.sum()),key_comparator_B=COMPARATORS[off],profiles=data),
                  stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
