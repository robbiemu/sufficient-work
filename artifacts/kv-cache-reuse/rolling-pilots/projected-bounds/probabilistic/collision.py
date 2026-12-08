"""Optimistic lower bounds for single-probe concatenated angular LSH on the frozen capture."""
import argparse
import json
import math
from pathlib import Path

import numpy as np


def pbit(a):
    return .5 + np.arcsin(np.clip(a, -1, 1))/math.pi


def certain_floor(rows, upper, p_ratio, near, d, rmax):
    """Lower bound with free bin precision, independent per-row parameters and R >= norm.

    A table must serve its bin with per-qualifier miss probability <= d. The cap rmax
    prices one directory line per table. Ignoring all other lookup costs only helps.
    For a qualifying row the actual inclusion probability is at least 1-d.
    """
    loss = -math.log(d)
    need = -math.expm1(-loss/rmax)
    best_k = np.where(upper >= 1, 100000000., np.log(need) / np.log(np.minimum(upper,1-1e-15)))
    best_k = np.maximum(1, np.floor(best_k))
    # For far rows, it is unfavorable to query more deeply than this, or to use fewer
    # tables than -log(d)*(1-p_t^k)/p_t^k. Both inequalities hold for every feasible k.
    # log[(1-u^k)r^k] is concave in k, so its minimum is at an endpoint.
    last = np.minimum(best_k, 100000)
    product = np.minimum((1-upper)*p_ratio, (1-upper**last)*p_ratio**last)
    best = np.where(best_k>100000,0.,-np.expm1(-loss*product))
    return np.where(rows, 1-d, np.where(near, best, 0))


def evaluate(keys, q, scores, maxima, cuts, center, rmax, risk):
    delta = keys-center
    knorm = np.linalg.norm(delta,axis=1)
    qnorm = np.linalg.norm(q,axis=1)
    denom = knorm[None,:] * qnorm[:,None]/math.sqrt(keys.shape[1])
    bias = q@center/math.sqrt(keys.shape[1])
    s = (scores-bias[:,None])/denom
    assert np.max(np.abs(delta@q.T/math.sqrt(keys.shape[1]) - (scores-bias[:,None]).T)) < 1e-11
    theta = ((maxima+cuts-bias)[:,None])/denom
    true = scores >= (maxima+cuts)[:,None]
    possible = theta <= 1
    # Grant testing each radius upper endpoint and each norm for free, choose the most
    # favorable radius for each lower bound and allow all heads to share paid rows.
    # (p(a z)/p(t z)) decreases in z when a<t. For negative t the largest p(t z)
    # over the padded radii is 1/2; positive t is maximized at the true radius.
    upper = pbit(np.maximum(0,theta))
    p_ratio = np.minimum(1, pbit(s)/np.maximum(np.finfo(float).tiny, pbit(theta)))
    floor = certain_floor(true, upper, p_ratio, possible, risk, rmax)
    return dict(head_rows=floor.sum(1).tolist(), shared_rows=float(floor.max(0).sum()),
                max_head=float(floor.sum(1).max()), qualifying=true.sum(1).tolist(), max_theta=np.max(theta,axis=1).tolist())


def main():
    p=argparse.ArgumentParser()
    p.add_argument("path",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    result=[]
    for off in (0,383):
        with np.load(args.path/f"g{off}.npz", allow_pickle=False) as g:
            keys,q,scores,ma,tail,stops=(g[name] for name in ("keys","q","unshifted","maxima","tail","stops"))
            budget = 3609984 if not off else 3418240
            for c,center in [("zero",np.zeros(keys.shape[1])),("first4096",keys[:4096].mean(0))]:
                for label,cut in [("pivot",np.zeros(4)),("original_tau",-stops*math.log(2)/4),
                                  ("necessary",g["necessary_cut"]),("replayed_allowance",g["late_cut"])] + [
                                      (f"gap_{j}",np.full(4,-j)) for j in (3,5,7,9,11)]:
                    for risk in (.05,.0025):
                        cap=(budget-int(tail)*256-1)//128
                        stats=evaluate(keys,q,scores,ma,cut,center,cap,risk)
                        row={**stats,"offset":off,"center":c,"cutoff":label,"risk_per_item":risk,
                             "rmax":cap,"K_B_expectation_floor":(int(tail)+stats["shared_rows"])*256}
                        result.append(row)
                        print(off,c,label,risk,round(stats["shared_rows"]),round(row["K_B_expectation_floor"]),flush=True)
    with args.output.open("x") as h:
        json.dump(result,h,indent=2,sort_keys=True)
        h.write("\n")

if __name__ == "__main__":
    main()
