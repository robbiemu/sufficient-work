#!/usr/bin/env python3
"""Give the approximate reader mark-blind high-weight addresses and live sums."""

import argparse
from fractions import Fraction as F
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np


TARGETS = (.001, .0025, .005, .01, .02, .04)
WIDTHS = (16, 64, 256, 1024, 65536)
MAX_GAPS = (0., 1., 2., 4.)


def load(name, source):
    spec = importlib.util.spec_from_file_location(name, source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cut_order(score, m, width):
    starts = np.arange(0,m,width)
    masses = np.add.reduceat(np.exp(score[:,:m]),starts,axis=1)
    all_mass = np.exp(score).sum(axis=1)
    priorities = (masses/all_mass[:,None]).max(axis=0)
    order = np.argsort(-priorities,kind="stable")
    remain = np.pad(np.cumsum(masses[:,order[::-1]],axis=1)[:,::-1],((0,0),(0,1)))
    for target in TARGETS:
        count = int(np.flatnonzero((remain/all_mass[:,None]).max(axis=0) <= target)[0])
        regions = np.sort(order[:count])
        ids = np.concatenate([np.arange(starts[r],min(starts[r]+width,m)) for r in regions])
        yield target, ids, count


def replacement_measure(upper, lo, omitted):
    # The top-level total and the purchased lower mass are unshifted.
    omit = iv.positive_sum_bounds(upper[:,omitted])[1]
    root_upper = iv.positive_sum_bounds(upper)[1]
    bought_lower = iv.positive_sum_bounds(lo[:,~omitted])[0]
    subtract = np.maximum(0.,iv.up(root_upper-bought_lower))
    return omit, subtract, root_upper


def score_moments(shifted, truth_B, omitted):
    """Optimistic moment precision diagnostic. No check or output relies on it."""
    h,m = shifted.shape
    levels = {}
    for width in WIDTHS:
        total = np.zeros((len(MAX_GAPS),h))
        for start in range(0,m,width):
            block = shifted[:,start:start+width][:,omitted[start:start+width]]
            if not block.size:
                continue
            mu, var = block.mean(axis=1),block.var(axis=1)
            max_true = block.max(axis=1)
            for i, gap in enumerate(MAX_GAPS):
                b = max_true+gap
                d = b-mu
                denominator = var+d*d
                p = np.divide(var,denominator,out=np.zeros_like(var),where=denominator>0.)
                a = mu-np.divide(var,d,out=np.zeros_like(var),where=d>0.)
                total[i] += block.shape[1]*(p*np.exp(b)+(1.-p)*np.exp(a))
        assert np.all(total[0]>=truth_B*(1.-2.e-9))
        levels[str(width)] = {str(g): row.tolist() for g,row in zip(MAX_GAPS,total/truth_B,strict=True)}
    return levels


def logit_moment_example():
    # The interpolation upper is tight at a and b.
    a,b,p = -2.,1.,.25
    mu=(1.-p)*a+p*b
    var=p*(b-mu)**2+(1.-p)*(a-mu)**2
    d=b-mu
    return dict(points=[a,b],probability_at_b=p,mean=mu,variance=var,upper_b=b,
                inferred_weight_at_b=var/(var+d*d),inferred_lower_point=mu-var/d)


def run_cut(q, k, v, ids, m, n, seed, vmax, issuer, shadow):
    lo,upper,score,truth,full_words = shadow
    chosen = np.zeros(n,dtype=bool)
    chosen[ids] = True
    chosen[m:] = True
    omitted = ~chosen
    w = approx.obtain_retained(q,k,ids,m,n)
    bl,bu,root_U = replacement_measure(upper,lo,omitted)
    shift_lo=w["pivot_scaled_lo"]
    B = np.minimum(iv.up(bl/shift_lo),iv.up(bu/shift_lo))
    pivot_from_total = np.all(B < 1.)
    ks = len(ids)+n-m
    raw_B = ks*p.ROW
    tail = issuer.ValueStore(v[:n],m)
    tail_weight = w["nominal"][:,len(ids):]
    ticks = tail_weight.sum(1),tail_weight @ tail.tail
    retained = w["w"]
    ret_lo = iv.positive_sum_bounds(retained[0])[0]
    ret_hi = iv.positive_sum_bounds(retained[1])[1]
    norm = max(vmax,float(iv.norm_bounds(tail.tail)[1].max()))
    actual_ordinary = truth[:,omitted].sum(axis=1)
    head_total = truth.sum(axis=1)
    record = dict(sealed_rows_read=len(ids),key_raw_B=raw_B,
                  aggregate_root_table_B=p.LINE,
                  exact_cut_mass_cap=B.tolist(),root_subtracted_cap=iv.up(bu/shift_lo).tolist(),
                  actual_ordinary_unopened_fraction=(actual_ordinary/head_total).tolist(),
                  pivot_proved_by_omitted_total=bool(pivot_from_total))
    # Range reporting and both forms of live mass are granted. Only a root
    # record is priced here. Moment diagnostics are separate from the issuer.
    if not pivot_from_total:
        return record | dict(dense_completion=True,completion_reason="pivot")
    assert np.array_equal(w["pivot"],score.argmax(axis=1))
    optimistic = .05*ret_hi*norm/vmax
    if np.any(B>optimistic):
        return record | dict(dense_completion=True,completion_reason="ordinary")
    marks, states, visits = approx.acquired_tape(m,ids,seed)
    u = full_words
    assert np.array_equal(marks,u[ids])
    h = len(q)
    grid = issuer.glo,issuer.ghi
    possible,certain = issuer.entry_bounds(retained[0][:,:len(ids)],retained[1][:,:len(ids)],marks)
    heavy_possible = np.searchsorted(-grid[0],-retained[1][:,:len(ids)])
    heavy_certain = np.searchsorted(-grid[1],-retained[0][:,:len(ids)])
    result, anchor = {}, [None]*h
    double_v = p.prior.decode(v[:n])
    values_dense = (truth @ double_v)/head_total[:,None]
    rms = np.sqrt((truth @ np.einsum("ij,ij->i",double_v,double_v))/head_total)
    for level in range(p.END):
        for head in range(h):
            if head in result:
                continue
            hits = certain[head] <= level
            assert np.array_equal(hits,possible[head] <= level)
            chosen_hits = np.flatnonzero(hits)
            is_heavy = heavy_certain[head,hits] <= level
            assert np.array_equal(is_heavy,heavy_possible[head,hits] <= level)
            assert np.array_equal(certain[head,hits],possible[head,hits])
            hot,light = chosen_hits[is_heavy],chosen_hits[~is_heavy]
            values = tail.rows(ids[hits])
            x = issuer.emitted(head,level,ticks,w["nominal"][head,chosen_hits],values,is_heavy)
            known_weights = tuple(np.r_[a[head,len(ids):],a[head,hot]] for a in retained)
            known_values = np.concatenate((tail.tail,values[is_heavy]))
            rec,anchor[head] = gate.check(level,grid,vmax,known_weights,known_values,values[~is_heavy],
                                          certain[head,light],marks[light],x,anchor[head])
            allowance = approx.allowed_mass(rec,x,vmax,(float(ret_lo[head]),float(ret_hi[head])),norm)
            if allowance < F(float(B[head])):
                continue
            retained_HT = float(gate.positive_lo(gate.pslo(retained[0][head,hot])+
                                                 gate.positive_lo(grid[0][level]*len(light))))
            omission = approx.omission_bounds(float(B[head]),level,*grid,retained_HT)
            tau = p.GRID[level]
            sampled = truth[head,:m] >= tau*u
            missing = sampled & omitted[:m]
            missed_HT = float(np.maximum(tau,truth[head,:m][missing]).sum())
            actual_error = float(np.linalg.norm(x.astype("f8")-values_dense[head])/rms[head])
            assert np.array_equal(ids[hits],np.flatnonzero(sampled & chosen[:m]))
            assert missed_HT <= omission["HT_upper"] and int(missing.sum()) <= omission["count_upper"]
            assert actual_error <= .05
            allowed_unshifted = F(float(shift_lo[head]))*allowance
            rest_room = allowed_unshifted-F(float(bu[head]))
            result[head] = dict(stop=level,omission=omission,missed_count=int(missing.sum()),
                                missed_heavy=int(np.count_nonzero(missing & (truth[head,:m]>=tau))),
                                missed_HT=missed_HT,actual_FP32_original_RMS=actual_error,
                                root_additional_slack_fraction_lower=approx.float_lower(rest_room/F(float(root_U[head]))),
                                FP32_words_sha256=p.prior.sha(x.astype("<f4").tobytes()))
        if len(result)==h:
            break
    record.update(clocks=states,clock_visits=visits,head_checks=result,exact_V_B=(len(tail.stored)+n-m)*p.ROW,
                  dense_completion=len(result)!=h,completion_reason="guard" if len(result)!=h else None)
    if np.all(actual_ordinary>0):
        record["moment_oracle_mass_ratios"]=score_moments(score[:,:m]-score.max(axis=1,keepdims=True),actual_ordinary,
                                                        omitted[:m])
    return record


def main():
    global p,iv,approx,gate
    if not __debug__:
        raise RuntimeError("use assertion-enabled Python")
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","archive","out"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    root=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path[:0]=[str(root/"progressive-prefix"),str(args.repo/"scripts")]
    import progressive_rows as p
    import kv_cert_intervals as iv
    assert p.prior.digest(args.archive)==p.prior.TEST_SHA
    approx=load("approximate",root/"bound-slack/approximate/approximate_slack.py")
    issuer=load("issuer",root/"directed-sampled-output/replay.py")
    gate=load("gate",root/"directed-sampled-output/gate.py")
    issuer.p,issuer.iv=p,iv
    approx.p,approx.iv,approx.gate=p,iv,gate
    gate.logs=approx.budgets
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    ledger=json.loads((root/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())
    panel=next(c["rows"] for c in ledger["cases"] if c["nominal"]==65536)
    data=[]
    for endpoint in panel:
        off=endpoint["offset"]
        with np.load(args.archive,allow_pickle=False) as raw:
            q=p.prior.decode(raw["q"][off,:4])
            n=int(raw["query_positions"][off])+1
            k,v=raw["k"][:n,0],raw["v"][:n,0]
        m=endpoint["pool"]
        seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
        tape=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        assert p.prior.sha(tape.astype("<f8").tobytes())==endpoint["shared_mark_sha256"]
        decoded=p.prior.decode(k)
        score=q@decoded.T/math.sqrt(p.D)
        truth=np.exp(score-score.max(axis=1,keepdims=True))
        lo,upper=iv.exp_bounds(*iv.scores(q,decoded))
        vmax=float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
        shadow=(lo,upper,score,truth,tape)
        result=dict(offset=off,pool=m,n=n,split_K_B=endpoint["split"]["query_K_B"],
                    split_V_B=endpoint["common"]["V_B"],cases=[])
        complete=None
        for width in (1,8,16,64,256):
            for target,ids,count in cut_order(score,m,width):
                if (len(ids)+n-m)*p.ROW >= result["split_K_B"]:
                    result["cases"].append(dict(width=width,target=target,regions=count,key_raw_B=(len(ids)+n-m)*p.ROW,
                                                budget_exceeded=True))
                    continue
                cut=run_cut(q,k,v,ids,m,n,seed,vmax,issuer,shadow)
                # A successful probe prices original K and sampled V. A failed
                # probe buys their union with the same reviewed dense completion.
                if cut["dense_completion"]:
                    if complete is None:
                        complete=approx.full_completion(q,k,v)
                    cut["dense_replacement"]=complete | dict(K_B=n*p.ROW+p.LINE,V_B=n*p.ROW,norm_B=p.LINE)
                result["cases"].append(dict(width=width,target=target,regions=count,**cut))
                print(off,width,target,len(ids),cut["completion_reason"],flush=True)
        data.append(result)
    with args.out.open("x") as stream:
        json.dump(dict(results=data,capture_sha256=p.prior.TEST_SHA,example=logit_moment_example(),
                       grant="score-ranked mark-blind regions and true mass. No index construction or retrieval included.",
                       manufacture_scans_raw_K=True),stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    main()
