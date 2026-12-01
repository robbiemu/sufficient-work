#!/usr/bin/env python3
"""Replay sparse FP64 boundary discrepancies from a complete bypass JSONL."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_shared_pivots as base
import replay_tc_staged_pivots as staged


@torch.inference_mode()
def run(a):
    data=[json.loads(line) for line in a.log.read_text().splitlines() if line.startswith('{')]
    setup=data[0]
    dev=torch.device(setup['device'])
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    selected=[r for r in data[1:] if r['method']=='bypass_policy' and r['fp64_disagreements']]
    with np.load(a.trace,allow_pickle=False) as t:
        def get(k):
            return torch.as_tensor(t[k],device=dev)
        w,b=get('W').float(),get('b').float() if 'b' in t else None
        x,y=get('candidate_h').float(),get('candidate_labels').long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
    assert Path(a.trace).name==setup['trace'] and len(x)==setup['n']
    if selected:
        # Preserve the original oracle's GEMM shape for all physical directions.
        audit_ids=setup['physical_query_ids']
        gold_all=base.audit_scores(w,b,x,y,vs[audit_ids],ys[audit_ids])
    for r in selected:
        phys=r['query_ids']
        v,vy=vs[phys],ys[phys]
        u=base.residual(v,vy,w,b)
        gold=gold_all[:,[setup['physical_query_ids'].index(i) for i in phys]]
        tau=x.new_tensor(r['thresholds'])
        h=x@v.T+int(b is not None)
        dense=base.scores(linear(x,w,b).softmax(1),h,u,y)
        plan=staged.prepare(w,b,u,vy,setup['stops'],setup['rank'])
        (raw,pending,_),_,_=staged.staged(w,b,x,y,v,u,tau,setup['stops'],plan)
        policy=dense>tau if r['branch']=='dense' else raw
        bad=policy!=(gold>tau.double())
        assert int(bad.sum())==r['fp64_disagreements']
        cases=[]
        for i,j in torch.nonzero(bad).tolist():
            cases.append(dict(candidate=i,validation=phys[j],dense32_score=float(dense[i,j]),
                              score64=float(gold[i,j]),cutoff=float(tau[j]),branch=r['branch'],
                              staged_fallback=bool(pending[i,j]),policy_fallback_or_dense=(
                                  r['branch']=='dense' or bool(pending[i,j]))))
        base.emit('boundary',q=r['q'],offset=r['offset'],cut=r['cut'],device=str(dev),cases=cases)
    if not selected:
        base.emit('boundary',device=str(dev),cases=[])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace',required=True,type=Path)
    p.add_argument('--log',required=True,type=Path)
    run(p.parse_args())
