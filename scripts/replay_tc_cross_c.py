#!/usr/bin/env python3
"""Matched retained-budget C1 comparison; needs replay_tc_c1.py beside this file or --baseline-dir."""
import argparse
import json
import math
import statistics
import sys
from pathlib import Path
from time import perf_counter

import torch


def measure(device, fn):
    if device.type == 'cuda':
        torch.cuda.synchronize(device)
    start = perf_counter()
    value = fn()
    if device.type == 'cuda':
        torch.cuda.synchronize(device)
    return value, 1000 * (perf_counter() - start)


def summary(A, pilot, rank, levels, chunk):
    options = {'driver': 'gesvd'} if A.is_cuda else {}
    _, _, vh = torch.linalg.svd(pilot, full_matrices=False, **options)
    U = vh[:rank].T.contiguous()
    del vh
    H = A.new_zeros(rank, A.size(1))
    K = A.new_zeros(rank, rank)
    beta = A.new_zeros(len(levels))
    for a in A.split(chunk):
        c = a @ U
        H.addmm_(c.T, a)
        K.addmm_(c.T, c)
        for j, k in enumerate(levels):
            beta[j] += (a - c[:, :k] @ U[:, :k].T).square_().sum()
    return U, H, K, beta


def eligible(bank, score, delta, guard, exact=None):
    pivot = score.argmin(-1)
    b = bank[torch.arange(len(bank), device=bank.device), pivot][:, None]
    # Positive eigenvalue of bb' - ee' (or zero if negative semidefinite).
    diff, add = b - bank, b + bank
    diameter = diff.norm(dim=-1) * add.norm(dim=-1)
    lam = ((diff * add).sum(-1) + diameter).clamp_min_(0) * .5
    upper = score.gather(1, pivot[:, None]) - score + delta * lam
    keep = upper >= -guard
    keep.scatter_(1, pivot[:, None], True)
    if exact is not None:
        difference = exact.gather(1, pivot[:, None]) - exact
        excess = (difference - upper - guard).clamp_min_(0).amax().item()
        return keep, excess
    return keep


def probe(bank, state, k, j, exact=None, retain=False):
    U, H, K, beta = state
    x = bank @ U[:, :k]
    moment = bank @ H[:k].T
    pos = 2 * (moment * x).sum(-1)
    neg = ((x @ K[:k, :k]) * x).sum(-1)
    # Empirical roundoff buffer, not an interval enclosure of the backend kernels.
    scale = (pos.abs() + neg.abs() + beta[j] * bank.square().sum(-1)).amax(-1, keepdim=True)
    keep = eligible(bank, pos - neg, beta[j], 128 * torch.finfo(bank.dtype).eps * scale, exact)
    return (keep,x,pos-neg,pos.abs()+neg.abs()) if retain else keep


def sparse_refine(bank,state,k,keep,prior_x,prior_score,prior_scale):
    U,H,K,beta=state
    width=bank.size(1)
    ix=(keep & (keep.sum(-1)>1)[:,None]).flatten().nonzero().flatten()
    if not len(ix):
        return keep,0
    group=ix//width
    e=bank.flatten(0,1).index_select(0,ix)
    x=prior_x.flatten(0,1).index_select(0,ix)
    y=e@U[:,k:]
    extra=2*((e@H[k:].T)*y).sum(-1)
    cross=((x@(K[:k,k:]+K[k:,:k].T))*y).sum(-1)
    tail=((y@K[k:,k:])*y).sum(-1)
    score=prior_score.flatten().index_select(0,ix)+extra-cross-tail
    table=bank.new_full(keep.shape,torch.inf)
    table.flatten().index_copy_(0,ix,score)
    winners=table.argmin(-1)
    b=bank[group,winners[group]]
    diff,add=b-e,b+e
    lam=((diff*add).sum(-1)+diff.norm(dim=-1)*add.norm(dim=-1)).clamp_min_(0)*.5
    scale=prior_scale.flatten().index_select(0,ix)+extra.abs()+cross.abs()+tail.abs()+beta[1]*e.square().sum(-1)
    bucket=bank.new_zeros(keep.shape)
    bucket.flatten().index_copy_(0,ix,scale)
    guard=256*torch.finfo(bank.dtype).eps*bucket.amax(-1)[group]
    possible=table[group,winners[group]]-score+beta[1]*lam>=-guard
    keep.flatten().index_copy_(0,ix,possible)
    return keep,len(ix)


def finish(A, bank, keep, base, args):
    more = keep.sum(-1) > 1
    candidates = keep & more[:, None]
    flat_index = candidates.flatten().nonzero().flatten()
    slots = len(flat_index)
    winner = keep.to(torch.int32).argmax(-1)
    fallback = 'none'
    if slots:
        n, d = A.shape
        subset = bank.flatten(0, 1).index_select(0, flat_index)[None]
        fallback = 'direct' if n * slots <= d * (n + slots) else 'gram'
        if fallback == 'direct':
            scores = base.direct_scores(A[None], subset, args.chunk, args.tile)[0]
        else:
            scores = base.gram_scores((A.T @ A)[None], subset)[0]
        packed = bank.new_full((bank.size(0) * bank.size(1),), torch.inf)
        packed.index_copy_(0, flat_index, scores)
        winner = torch.where(more, packed.view_as(keep).argmin(-1), winner)
    return winner, keep, slots, fallback


def experiment(A, W, source, args, base):
    device = A.device
    pilot, A = A[:args.pilot], A[args.pilot:]
    levels = [args.coarse, args.fine]
    n, d = A.shape
    o = len(W)
    if not (0 < args.coarse < args.fine <= min(pilot.shape)) or n < 2:
        raise ValueError('require coarse < fine <= min(pilot_rows,width), and evaluation rows')
    group = min(args.group_size, d)
    if d % group:
        raise ValueError('width must be divisible by group size')
    bank, bank_ms = measure(device, lambda: base.candidate_bank(W, group, 'full', 3, base.PILOT_SCALES)[0].contiguous())
    cap = 2 * args.fine * d + args.fine ** 2 + 2
    # Up to 2l-1 returned FD rows (plus scalar); both methods fit the same retained cap.
    fd_rank = min((int((cap - 1) // d) + 1) // 2, d, max(1, n // 2))
    cap_rows = (cap-1)//d
    def ending_rows(rank):
        return n if n<2*rank else rank-1+((n-2*rank)%(rank+1))
    fitted_fd_rank = max(r for r in range(1,min(d,cap_rows+1,n//2)+1) if ending_rows(r)<=cap_rows)
    exact = base.direct_scores(A.double()[None], bank.flatten(0, 1).double()[None], args.chunk, args.tile)[0].view(o,-1)
    truth = exact.argmin(-1)
    methods = ['gram','direct','fd','fd_fitted','pilot_coarse','pilot_fine','pilot_cascade','pilot_sparse']
    times = {m: [] for m in methods}
    detail = {}
    for rep in range(args.repeats + 1):
        for name in methods[rep % len(methods):] + methods[:rep % len(methods)]:
            def run():
                meta = {}
                if name in ('gram', 'direct'):
                    if name == 'gram':
                        gram, setup = measure(device, lambda: A.T @ A)
                        sc = base.gram_scores(gram[None], bank.flatten(0, 1)[None])
                    else:
                        setup = 0.
                        sc = base.direct_scores(A[None], bank.flatten(0, 1)[None], args.chunk, args.tile)
                    return sc.view(o,-1).argmin(-1), setup, dict(summary_bytes=(d*d*A.element_size() if name=='gram' else 0))
                if name.startswith('fd'):
                    selected_rank = fitted_fd_rank if name=='fd_fitted' else fd_rank
                    (B, delta, work), setup = measure(device, lambda: base.frequent_directions(A[None],selected_rank,'eigh'))
                    score, pivot = base.sketch_scores(B, bank[None])
                    keep = base.bounds(score,pivot,delta,bank[None],64)['keep'][0]
                    meta.update(fd_rank=selected_rank, fd_rows=B.size(1), factorizations=work['factorizations'],
                                summary_bytes=(B.untyped_storage().nbytes() if B.untyped_storage().data_ptr()!=A.untyped_storage().data_ptr() else B.numel()*A.element_size()) + A.element_size())
                else:
                    ks = levels if name in ('pilot_cascade','pilot_sparse') else [args.coarse if name=='pilot_coarse' else args.fine]
                    r = ks[-1]
                    state,setup = measure(device, lambda: summary(A,pilot,r,ks,args.chunk))
                    if name=='pilot_sparse':
                        keep,x,sc,scale=probe(bank,state,ks[0],0,retain=True)
                    else:
                        keep=probe(bank,state,ks[0],0)
                    meta.update(summary_bytes=sum(x.numel()*x.element_size() for x in state),
                                beta=state[-1], pilot_svd_shape=list(pilot.shape), rank=r,
                                first_unresolved_outputs=(keep.sum(-1)>1).sum(),
                                calibration_build_gemm_flops=2*n*(2*d*r+r*r+d*sum(ks)))
                    if name=='pilot_sparse':
                        keep,meta['refinement_slots']=sparse_refine(bank,state,ks[0],keep,x,sc,scale)
                    elif len(ks)>1:
                        ix = (keep.sum(-1)>1).nonzero().flatten()
                        meta['refinement_slots']=len(ix)*bank.size(1)
                        if len(ix):
                            refined = probe(bank.index_select(0,ix),state,r,1)
                            keep.index_copy_(0,ix,refined & keep.index_select(0,ix))
                if meta['summary_bytes'] > cap*A.element_size():
                    raise AssertionError('retained budget exceeded')
                winner, keep, slots, fallback = finish(A,bank,keep,base,args)
                meta.update(kept_mask=keep, fallback_slots=slots,fallback=fallback)
                return winner, setup, meta
            (winner, setup, meta), elapsed=measure(device,run)
            if 'beta' in meta:
                meta['beta']=meta['beta'].tolist()
                meta['first_unresolved_outputs']=int(meta['first_unresolved_outputs'])
            keep=meta.pop('kept_mask',None)
            if not torch.equal(winner,truth) or (keep is not None and not keep.gather(1,truth[:,None]).all()):
                raise AssertionError(f'{source} {name}: FP64 oracle mismatch')
            if rep:
                times[name].append((setup,elapsed))
            detail[name]=meta
    for name, pairs in times.items():
        detail[name].update(build_ms=statistics.median(x for x,y in pairs),
                            end_to_end_ms_excluding_common_bank=statistics.median(y for x,y in pairs))
    # Wider direct reference; audit all pairwise pivot-to-rival bounds at
    # both levels, including candidates eliminated before refinement.
    state=summary(A,pilot,args.fine,levels,args.chunk)
    audit={}
    for j,k in enumerate(levels):
        _,excess=probe(bank,state,k,j,exact)
        audit[str(k)]=excess
    if any(x>0 for x in audit.values()):
        raise AssertionError(f'{source}: pair bound exceeded buffered upper: {audit}')
    return dict(pair_max_positive_excess_after_buffer=audit,source=source, device=str(device), dtype=str(A.dtype), torch=torch.__version__, threads=torch.get_num_threads(),
                pilot_rows=len(pilot), evaluation_rows=n, width=d, outputs=o, scales=bank.size(1),
                ranks=levels, repeats=args.repeats, common_bank_bytes=bank.numel()*bank.element_size(),
                common_bank_ms=bank_ms, summary_cap_bytes=cap*A.element_size(), methods=detail)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline-dir',type=Path,default=Path(__file__).parent)
    p.add_argument('--trace',type=Path)
    p.add_argument('--regimes',nargs='+',choices=['rank-four','two-scale','thin-tail','decaying','isotropic'],default=['rank-four','two-scale','thin-tail','decaying','isotropic'])
    p.add_argument('--device',default='cpu',choices=('cpu','cuda'))
    p.add_argument('--dtype',default='float64',choices=('float32','float64'))
    for name,default in dict(pilot=32,coarse=4,fine=8,rows=512,width=256,outputs=64,chunk=256,tile=128,
                             group_size=128,repeats=3,threads=1,seed=918).items():
        p.add_argument('--'+name.replace('_','-'),type=int,default=default)
    args=p.parse_args()
    sys.path.insert(0,str(args.baseline_dir))
    import replay_tc_c1 as base
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision('highest')
    torch.backends.cuda.matmul.allow_tf32=False
    dtype=getattr(torch,args.dtype)
    device=torch.device(args.device)
    if args.trace:
        A,W,_=base.load_trace(args.trace,args.rows+args.pilot,args.outputs)
        cases=[(args.trace.name,A,W)]
    else:
        cases=[]
        for regime in args.regimes:
            spec=argparse.Namespace(rows=args.rows+args.pilot,width=args.width,outputs=args.outputs,rank=args.fine)
            if regime=='two-scale':
                rng=torch.Generator().manual_seed(args.seed)
                W=torch.randn((spec.outputs,spec.width),generator=rng)
                coeff=torch.randn((spec.rows,spec.width),generator=rng)
                coeff[:,4:8]*=.025
                coeff[:,8:]*=.0002
                A=base.dct_rotate(coeff,rng)/math.sqrt(spec.rows)
            else:
                A,W,_=base.synthetic(spec,regime,args.seed)
            cases.append((regime,A,W))
    with torch.inference_mode():
        for name,A,W in cases:
            print(json.dumps(experiment(A.to(device,dtype),W.to(device,dtype),name,args,base),allow_nan=False),flush=True)


if __name__=='__main__':
    main()
