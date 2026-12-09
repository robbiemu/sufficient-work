"""Retrospective physical block-demand screen at the original attained grid."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'hull'))
import paired_hull as h


def submax(x, w):
    return x.reshape(len(x), -1, w).max(-1)


def support_screen(k, q, book, parent, size):
    center = k.reshape(-1, parent, h.D).mean(1).astype('f2').astype(float)
    if parent < len(k) and len(k) % parent:
        raise ValueError('split the trailing frontier region separately')
    delta = (k.reshape(-1, parent, h.D)-center[:,None]).reshape(-1, h.D)
    center_score = h.iv.scores(q, center)[1]
    policy = np.frombuffer(book, dtype=h.POLY, count=1)[0]
    clk = h.coeffs(q, book)
    rows = []
    interp = {n: [] for n in (1, 2, 4, 8)}
    slopes = [float('inf'), 0.0]
    for i in range(h.HEADS):
        li, u, e = clk[i]
        lam = math.ldexp(li, -h.QCOEF_SHIFT)
        # Floating diagnostic only. The production proof uses lattice arithmetic.
        s = np.ldexp(delta @ policy['a'][i].astype(float), -h.BASIS_SHIFT)
        s = np.ceil(np.ldexp(s, h.STAT_SHIFT)) * 2.**-h.STAT_SHIFT
        r = np.linalg.norm(np.ldexp(delta @ policy['M'][i].astype(float), -h.BASIS_SHIFT), axis=1)
        r = np.ceil(np.ldexp(r, h.STAT_SHIFT)) * 2.**-h.STAT_SHIFT
        rho = u / lam if lam else math.inf
        slopes[0] = min(slopes[0], rho)
        slopes[1] = max(slopes[1], rho)
        c = np.repeat(center_score[i], parent//size)
        remainder = np.repeat(e*np.abs(delta).reshape(-1,parent,h.D).max((1,2)), parent//size)
        add = lambda v: c + (v + remainder)/math.sqrt(h.D)
        rows.append(add((lam*s + u*r).reshape(-1,size).max(-1)))
        # Fixed dyadic slopes. For one slot, publish a support at slope 2
        # and use the parent's maximum r if the query lies above it.
        rc = r.reshape(-1, parent).max(1).repeat(parent//size)
        grids = {1: (2,), 2: (1, 4), 4: (.5, 1, 2, 4), 8: (.25, .5, .75, 1, 1.5, 2, 3, 4)}
        for n, g in grids.items():
            above = min((x for x in g if x >= rho), default=None)
            below = max((x for x in g if x <= rho), default=None)
            def evaluate(x):
                return np.ceil(np.ldexp((s+x*r).reshape(-1, size).max(-1), h.STAT_SHIFT)) * 2.**-h.STAT_SHIFT
            if above is None:
                v = lam*evaluate(below) + (u-lam*below)*rc
            elif below is None or below == above:
                v = lam*evaluate(above)
            else:
                w = (rho-below)/(above-below)
                v = lam*((1-w)*evaluate(below)+w*evaluate(above))
            interp[n].append(add(v))
    return np.stack(rows), {n: np.stack(v) for n,v in interp.items()}, slopes


def demand(upper, pivot, limit, fine, mark, m, n):
    cap = np.repeat(upper, 16, axis=1)
    block = (upper >= pivot[:,None] + np.log(limit[:,None]*mark.reshape(-1,16).min(1))).any(0)
    block |= (upper >= pivot[:,None]).any(0)
    paid = np.minimum(fine, cap)
    ids = (paid >= pivot[:,None]+np.log(limit[:,None]*mark)).any(0)
    ids |= (paid >= pivot[:,None]).any(0)
    assert np.all(np.repeat(block, 16) | ~ids)
    touched = block.reshape(-1,8).any(1).nonzero()[0]
    rails = len(set(x for j in touched for x in range(j*514//128, ((j+1)*514-1)//128+1)))*128
    return dict(open_blocks=int(block.sum()), fine_B=int(block.sum())*512,
                old_rail_B=rails, possible_reveals=int(ids.sum()), raw_B=(int(ids.sum())+n-m)*256)


def run(repo,raw,cfg,out,prepared):
    packet=h.configure(repo,cfg)
    assert np.__version__=='2.5.5'
    src=prepared
    load=lambda key: np.load(src/(key+'.npy'), allow_pickle=False)
    books=h.learn(raw,(65088,65471),h.ph.CAL)
    k=load('k'); q=load('q'); pos=load('pos')
    receipt=[]
    for idx,off in enumerate((0,383)):
        book=books[idx]
        live=q[idx]@k[:pos[idx]+1].T/math.sqrt(h.D)
        pivot=live.max(1); mark=load('marks'+str(off)); limit=load('tau'+str(off)); fine=load('fine'+str(off))
        m,n=len(mark),int(pos[idx])+1
        for parent in (128,256,512):
            cut=m//parent*parent
            def parts(a):
                if cut==m:
                    return [a]
                return [a[:cut],a[cut:]]
            for size in (128,64,32,16):
                blocks, rules, slopes = support_screen(k[:cut],q[idx],book,parent,size)
                if cut!=m:
                    short, short_rules, _ = support_screen(k[cut:m],q[idx],book,128,size)
                    blocks=np.concatenate((blocks,short),1)
                    rules={s:np.concatenate((b,short_rules[s]),1) for s,b in rules.items()}
                exact=submax(live[:,:m],size)
                for name,u in [('exact', exact), ('paired',blocks), *((str(s),b) for s,b in rules.items())]:
                    assert (u>=exact-1e-7).all(),(off,parent,size,name,(u-exact).min())
                    u16=np.repeat(u, size//16, axis=1)
                    x=demand(u16,pivot,limit,fine,mark,m,n)
                    x.update(offset=off,parent=parent,size=size,rule=name,median_slack=float(np.median(u-exact)),
                             p95_slack=float(np.quantile(u-exact,.95)),slope_range=slopes)
                    if name.isdigit():
                        # Fully allocated support lines, charged once whether a section was needed or omitted.
                        x['all_extra_support_B']=h.ph.align((m//size)*8*int(name))
                        x['physical_Model_K_B']=sum(x[s] for s in ('fine_B','old_rail_B','raw_B','all_extra_support_B'))+132096+33408+128+((m+parent-1)//parent)*384
                    receipt.append(x)
                print(off,parent,size,[(x['rule'],x['open_blocks'],x.get('physical_Model_K_B')) for x in receipt[-6:]],flush=True)
                out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for name in ('repo','raw','cfg','out','prepared'):
        ap.add_argument(name,type=Path)
    run(**vars(ap.parse_args()))
