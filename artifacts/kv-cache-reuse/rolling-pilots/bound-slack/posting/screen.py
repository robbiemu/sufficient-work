"""Native coordinate postings lower bounds. All native products are exact integers."""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path.cwd()
sys.path.insert(0, str(REPO / 'artifacts/kv-cache-reuse/rolling-generalization/index'))
import replay_index as ref


def digest(p):
    with open(p, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def integer_bf(field):
    x = field.astype(np.int64)
    e = (x >> 7) & 255
    f = x & 127
    neg = (x >> 15) == 1
    assert e.max() < 255
    base = max(1, int(e[(x & 32767) != 0].min()))
    significand = np.where(e == 0, f, 128 + f)
    val = np.left_shift(significand, np.maximum(0, np.maximum(1, e) - base))
    return np.where(neg, -val, val), base - 127 - 7


def thresholds(piv, taus, scale):
    # Returns a directed upper integer comparison threshold; a strict native
    # numerator above it certifies a strict mixed score at the reference cut.
    with localcontext() as ctx:
        ctx.prec = 86
        lbase = Decimal(128).sqrt() / (Decimal(2) ** scale)
        return np.array([int(Decimal(int(p)) + Decimal.from_float(float(t)).ln() * lbase) + 2
                         for p, t in zip(piv, taus)], dtype=np.int64)


def post_bounds(sorted_k, q, T):
    m, d = sorted_k.shape
    signed = np.where(q[None, :] >= 0, sorted_k[::-1], sorted_k) * q
    assert np.all(signed[:-1] >= signed[1:])
    # If <= r raw rows were bought, each coordinate has >= its (r+1)th
    # extreme remaining. All native products and their sums are exact.
    box = signed.sum(axis=1)
    assert np.all(box[:-1] >= box[1:])
    good = np.flatnonzero(box <= T)
    raw = int(good[0]) if len(good) else m
    # For d_j in [0,m), sum_j x_j(d_j) <= T implies
    # (min sum d_j) >= (sum min (t*d_j + x_j(d_j)) - T)/t, for integer t>0.
    # Powers of two are chosen independently of the observed scores.
    # Prefix entries are additional conditional constraints when the region
    # is declared completely known: that case can instead be a direct fetch.
    poss = 0
    rank = np.arange(m, dtype=np.int64)[:, None]
    for e in range(8, 49, 2):
        t = 1 << e
        # No exponent may overflow the exact int64 minimization.
        if t * (m - 1) + int(np.abs(signed).max()) > np.iinfo(np.int64).max:
            continue
        dual = sum(map(int, (t * rank + signed).min(axis=0))) - int(T)
        poss = max(poss, -((-dual) // t))
    return raw, poss


def pairs(k, q, scores, piv, cut, tape, taus, scale):
    """Disjoint pairs. Confirm fixed pivots for every admitted alternative."""
    m, d = k.shape
    pair_a, pair_b = k[::2], k[1::2]
    n = len(pair_a)
    original = scores.reshape(len(q), n, 2)
    knownPivot = np.any(original == piv[:, None, None], axis=(0, 2))
    assert len(tape) == m
    # Conservative upper/lower integer cut for each log(mark*tau) via
    # a loose uniform error margin, audited once per tested pair in the
    # independent exact-decimal branch. Float64 only chooses witnesses.
    unit = (2.0**(-scale)) * (128.0**0.5)
    cuts_f = piv[:, None] + np.log(taus[:, None] * tape[None, :]) * unit
    er = 2048.0
    true_base = scores >= cuts_f
    assert np.all(np.abs(scores-cuts_f) > er)
    actual_hits = true_base.reshape(len(q),n,2)
    unchanged = ~knownPivot
    eligible = unchanged & ~actual_hits.any(axis=(0,2))
    pivfails = np.zeros((len(q),n), dtype=bool)
    statfails = np.zeros_like(pivfails)
    unsafe = np.zeros_like(pivfails)
    mixed = np.zeros_like(pivfails)
    witness_choice = np.full(n,-1, dtype=np.int16)
    witness_target = np.full(n,-1, dtype=np.int16)
    witness_step = np.full(n,-1, dtype=np.int16)
    witness_mins = np.full(n,np.inf)
    max_block = 1024
    for lo in range(0,n,max_block):
        hi=min(n,lo+max_block)
        rows=np.arange(lo,hi)
        a,b=pair_a[lo:hi],pair_b[lo:hi]
        gain=(b-a)[None]*q[:,None]
        posgain=np.clip(gain,0,None)
        peak=original[:,lo:hi,0]+posgain.sum(2)
        pivfails[:,lo:hi]=peak>piv[:,None]
        statfails[:,lo:hi]=peak>cut[:,None]
        pair_cuts = cuts_f[:,2*lo:2*hi].reshape(len(q),len(rows),2)
        unsafe[:,lo:hi] = peak > pair_cuts.min(2)+er
        # Each row in a pair can be target a or b; transfer a prefix of
        # helpful coordinates for that row/head. All coordinate marginals,
        # all outside scores, and all head maxima stay identical.
        for side,sgn in ((0,1),(1,-1)):
            for target_h in range(len(q)):
                helpful = sgn*gain[target_h]>0
                order=np.argsort(-sgn*gain[target_h],axis=1,kind="stable")
                masked=gain*helpful[None]
                seq=np.take_along_axis(masked,order[None],axis=2).cumsum(axis=2)
                alt_a=original[:,lo:hi,0,None]+seq
                alt_b=original[:,lo:hi,1,None]-seq
                preserve=(alt_a<=piv[:,None,None]).all(0)&(alt_b<=piv[:,None,None]).all(0)
                hold = alt_a if side==0 else alt_b
                dy=hold[target_h]-pair_cuts[target_h,:,side,None]
                ok=preserve & (dy>er) & eligible[rows,None]
                mixed[target_h,rows] |= ok.any(1)
                new=(witness_target[rows]<0)&ok.any(1)
                if np.any(new):
                    r=rows[new]; st=ok[new].argmax(1)
                    witness_target[r]=target_h; witness_step[r]=st+1; witness_choice[r]=side
                    witness_mins[r]=dy[new,st]
    valid=witness_target>=0
    ex=np.flatnonzero(valid)[:5]
    samples=[]
    with localcontext() as ctx:
        ctx.prec=86
        unitD=Decimal(128).sqrt() / (Decimal(2) ** scale)
        # Validate every witness, both endpoints *all* heads, direct integer
        # dot products of its counterfactual native BF16 permutation.
        below=Decimal('Infinity'); above=Decimal('Infinity')
        winner_sets = [(np.flatnonzero(scores[h]==piv[h])).tolist() for h in range(len(q))]
        for row in np.flatnonzero(valid):
            h=int(witness_target[row]); side=int(witness_choice[row]); step=int(witness_step[row])
            a,b=pair_a[row].copy(),pair_b[row].copy()
            g=q[h]*(b-a)*(1 if side==0 else -1)
            order=np.argsort(-g,kind='stable')[:step]
            take=order[g[order]>0]
            a[take],b[take]=b[take],a[take].copy()
            alt=np.stack((q@a,q@b),axis=-1)
            assert np.all(alt<=piv[:,None]) and not knownPivot[row]
            for j in range(len(q)):
                assert not (2*row in winner_sets[j] or 2*row+1 in winner_sets[j])
                logtau=Decimal.from_float(float(taus[j])).ln()
                for s in (0,1):
                    logu=Decimal.from_float(float(tape[2*row+s])).ln()
                    cutD=Decimal(int(piv[j]))+unitD*(logu+logtau)
                    base=cutD-Decimal(int(original[j,row,s]))
                    assert base>1
                    below=min(below,base)
                    if (h,side)==(j,s):
                        diff=Decimal(int(alt[j,s]))-cutD
                        assert diff>1
                        above=min(above,diff)
            if row in ex:
                samples.append(dict(pair=int(row),rows=[int(2*row),int(2*row+1)],target_head=h,
                                    target_side=side,ncoords=int(len(take)),
                                    coords=sorted(map(int,take)),raw_original=original[:,row,:].tolist(),
                                    raw_alternative=alt.tolist()))
        return dict(pivot_equal_witness_pair_count=pivfails.any(0).sum().item(),
                    terminal_U1_box_pair_count=statfails.any(0).sum().item(),
                    terminal_actual_box_pair_count=unsafe.any(0).sum().item(),
                    nonhit_nonpivot_pairs=int(eligible.sum()),pivot_fixture_perhead=pivfails.sum(1).tolist(),
                    original_two_nohits_preserved_pivot_but_added_hit_pairs=int(valid.sum()),
                    perhead_alt=mixed.sum(1).tolist(),
                    witness_min_gap_original_in_integer_units=str(below),
                    witness_min_gap_alternative_in_integer_units=str(above),
                    witness_mask_hash=hashlib.sha256(np.packbits(valid,bitorder='little').tobytes()).hexdigest(),
                    examples=samples)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('capture',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--phase',choices=('posts','pairs','all'),default='all')
    args=p.parse_args()
    hfile=REPO/'artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz'
    with gzip.open(hfile) as f:
        refs=json.load(f)['rows']
    split=json.loads((REPO/'artifacts/kv-cache-reuse/rolling-pilots/split-prefix/actual_22.json').read_bytes())
    with np.load(args.capture,allow_pickle=False) as cap:
        k,ks=integer_bf(cap['k'][:,0])
        qs,qscl=integer_bf(cap['q'][[0,-1],:4])
        pos=cap['query_positions'][[0,-1]]
    rows=[]; scale=ks+qscl
    assert digest(args.capture)==refs[0]['input_sha256']==refs[1]['input_sha256']
    assert tuple(map(int,pos))==tuple(x['position'] for x in refs)
    assert int(np.abs(k).max())*int(np.abs(qs).max())*128*4<2**63
    for query,q,r,s in zip(range(2),qs,refs,[split[0],split[-1]]):
        assert r['offset']==s['offset']
        m,n=r['m'],r['n']; lev=np.array(s['stops']); taus=ref.GRID[lev]
        scores=q@k[:n].T; piv=scores.max(axis=1)
        cut=thresholds(piv,taus,scale)
        assert np.array_equal(scores.argmax(axis=1), s['funded_pivot_winners'])
        ident=tuple(r[f] for f in ('model','workload','nominal','layer','group','position'))
        tape=ref.ClockForest(ref.dyadic_roots(m),ref.seed_for(ident,0)).complete(m)
        assert hashlib.sha256(tape.astype('<f8').tobytes()).hexdigest()==r['replicas'][0]['shared_mark_sha256']
        rec=dict(offset=r['offset'],pool=m,tail=n-m,levels=lev.tolist(),tau=taus.tolist(),
                 pivot_integer=piv.tolist(),cut_integer_upper=cut.tolist(),score_scale=scale,
                 signed=s['signed_K_B'],split=s['paid_K_B'])
        if args.phase in ('posts','all'):
            dat=[]
            for lo,b in ref.dyadic_roots(m):
                sort=np.sort(k[lo:lo+b],axis=0)
                ds={}
                for name,t in [('pivot',piv),('terminal',cut)]:
                    plan=[post_bounds(sort,qj,T) for qj,T in zip(q,t)]
                    lb=max(min(b*256,x[0]*256+x[1]*4) for x in plan)
                    ds[name]=dict(each_head=plan,raw_floor=max(x[0] for x in plan),
                                  key_and_post_floor=lb,full=b*256)
                dat.append(dict(start=lo,width=b,kinds=ds))
            rec['runs']=dat
            for mode in ('pivot','terminal'):
                rec[mode+'_raw_floor']=sum(x['kinds'][mode]['raw_floor'] for x in dat)
                rec[mode+'_B_floor']=sum(x['kinds'][mode]['key_and_post_floor'] for x in dat)+(n-m)*256
            print('post',query,rec['pivot_raw_floor'],rec['pivot_B_floor'],rec['terminal_raw_floor'],rec['terminal_B_floor'],flush=True)
        if args.phase in ('pairs','all'):
            rec['pairs']=pairs(k[:m],q,scores[:,:m],piv,cut,tape,taus,scale)
            print('pairs',query,{j:y for j,y in rec['pairs'].items() if j!='examples'},flush=True)
        rows.append(rec)
        args.out.write_text(json.dumps(dict(archive=digest(args.capture),rows=rows),indent=2)+'\n')


if __name__ == '__main__':
    main()
