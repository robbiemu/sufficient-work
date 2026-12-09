"""Original BF16/indexed native-word audit, with a separately implemented clock and MPFR weights.

The copied prior_verify and dense_support are from the existing independent finite-dither
review. They do not import the issuer or use its interval implementation.
"""
import argparse
from decimal import Context, Decimal, ROUND_CEILING
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np
import prior_verify as vr
import dense_support as ds


def sha(b):
    return hashlib.sha256(b).hexdigest()


def load(p):
    return json.loads(p.read_bytes())


def align(n):
    return -(-n//128)*128


def ratio_upper(r):
    y = math.sqrt(float(r))
    while F(y)**2 < r:
        y = math.nextafter(y, math.inf)
    return y


def check_issuer(paid, phase, keys, values, query, row, split, files):
    n, m = row['n'],row['m']
    assert (paid['visible'],paid['pool']) == (n,m)
    assert (paid['baseline_K'],paid['baseline_V']) == (split['split']['query_K_B'],split['common']['V_B'])
    rank = np.fromfile(files/'rank.bin', dtype='<u2').astype(int)
    assert len(rank)==len(np.unique(rank))==7768 and (rank < 65024).all()
    mask = np.zeros(m,dtype=bool)
    mask[rank] = True
    mask[65024:] = True
    hidden = ~mask
    side = sum(align((files/f'header{h}.bin').stat().st_size) for h in range(4)) + sum(
        align((files/f'coeff{h}.bin').stat().st_size) for h in range(4)) + align(rank.nbytes//4) + 128*(1+(m-65024)//128)
    assert paid['untouched_complement']==hidden.sum()==57256
    assert paid['query_K'] == side+256*(int(mask.sum())+n-m) and paid['norm_B']==128
    q,k,v = ds.bf(query),ds.bf(keys[:n]),ds.bf(values[:n])
    qs,ks = ds.min_bf_scale(query),ds.min_bf_scale(keys[:n])
    qi,ki=(q*qs).astype(np.int64),(k*ks).astype(np.int64)
    assert np.array_equal(qi/qs,q) and np.array_equal(ki/ks,k)
    vr.fits_inner(qi,ki)
    dots=qi@ki.T
    rawp=np.max(dots,axis=1)
    assert np.array_equal(np.argmax(dots,axis=1),paid['pivot'])
    dl = dots - rawp[:,None]
    shift = 1-(ks*qs).bit_length()
    wl,wu = vr.exp_interval(dl,shift)
    scores = np.ldexp(dots.astype(float),shift)/math.sqrt(128)
    weights = np.exp(scores - scores.max(1,keepdims=True))
    marks = ds.mark_tape(row)
    dlo = np.nextafter(marks, -math.inf)
    dhi = np.nextafter(marks, math.inf)
    words, reports, bounds = [], [], []
    used = np.zeros(m,dtype=bool)
    decimal = Context(prec=100,rounding=ROUND_CEILING)
    lprob = F(decimal.next_plus(decimal.ln(decimal.divide(Decimal(161*400),Decimal(3)))))
    for h,j in enumerate(paid['stops']):
        r,sh=paid['checks'][h],paid['independent_dense_shadow']
        cap = F(paid['per_head'][h]['cap'])
        assert cap < 1
        tl,tu=vr.real_threshold(j)
        hit = wl[h,:m]>=np.nextafter(tu*dhi,math.inf)
        assert np.array_equal(hit, wu[h,:m]>=np.nextafter(tl*dlo,-math.inf))
        hot=wl[h,:m]>=tu
        assert np.array_equal(hot,wu[h,:m]>=tl) and np.all(~hot|hit)
        missed = hidden & hit
        miss_heavy = hidden & hot
        cnt = int(missed.sum())
        ht = vr.xsum(wu[h,:m][miss_heavy])+F(tu)*int((missed & ~hot).sum())
        assert cnt==r['observed_missed_count']<=r['count_upper']
        assert miss_heavy.sum()==r['observed_heavy_missed']
        assert ht<=F(r['observed_HT_upper'])<=F(r['HT_upper'])
        assert r['no_missed_heavy_certified'] is False
        hiddentotal = vr.xsum(wu[h,:m][hidden])
        retained = vr.xsum(wl[h,m:])+vr.xsum(wl[h,:m][mask])
        assert hiddentotal<=F(sh['actual_ordinary_upper'][h])<=cap
        assert cap/(cap+retained)<=F(paid['original_ordinary_fraction_upper'][h])<F(1,40)
        assert max(wu[h,:m][hidden])<=sh['largest_unseen_weight_upper'][h]<1
        assert np.array_equal(wl[h,:m][hidden]>=2**-18,wu[h,:m][hidden]>=2**-18)
        assert (wl[h,:m][hidden]>=2**-18).sum()==sh['missed_above_2pow18'][h]
        retrieved = vr.xsum(wl[h,:m][hot&mask])+F(tl)*int((hit&~hot&mask).sum())
        expected = min((cap/F(tl)*(F(decimal.next_plus(decimal.exp(t)))-1)+lprob)/F(t)
                       for t in (Decimal(2)**k for k in range(-4,5)))
        htcap=F(tu)*expected
        assert r['count_upper']>=math.floor(expected) and F(r['HT_upper'])>=htcap
        assert F(r['missed_pool_fraction_upper'])>=htcap/(retrieved+htcap)
        assert ht/(retrieved+ht)<=F(r['missed_pool_fraction_upper'])
        ph=mask&hot;pl=mask&hit&~hot;used |= ph|pl
        tau=2**(-j/4)
        den = weights[h,m:].sum()+weights[h,:m][ph].sum()+tau*int(pl.sum())
        num = weights[h,m:]@v[m:]+weights[h,:m][ph]@v[:m][ph]+tau*v[:m][pl].sum(0)
        word=(num/den).astype('<f4')
        assert sha(word.tobytes())==r['word_sha256']
        words.append(word)
        reports.append(dict(head=h,stop=j,miss_count=cnt,missed_heavy_ids=np.flatnonzero(miss_heavy).tolist(),
                            miss_HT_upper=math.nextafter(float(ht),math.inf) if ht else 0.,
                            ordinary_pivot_mass_upper=math.nextafter(float(hiddentotal),math.inf),
                            ordinary_fraction_upper=float(hiddentotal/(retained+hiddentotal)),
                            claimed_ordinary_fraction_upper=paid['original_ordinary_fraction_upper'][h],
                            count_upper=r['count_upper'],HT_upper=r['HT_upper'],word_sha256=r['word_sha256']))
    words=np.asarray(words)
    assert sha(words.tobytes())==paid['output_sha256']
    assert paid['query_V']==256*(int(used.sum())+n-m)
    assert paid['margin_joint']==paid['baseline_K']+paid['baseline_V']-paid['query_K']-paid['query_V']
    for h,sq in enumerate(vr.directed_rms(words,values[:n],wl,wu)):
        assert sq<=F(paid['checks'][h]['original_word_RMS_upper'])**2 and sq<F(1,400)
        reports[h]['independent_RMS_upper']=ratio_upper(sq)
    dense=((weights@v)/weights.sum(1)[:,None]).astype('<f4')
    return (dict(phase=phase,position=row['position'],pivot=paid['pivot'],paid_value_rows=int(used.sum())+n-m,
                 QK=paid['query_K'],QV=paid['query_V'],norm=paid['norm_B'],joint_saving=paid['margin_joint'],
                 marks_sha256=sha(marks.astype('<f8').tobytes()),output_sha256=sha(words.tobytes()),
                 full_FP32_words_le_hex=words.tobytes().hex(),heads=reports),
            dense, (wl,wu),side)


def main():
    a=argparse.ArgumentParser()
    for name in ('repo','raw','dir','out'):a.add_argument(name,type=Path)
    args=a.parse_args()
    files=args.repo/'artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz'
    ladder=args.repo/'artifacts/kv-cache-reuse/rolling-pilots/bound-slack/ladder/ladder-pg19-v2.json'
    rows=json.loads(gzip.decompress(files.read_bytes()))['rows']
    case=next(c for c in load(ladder)['cases'] if c['nominal']==65536)
    path=args.raw/'pg19-65536/layer_17.npz'
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==case['archive_sha256']
    with np.load(path) as z:
        keys,values,queries=z['k'][:,0],z['v'][:,0],z['q'][:, :4]
        pos=z['query_positions']
    result=[]
    for phase,name in enumerate(('cold','seal')):
        pd=load(args.dir/(name+'.json'))
        row=next(r for r in rows if r['offset']==pd['offset'])
        assert int(pos[row['offset']])==row['position']
        split=next(r for r in case['rows'] if r['offset']==row['offset'])
        rec,dense,bound,side=check_issuer(pd,phase,keys,values,queries[row['offset']],row,split,args.dir/f'physical-7000-{phase}')
        if phase==0:
            fall=load(args.dir/'fallback.json')
            comp=fall['complete']
            assert not fall['issued'] and fall['failed']=='grid'
            assert comp['output_FP32_sha256']==sha(dense.tobytes())
            assert comp['K_B']==row['n']*256+side==fall['query_K']
            assert comp['V_B']==row['n']*256==fall['query_V']
            for kind in 'KV':
                assert comp['earlier_raw_'+kind+'_B']+comp['remaining_raw_'+kind+'_B']==row['n']*256
            dense_bounds=[ratio_upper(sq) for sq in vr.directed_rms(dense,values[:row['n']],*bound)]
            assert np.all(np.array(dense_bounds)<=comp['directed_RMS_bounds'])
            rec['fallback']=dict(K=comp['K_B'],V=comp['V_B'],sunk_index=side,
                                 word_sha256=comp['output_FP32_sha256'],dense_RMS_upper=dense_bounds)
        result.append(rec)
        print(name,rec['output_sha256'],[r['independent_RMS_upper'] for r in rec['heads']],flush=True)
    args.out.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    main()
