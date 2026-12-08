from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from positive import aligned, base, ceiling, live, native_cold, root, root_C, upper_proportions
from screen import external


def material(keys, a, c, M):
    centered=keys-c
    coordinates=centered @ M
    z=np.rint(coordinates * (root.KEYPH/(2*np.pi))).astype('i4')
    limit=np.abs(centered).max()
    assert limit<1000 and np.abs(coordinates).max()<100 and np.abs(M).max()<100
    assert np.abs(a).max()<20 and np.abs(c).max()<100
    z_float=(2*np.pi/root.KEYPH)*z
    log_r=keys@a + (z_float*z_float).sum(axis=1)/2
    assert np.abs(keys).max()<1000 and np.abs(log_r).max()<100 and len(keys)<=65536
    power=int(math.ceil(float(log_r.max()/math.log(2))))-42
    assert 2.**-42*128*(np.abs(centered).max()+1)*(np.abs(M).max()+1)+1e-10<5e-7
    assert 2.**-42*128*((np.abs(keys).max()+1)*(np.abs(a).max()+1)+(np.abs(z_float).max()+1)**2)+1e-10<1e-6
    units=np.ceil(np.ldexp(root.iv.exp_bounds(log_r,root.iv.up(log_r+1e-6))[1],-power)).astype('u8')
    assert units.max()<=2**43 and units.min()>=1
    total=int(units.sum(dtype='u8'))
    return units,total,power,float(np.ceil(limit+1e-10))


def locate_draws(units,n,seed):
    rng=np.random.Generator(np.random.PCG64(seed))
    cdf=units.cumsum(dtype='u8')
    return np.unique(np.searchsorted(cdf, rng.integers(int(cdf[-1]), size=n,dtype='u8'),side='right'),return_counts=True)


def minimum_draws(R, allowance):
    return 1 if R <= allowance else math.ceil(-math.log(400)/math.log1p(-allowance/R))


def weights(d,query,pivot,words):
    dots=np.concatenate([part for _,part in d.iv.iter_bf16_dots(query[None,:], d.pr.prior.decode(words))],axis=1)
    return d.iv.exp_bounds(*d.iv.shifted_dot_bounds(dots, np.array([pivot]),128))[1][0]


def ledger(sample_count, shape=(512+65536+8,512+32)):
    header=sum(ceiling(value) for value in shape)
    masses=sum(ceiling(sample_count*width) for width in (2,4,8))
    compact=ceiling(sample_count*128)+ceiling(sample_count*2)+ceiling(sample_count*4)+512
    return dict(unique=sample_count, header_B=header, raw_sample_B=masses+256*sample_count,
                projected_8bit_sample_B=compact)


def run():
    import serve_root as four
    d=four.d
    d.setup(root.ROOT)
    off,h,phase=127,0,0
    kw,_,q,pos=live()
    n=int(pos[off])+1
    m=(n-64)//128*128
    assert m==65152 and n-1==65215
    use=np.flatnonzero(pos<m)[-64:]
    assert len(use)==64 and pos[use[-1]]==m-1 and pos[use[0]]==65088
    f,_=external()
    native=root.rot(q[use,h],(n-1-pos[use])[:,None],f).mean(0)/np.sqrt(128)
    out={}
    for cal in ('all','ruler'):
        keys, rank, om, old, mats, cs = native_cold(cal,phase)
        pivot=d.raw_subset(q[off],kw[:n],np.r_[rank,np.arange(65024,m)],m,n)
        c=cs[h].astype('f4').astype(float)
        grant=json.loads((aligned/f'grant-{cal}.json').read_text())
        aspec=grant['rows'][phase]['profiles'][1]['variants']
        A=next(v['checks'] for v in reversed(aspec) if v['issued'])[h]['ordinary_allowance_lower']
        # The grants are observer-only. Neither their allowance nor the live query chooses a proposal or horizon.
        p={}
        for name,anch,scale,seed in [('previous',old[h],1.0,172910),('causal',native,1.,172911),('narrow-causal',native,.5,172912)]:
            a=anch.astype('f4').astype(float)
            M=(mats[h]*scale).astype('f4').astype(float)
            units,S,power,lim=material(keys[om],a,c,M)
            C=root_C(q[off,h],pivot['pivot_low'][h],a,c,M,lim,S,power)
            if name=='previous':
                assert C==json.loads((aligned/f'65536-{cal}'/'paid-127.json').read_text())['per_head'][h]['C']
            fixed_draws=2048
            ids,counts=locate_draws(units,fixed_draws,seed)
            upper=weights(d,q[off,h],pivot['exact_dots'][h],kw[om[ids]])
            cap=upper_proportions(C,C,counts,upper,S,units[ids],400)
            # Final observer pass. Its all-row maximum cannot be used by the serving reader.
            observer=weights(d,q[off,h],pivot['exact_dots'][h],kw[om])
            oracle_R=float(d.iv.up(d.iv.up(d.iv.up(float(S))*observer)/d.iv.down(units.astype(float))).max())
            oracle_cap=upper_proportions(C,oracle_R,counts,upper,S,units[ids],400)
            N=minimum_draws(C,A)
            projection={}
            if N<=50000:
                reach,_=locate_draws(units,N,seed)
                projection=ledger(len(reach))
            p[name]=dict(C=C, allowance=A, fixed_draws=fixed_draws, paid_cap=cap,
                        fixed_payload_projection=ledger(len(ids)), oracle_R=oracle_R, oracle_cap=oracle_cap,
                        necessary_draws_before_nonzero_observations=N, necessary_payload_projection=projection,
                        seed=seed)
        out[cal]=p
        print(cal,json.dumps(p),flush=True)
    Path(__file__).with_name('witness.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    run()
