"""Exact finite completions, native block deletions, and an explicit supported-domain boundary."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from types import SimpleNamespace
import json

import numpy as np

from compact import Compact, F, Kernel, PRICES, SLOPE_BITS, Unsupported, chord_code, intercept, positive_root_up
from upstream import DIM, LEAF, T, block_summary, ceil_div, previous as p, wire
from progressive import DESC, Reader, seal
from geometry import aligned, unpack_codes


def bf(a):
    x=np.asarray(a,dtype='<f4').view('<u4')
    assert np.all(x & 65535 == 0)
    return (x >> 16).astype('<u2')


def four():
    # x is an integer in [-2,2], base=4, width=2. The true ticket is 2^(2+x).
    # log(2)<7/10 follows from 1+.7+.7^2/2+.7^3/6>2.
    assert sum(Fraction(7,10)**k/v for k,v in [(0,1),(1,1),(2,2),(3,6)])>2
    out=[]
    for Q in (0,1,4,8,16):
        feasible=[x for x in product(range(-2,3),repeat=4) if sum(k*k for k in x)<=Q]
        for b in ((1,1,1,1),(1,3,2,5)):
            actual=max(sum(v*(1 << (2+k)) for v,k in zip(b,x)) for x in feasible)
            base=4*sum(b); gain=12*sum(b);cap=base+gain
            slopes=sum((v*chord_code(12,2))**2 for v in b)
            chord=min(cap,base+sum(b)+positive_root_up(Q*slopes,1 << (2*SLOPE_BITS))) if Q else base
            dual=chord
            for j in PRICES if Q else ():
                den=Q << j
                v=base+sum(b)+ceil_div(gain*Q,den)+sum(intercept(6*w,12*w,2,gain,den) for w in b)
                dual=min(dual,v)
            assert actual<=dual<=chord<=cap
            out.append({'squared_budget':Q,'multipliers':b,'completions':len(feasible),'true_worst':actual,
                        'quadratic':dual,'chord':chord,'cap':cap})
    assert any(z['quadratic']<z['chord']<z['cap'] for z in out)
    return out


def stationary():
    cases=points=0
    for g in range(7):
        for a in range(g+1):
            for c in (0,1,3):
                for n,d in ((0,1),(1,2),(2,1),(3,8),(17,5)):
                    rate=Fraction(n,d); bend=rate*c*c-(g-a)
                    candidates={Fraction(0),Fraction(1)}
                    if bend and 0<=Fraction(a,2*bend)<=1:
                        candidates.add(Fraction(a,2*bend))
                    f=lambda y:a*y-bend*y*y
                    exact=max(map(f,candidates))
                    upper=intercept(a,g,c,n,d)
                    assert upper==ceil_div(exact.numerator,exact.denominator)
                    for k in range(17):
                        assert f(Fraction(k,16))<=upper
                        points+=1
                    cases+=1
    return {'rational_quadratic_cases':cases,'rational_interior_points':points}


def setup(k,q):
    grid=p.native_grid(k);qg=p.native_grid(q);qi=p.integers(q,qg)
    block,bg=seal(k);assert bg==grid
    reader=Reader(SimpleNamespace(header=aligned(DESC.pack(b'LP01',LEAF,grid)),blocks=[block]),qi,grid,True)
    dots=p.integers(k,grid) @ qi.T; maxima=dots.max(axis=0)
    nums=p.Tickets(grid+qg)
    caps=p.ticket_bounds(nums,reader.upper,maxima)[1]
    true=p.ticket_bounds(nums,dots,maxima)[1]
    summary=wire(16,[block_summary(k,block,16)])
    return reader,qg,dots,maxima,caps,true,summary


def native(kernel):
    i,j=np.indices((128,128))
    cases={'constant':np.full((128,128),3),'zero_spans':np.where(j%7==0,2,((i+5*j)%17)-8),
           'correlated':np.where(i<64,-1,1)*np.where(j%2,-1,1),
           'varied':(((3*i*i+7*j+11*i*j)%31)-15)*(j%5+1)}
    q=bf(np.array([np.where(np.arange(128)%3==0,-1,1),np.zeros(128)])/8)
    report=[]
    for name,k in cases.items():
        reader,qg,dots,maxima,caps,true,summary=setup(bf(k/16),q)
        norms=1+np.arange(LEAF)%7
        seen=np.arange(LEAF)%19==2
        fresh=np.flatnonzero(~seen)
        perm=np.r_[fresh[::2],fresh[1::2][::-1]]
        for arm in ('chord','quadratic'):
            bound=Compact(arm,reader,maxima,qg,summary,caps,seen.copy(),dots,norms,kernel)
            # Independent vectorized projection verifies the little-endian fused kernel.
            w=reader.blocks[0];code=4*unpack_codes(w.high,2,LEAF)+unpack_codes(w.low,2,LEAF)
            _,means,_=summary.decode();bottom,weighted,_=reader.end[0]
            for h in (0,1):
                expected=F*int(bottom[h])+np.sum((256*(2*code.astype(object)+1)+means[0])*weighted[:,h],axis=1)
                for row in fresh:
                    proxy,_=bound.get_row(int(row),h)
                    assert proxy==expected[row]
            mask=~seen.copy(); checks=0
            for ix in range(len(perm)+1):
                for h in (0,1):
                    b=bound.bounds(h)
                    for j,factors in enumerate((np.ones(LEAF,dtype=int),norms)):
                        low=sum(int(u)*int(s) for u,s in zip(true[mask,h],factors[mask]))
                        cap=sum(int(u)*int(s) for u,s in zip(caps[mask,h],factors[mask]))
                        assert low<=b[j]<=cap
                        checks+=1
                if ix<len(perm):
                    row=int(perm[ix]);mask[row]=False
                    for h in (0,1):
                        bound.remove(row,h,int(dots[row,h]))
            report.append({'native_pattern':name,'arm':arm,'head_multiplier_checkpoint_checks':checks})
    return report


def boundary(kernel):
    keys=np.zeros((LEAF,DIM));keys[:,0]=np.resize([-1,-.5,0,.5,1],LEAF);keys[:,1]=2**-27
    query=np.zeros((2,DIM));query[:,0]=[1,-1];query[:,1]=2**-27
    reader,qg,dots,maxima,caps,truth,summary=setup(bf(keys),bf(query))
    assert maxima[0]>2**53 and np.all(caps>=truth)
    try:
        Compact('quadratic',reader,maxima,qg,summary,caps,np.zeros(LEAF,dtype=bool),dots,None,kernel)
    except Unsupported as error:
        assert 'expanded positive gap' in str(error)
        return {'finite_BF16_input':True,'native_exponent':reader.grid+qg,'expanded_exponent':reader.grid+qg-13,
                'max_native_score_gap':int((maxima-dots).max()),'error':str(error),'certificate_issued':False}
    raise AssertionError('expanded-domain failure was not detected')


if __name__=='__main__':
    kernel=Kernel()
    print(json.dumps({'four_rows':four(),'stationary_points':stationary(),'native_deletions':native(kernel),
                      'unsupported_fixture':boundary(kernel),'fixture_source_sha256':p.digest(Path(__file__).read_bytes())},
                     sort_keys=True,indent=2))
