#!/usr/bin/env python3
"""Exact block algebra across H signs, nonzero thresholds, ties, radii, and reversed associations."""
import itertools
import json
from fractions import Fraction as F
from functools import lru_cache


@lru_cache(maxsize=None)
def jensen_floor(mean):
    # Round 2**mean downward to a fine dyadic grid using only integer comparisons.
    denominator = 65536
    low = 0
    high = denominator * 16 + 1
    target = F(2)**mean.numerator * denominator**mean.denominator
    assert high**mean.denominator > target
    while high-low > 1:
        mid = (high+low)//2
        if mid**mean.denominator <= target:
            low = mid
        else:
            high = mid
    return F(low,denominator)


def interval_product(scale,lo,hi):
    return min(scale*lo,scale*hi),max(scale*lo,scale*hi)


def main():
    counts = {name:0 for name in ('geometry','totals','mixed')}
    cases = ties = 0
    for l,j in itertools.product(range(-2,3,2),repeat=2):
        exp = [F(1),F(1,2),F(2)**l,F(2)**j]
        z = sum(exp)
        m = F(l+j,2)
        for vl,vj,pad in itertools.product([1,2,3],[1,2,3],range(2)):
            ve = [1,2,vl,vj]
            u = [F(a,sum(ve))-int(i==0) for i,a in enumerate(ve)]
            a = sum(u[2:])
            mw = (u[2]*l+u[3]*j)/a
            r = abs(l-m)+pad
            mlo = 2*F(2)**int(m)
            upper_exp,lower_exp = F(2)**int(m+r),F(2)**int(m-r)
            mhi = upper_exp+lower_exp
            lam = F(1,2) if r==0 else (1+(mw-m)/r)/2
            uu = a*((1-lam)*lower_exp+lam*upper_exp)
            ul = a*jensen_floor(mw)
            us = sum(e*c for e,c in zip(exp[2:],u[2:]))
            assert mlo<=sum(exp[2:])<=mhi and ul<=us<=uu
            for h,y in itertools.product([-2,0,1],range(4)):
                score = h*(sum(e*c for e,c in zip(exp,u))/z-u[y])
                for tau in [F(-1,4),F(0),F(1,4),score]:
                    cases+=1
                    ties+=score==tau
                    shift = h*u[y]+tau
                    wlo,whi=sorted([h*c-shift for c in u[2:]])
                    observed=sum(e*(h*c-shift) for e,c in zip(exp[:2],u[:2]))
                    gl = observed+min(wlo*mlo,wlo*mhi)
                    gu = observed+max(whi*mlo,whi*mhi)
                    ml,mu = interval_product(-shift,mlo,mhi)
                    target=z*(score-tau)
                    def assess(mode,lo,hi):
                        assert lo<=target<=hi
                        if lo>0 or hi<=0:
                            assert (lo>0)==(score>tau)
                            counts[mode]+=1
                    assess('geometry',gl,gu)
                    for mode,lo,hi in [('totals',a*lower_exp,a*upper_exp),('mixed',ul,uu)]:
                        sl,su=interval_product(h,lo,hi)
                        assess(mode,max(gl,observed+sl+ml),min(gu,observed+su+mu))
    print(json.dumps(dict(event="exact_block_audit",cases=cases,ties=ties,certified=counts,
                          endpoint_or_decision_disagreements=0,root_lower_grid_denominator=65536)))


if __name__=='__main__':
    main()
