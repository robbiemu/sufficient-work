"""Exact truncated-geometric partitions and shared conditional marks near real boundaries."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np


class RationalStream:
    def __init__(self, value):
        self.value=value
        self.bits=0

    def getrandbits(self,n):
        self.bits+=n
        return (self.value.numerator*(1<<self.bits)//self.value.denominator)&((1<<n)-1)


def run(growth, out):
    sys.path.insert(0,str(growth))
    import exact_growth as g
    test_power=0
    for logt in range(1,9):
        one_minus=F((1<<logt)-1,1<<logt)
        for n in range(94):
            exact=one_minus**n
            for b in (logt,18,64,128):
                lo,hi=g.survival(n,logt,b)
                assert F(lo,1<<b)<=exact<=F(hi,1<<b)
                assert hi-lo<=max(0,2*n-2)
                test_power+=1
    # At r=4 and t=1/8 each branch boundary is a multiple of 1/4096.
    total=1<<12
    counts=[0]*5
    for k in range(total):
        gap,bits=g.next_gap(4,3,RationalStream(F(2*k+1,2*total)))
        counts[gap]+=1
    exactlaw=[F(7**j,8**(j+1)) for j in range(4)]+[F(7**4,8**4)]
    assert [F(c,total) for c in counts]==exactlaw
    forced=[]
    for n,logt,index in ((12,4,6),(32,7,31),(119,2,78),(97,1,95)):
        distance=F(1,2**512)
        limit=F((1<<logt)-1,1<<logt)**index
        for u,expected in ((limit-distance,index),(limit+distance,index-1)):
            gap,bits=g.next_gap(n,logt,RationalStream(u))
            assert gap==expected
            forced.append(dict(n=n,logt=logt,k=index,gap=gap,random_bits=bits))
    # Four exact dot offsets in the same BF16 integer lattice as the paid
    # reader. Each threshold has a pair of near-boundary conditional marks.
    mp.mp.dps=150
    mp.iv.dps=120
    scale=1<<266
    delta=[0,-scale//2,-2*scale,-32*scale]
    q=np.array(delta,dtype=object)
    zeros=np.array([0]*4,dtype=object)
    iv=mp.iv
    iv_limits=[iv.exp(iv.mpf(v)/iv.mpf(scale)/iv.sqrt(128))/8 for v in delta]
    masks=[]
    for j,v in enumerate(delta):
        threshold=mp.exp(mp.mpf(v)/scale/mp.sqrt(128))/8
        den=1<<210
        start=int(mp.floor(threshold*den))
        for numerator in (start-1,start+2):
            u=F(numerator,den)
            native=g.Bits(RationalStream(u))
            got=g.hit_mask(q,zeros,3,native).tolist()
            u_iv=iv.mpf(u.numerator)/iv.mpf(u.denominator)
            expected=[]
            for bound in iv_limits:
                if u_iv<bound:expected.append(True)
                elif u_iv>bound:expected.append(False)
                else:raise ArithmeticError("independent 120-decimal interval straddled")
            assert got==expected
            masks.append(dict(threshold_head=j,mask=got,random_bits=native.size))
    assert max(row["random_bits"] for row in forced)>=200
    assert max(row["random_bits"] for row in masks)>=210
    result=dict(growth_sha256=sha256(Path(g.__file__).read_bytes()).hexdigest(),
                power_enclosures=test_power,exact_geometric_counts=counts,dyadic_microintervals=total,
                near_gap_boundaries=forced,near_shared_weight_boundaries=masks)
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(result)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("growth",type=Path)
    p.add_argument("out",type=Path)
    run(**vars(p.parse_args()))
