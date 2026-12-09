"""Exact rational checks for fixed native operands and a length-scaled grid."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys


def exp_minus_two_interval(terms):
    # exp(2) in [partial sum, partial sum + next term/(1-ratio)].
    term=F(1); e=term
    for i in range(1,terms+1):
        term*=F(2,i); e+=term
    remainder=term*F(2,terms+1)/(1-F(2,terms+2))
    return 1/(e+remainder),1/e


def terms():
    M=2**19
    J,H=161,2
    alpha=F(1,48)
    low,high=exp_minus_two_interval(30)
    pre=F(554,4096)
    assert F(1,8)<pre<low<high<pre+F(1,4096)
    exponent=alpha**2*(M//8)/(2*(1+alpha/3))
    assert exponent>12 and F(5,2)**12>4*H*J*20
    err=2*alpha/(1-alpha)+2*F(1,4096)+F(1,512)
    assert err<F(1,20) and 2**(76//4)==M
    # A small separate deterministic tape checks the index/predicate identities.
    # The asymptotic certificate's M is the value above, not this small cutoff.
    n,m=128,8
    marks=[F(2*((37*i+11)%n)+1,2*n) for i in range(n)]
    keys=[1 if i%3 else -1 for i in range(n)]
    pr=F(m,n)
    proposals=[i for i,u in enumerate(marks) if u<=pr]
    assert len(proposals)==m
    def matches(i,h,j):
        left=(marks[i]*n)**4
        r=(F(1),F(1)) if keys[i]==h else (low,high)
        tl,tu=(t**4*2**j for t in r)
        assert (left<=tl) or left>tu
        return left<=tl
    masks=[]
    for j in range(13):  # 2^(j/4)<=8, so every hit has U<=8/n.
        row=[]
        for h in (-1,1):
            dense=[i for i in range(n) if matches(i,h,j)]
            sparse=[i for i in proposals if matches(i,h,j)]
            assert dense==sparse
            row.append(dense)
        masks.append(row)
    return dict(M=M,target_level=76,levels=J,heads=H,bernstein_exponent_lower=str(exponent),
                simultaneous_factor=4*H*J*20,emitted_BF16_error_upper=str(err),
                exact_native_fixture=dict(rows=n,small_example_M=m,proposals=proposals,
                                    head_levels=2*len(masks),terminal_masks=masks[-1]))


if __name__=='__main__':
    obj=terms()
    Path(sys.argv[1]).write_text(json.dumps(obj,indent=2)+'\n')
    print(obj)
