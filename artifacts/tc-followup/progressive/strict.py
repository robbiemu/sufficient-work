"""Decide a strict rational cosine cutoff from a valid integer prefix.

Return None on an invalid summary or an unproved side. The exact full
comparison requires its own positive denominators. Precomputed words
must belong to this very candidate, loss, checkpoint and projection.
"""
import sys
from pathlib import Path

X=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(X/'cutoff'),str(X/'gate'),str(X/'angle-bits')]
from encoder import grid, upper


def public(a,d,vv,q):
    return (all(type(z) is int for z in (a,d,vv,q)) and d>0 and 0<=vv<=q and q>0
            and a*a<=(q-vv)*d)


def decide(a,d,vv,q,num=1,den=4,width=0,code=0):
    if (not public(a,d,vv,q) or type(num) is not int or type(den) is not int or
            abs(num)>=den or type(width) is not int or not 0<=width<=6 or
            type(code) is not int or not 0<=code<1<<width):
        return None
    target=num*abs(num)*q
    if not width:
        z=a if num>=0 else -a
        lhs=den*den*(max(z,0)**2+vv*d)
        rhs=abs(target)*d
        if num>=0 and lhs<=rhs:
            return False
        if num==0 and vv==0:
            return a>0
        if num<0 and (lhs<rhs or (lhs==rhs and z<=0 and vv>0)):
            return True
        return None
    C=grid(width)
    low,high=-upper(-a,d,vv,C,code),upper(a,d,vv,C,code)
    if low>high:
        return None
    if den*den*low*abs(low)>target:
        return True
    if den*den*high*abs(high)<=target:
        return False
    return None


def full(dot,norm,q,num=1,den=4):
    if not (public(dot,norm,0,q) and type(num) is int and type(den) is int and abs(num)<den):
        raise ValueError('invalid reference')
    return den*den*dot*abs(dot)>num*abs(num)*q*norm


def run(stages,finish,q,num=1,den=4):
    """Each report is (visible dot, visible energy, hidden query energy, width, code).

    'stages' may be a lazy iterator with None for a missing report. 'finish'
    returns the exact full dot and squared norm in this same integer scale.
    """
    visited=0
    for stage in stages:
        visited+=1
        if not isinstance(stage,tuple) or len(stage)!=5:
            continue
        a,d,vv,width,code=stage
        decision=decide(a,d,vv,q,num,den,width,code)
        if decision is not None:
            return decision,False,visited
    dot,norm=finish()
    return full(dot,norm,q,num,den),True,visited
