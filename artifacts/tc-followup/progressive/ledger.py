"""Compare both signs under an entire three-bit suffix record, at a prefix."""
from math import isqrt
from strict import grid,public
from encoder import Q
from angles import roof

G=1<<112


def corridors(words,norms,inner):
    """Directed cumulative fraction bounds with denominator G.

    At depth j only norms[0:j+1] are known. Every word is available.
    Each interior constraint is closed for optimization. The inner
    corridor has strict slack at all true bin edges.
    """
    C=grid(3)
    def edges(word):
        l=C[word+1][int(inner)]
        u=C[word][int(not inner)]
        return l*l,u*u
    d=norms[-1]
    den=Q*Q
    def at(word,scale,base):
        low,high=edges(word)
        divisor=base*den
        x,y=G*scale*low,G*scale*high
        if inner:
            return x//divisor+1,-(-y//divisor)-1
        return x//divisor,-(-y//divisor)
    prev=[at(words[k],d,h) for k,h in enumerate(norms)]
    left,right=max(a for a,b in prev),min(b for a,b in prev)
    all_bounds=[(left,right)]+[at(t,1,1) for t in words[len(norms):]]+[(G,G)]
    assert 0<=left<right<=G and all(0<=l<u<=G for l,u in all_bounds[:-1])
    return all_bounds


def optimum(weights,bounds,start):
    """Return a certified chain of pairs (weight sum, mass).

    Find a feasible piecewise linear cumulative path in weight space.
    After each contact check both primal feasibility and slope order.
    """
    assert weights and len(weights)==len(bounds) and bounds[-1]==(G,G)
    assert all(x>0 for x in weights)
    i,y=0,start
    path=[]
    last=None
    while i<len(weights):
        low=high=None
        total=0
        for j in range(i,len(weights)):
            total+=weights[j]
            l,u=bounds[j]
            if high and (l-y)*high[1]>high[0]*total:
                amount,cost,k=high
                break
            if low and (u-y)*low[1]<low[0]*total:
                amount,cost,k=low
                break
            if not low or (l-y)*low[1]>low[0]*total:
                low=l-y,total,j
            if not high or (u-y)*high[1]<high[0]*total:
                high=u-y,total,j
        else:
            amount,cost,k=G-y,total,len(weights)-1
        assert amount>0 and cost>0
        if last is not None:
            m,w=last
            lower,upper=bounds[i-1]
            if m*cost < amount*w:
                assert y==upper
            if m*cost > amount*w:
                assert y==lower
        partial=0
        for j in range(i,k+1):
            partial+=weights[j]
            l,u=bounds[j]
            assert (l-y)*cost<=amount*partial<=(u-y)*cost
        assert partial==cost
        path.append((cost,amount))
        last=amount,cost
        i,y=k+1,y+amount
    assert y==G
    return path


def price(a,d,powers,corridor,inner):
    # The squared weights have an extra factor d to avoid radicals.
    weights=[d*n for n in powers]
    value=0
    if a<=0:
        start=corridor[0][0]
        value=-(roof if inner else isqrt)(a*a*start)
        corridor=corridor[1:]
    else:
        start=0
        weights.insert(0,a*a)
    path=optimum(weights,corridor,start)
    return value+sum((isqrt if inner else roof)(w*m) for w,m in path)


def boundary(z):
    return 16*z*abs(z)


def certified(a,norms,powers,q,words):
    """Exact archived verdict when the two enclosures are adequate.

    A second Boolean indicates if two strict alternatives have also been proved.
    The caller must supply truthful symbols and matching nested summaries.
    """
    if not (norms and powers and len(words)+1==len(norms)+len(powers)
            and all(type(t) is int and t>0 for t in norms+powers)
            and all(type(t) is int and 0<=t<8 for t in words)
            and all(i<=j for i,j in zip(norms,norms[1:]))
            and all(i>=j for i,j in zip(words,words[1:]))
            and public(a,norms[-1],sum(powers),q)):
        return None,False
    d=norms[-1]
    target=q*d*G
    outer=corridors(words,norms,False)
    if boundary(price(a,d,powers,outer,False))<=target:
        return False,False
    if a>0 and boundary(-price(-a,d,powers,outer,False))>target:
        return True,False
    inner=corridors(words,norms,True)
    strict=(boundary(price(a,d,powers,inner,True))>target and
            boundary(-price(-a,d,powers,inner,True))<target)
    return None,strict


def decide(a,norms,powers,q,words):
    """On an unresolved corridor or contact, continue without a necessity claim."""
    if not __debug__:
        return None,False
    try:
        return certified(a,norms,powers,q,words)
    except AssertionError:
        return None,False
