"""Exact finite common law on one extra row for small rational instances.

All mass computations use linear combinations of square roots over Q.
"""

from collections import defaultdict,deque
from fractions import Fraction as F
from functools import cache, total_ordering
from math import isqrt


def exact(x):
    if type(x) not in (int,F):
        raise ValueError("an integer or Fraction is required")
    return F(x)


def root(q):
    a,b=isqrt(q.numerator),isqrt(q.denominator)
    return F(a,b) if a*a==q.numerator and b*b==q.denominator else None


@cache
def bounds(q,bits):
    v=isqrt((q.numerator<<(2*bits))//q.denominator)
    return F(v,1<<bits),F(v+1,1<<bits)


@total_ordering
class Sum:
    """Sparse linear combination within one call to rounds.

    Keys come from one list of representatives of rational square classes.
    """

    def __init__(self,terms):
        self.v={q:c for q,c in terms.items() if c}

    def __add__(self,w):
        if not isinstance(w,Sum):
            w=number(w)
        out=dict(self.v)
        for q,c in w.v.items():
            out[q]=out.get(q,0)+c
        return Sum(out)

    __radd__=__add__

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self,w):
        return self+(-w)

    def __rsub__(self,w):
        return (-self)+w

    def scale(self,c):
        return Sum({q:a*c for q,a in self.v.items()})

    def __eq__(self,w):
        if isinstance(w,Sum):
            return self.v==w.v
        return self.v==number(w).v

    def __lt__(self,w):
        terms=(self-w).v
        if not terms:
            return False
        if len(terms)==1:
            return next(iter(terms.values()))<0
        bits=32
        while True:
            lo=hi=0
            for q,c in terms.items():
                a,b=bounds(q,bits)
                lo+=c*(a if c>0 else b)
                hi+=c*(b if c>0 else a)
            if lo>=0:
                return False
            if hi<0:
                return True
            bits*=2

    def __repr__(self):
        return " + ".join(f"{c}*sqrt({q})" for q,c in sorted(self.v.items())) or "0"


def number(c):
    return Sum({F(1):exact(c)})


def states(a):
    """Möbius inversion of the no-hit probabilities on the Boolean cube."""
    classes=[F(1)]
    def radical(q):
        for t in classes:
            c=root(q/t)
            if c is not None:
                return Sum({t:c})
        classes.append(q)
        return Sum({q:1})

    size=1<<len(a)
    masses=[]
    for mask in range(size):
        other=[x for i,x in enumerate(a) if (mask>>i)&1==0]
        if 1 in other:
            masses.append(number(0))
        else:
            u=sum((x*x/(1-x*x) for x in other),F(0))
            masses.append(1-radical(u/(1+u)))
    for i in range(len(a)):
        for mask in range(size):
            if mask>>i&1:
                masses[mask]-=masses[mask^(1<<i)]
    assert sum(masses)==1 and min(masses)>=0
    return [(tuple(i for i in range(len(a)) if mask>>i&1),v)
            for mask,v in enumerate(masses) if v>0]


def circulate(edges):
    """Lower/upper bounded simple directed graph with no antiparallel arcs."""
    src,end="excess","deficit"
    adj=defaultdict(dict)
    balance=defaultdict(lambda:number(0))

    def arc(i,j,c):
        assert i!=j and j not in adj[i] and c>=0
        adj[i][j]=c
        adj[j][i]=number(0)

    for (i,j),(lo,hi) in edges.items():
        arc(i,j,hi-lo)
        balance[j]+=lo
        balance[i]-=lo
    for i,b in balance.items():
        if b>0:
            arc(src,i,b)
        if b<0:
            arc(i,end,-b)
    while True:
        parent={src:None}
        queue=deque([src])
        while queue and end not in parent:
            i=queue.popleft()
            for j,c in adj[i].items():
                if j not in parent and c>0:
                    parent[j]=i
                    queue.append(j)
        if end not in parent:
            break
        j=end
        path=[]
        while j!=src:
            i=parent[j]
            path.append((i,j))
            j=i
        step=min(adj[i][j] for i,j in path)
        for i,j in path:
            adj[i][j]-=step
            adj[j][i]+=step
    if any(c>0 for c in adj[src].values()):
        raise ValueError("insufficient capacity for this law")
    return {(i,j):lo+adj[j][i] for (i,j),(lo,_) in edges.items()}


def sign(x):
    return int(x>0)-int(x<0)


def column(x,y,rows):
    """Unconditional selected masses per state including the balance bit."""
    k=len(x)
    s=sum(a*b for a,b in zip(x,y,strict=True))
    z=tuple(map(abs,y))+(abs(s),)
    mag=tuple(map(abs,x))+(F(1),)
    pos=tuple(a*b>=0 for a,b in zip(x,y))+(s<0,)
    edges={}
    for i,(a,t) in enumerate(zip(mag,z)):
        edges[("o",i) if pos[i] else (i,"o")]=(number(max(0,a+t-1)),number(min(t,a)))
    def link(h,i):
        return (i,("row",h)) if pos[i] else (("row",h),i)

    for h,(w,mass) in enumerate(rows):
        for i in w+(k,):
            edges[link(h,i)]=(number(0),mass)
    flow=circulate(edges)
    left=[z[i]-sum((flow.get(link(h,i),number(0)) for h in range(len(rows))),number(0))
          for i in range(k+1)]
    plan=[]
    for h,(w,mass) in enumerate(rows):
        used=[number(0),number(0)]
        cells=[]
        for i in range(k+1):
            if i in w or i==k:
                take=flow[link(h,i)]
                j=int(pos[i])
                start=used[j]
                used[j]+=take
                if used[j]>=mass:
                    used[j]-=mass
            else:
                start=number(0)
                take=min(mass,left[i])
                left[i]-=take
            assert 0<=take<=mass
            if i!=k:
                cells.append((start,start+take,sign(y[i])))
        assert used[0]==used[1]
        plan.append(cells)
    assert all(c==0 for c in left)
    return plan


def rounds(x,columns):
    """List of (signed extra row, tuple of signed columns, exact probability)."""
    x=tuple(map(exact,x))
    columns=[tuple(map(exact,y)) for y in columns]
    if not x or not columns or any(abs(v)>1 for v in x):
        raise ValueError("nonempty row and columns, row in range required")
    for y in columns:
        if len(y)!=len(x) or sum(t*t for t in y)+sum(a*b for a,b in zip(x,y))**2>1:
            raise ValueError("dimension or column norm")
    rows=states(tuple(map(abs,x)))
    plans=[column(x,y,rows) for y in columns]
    out=[]
    for h,(w,mass) in enumerate(rows):
        u=tuple(sign(t) if i in w else 0 for i,t in enumerate(x))
        cuts=[number(0),mass]
        for plan in plans:
            for a,b,_ in plan[h]:
                cuts.extend((a,b if b<=mass else b-mass))
        cuts.sort()
        for l,r in zip(cuts,cuts[1:]):
            if l<r:
                # Half-open cyclic intervals. The left endpoint represents this atom.
                words=tuple(tuple(e if a<=l<b or l+mass<b else 0
                                  for a,b,e in plan[h]) for plan in plans)
                out.append((u,words,r-l))
    return out
