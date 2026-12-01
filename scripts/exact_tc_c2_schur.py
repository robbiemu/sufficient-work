#!/usr/bin/env python3
"""Dependency-free rational audit for signed suffix rounding and Cayley witnesses."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt
from random import Random


def dot(x, y):
    return sum((a*b for a,b in zip(x,y,strict=True)), F(0))


def mv(a, x):
    return [dot(row,x) for row in a]


def transpose(a):
    return [list(row) for row in zip(*a)]


def mm(a, b):
    columns = transpose(b)
    return [[dot(row,col) for col in columns] for row in a]


def eye(n, value=F(1)):
    return [[value if i==j else F(0) for j in range(n)] for i in range(n)]


def add_outer(a, x, y, scale=F(1)):
    for i,xi in enumerate(x):
        for j,yj in enumerate(y):
            a[i][j] += scale*xi*yj


def solve(a, rhs):
    """Gauss-Jordan with one or more RHS columns."""
    rows = [list(l)+list(r) for l,r in zip(a,rhs,strict=True)]
    n = len(rows)
    for i in range(n):
        p = next(k for k in range(i,n) if rows[k][i])
        rows[i],rows[p] = rows[p],rows[i]
        scale = rows[i][i]
        rows[i] = [x/scale for x in rows[i]]
        for k in range(n):
            if k != i and rows[k][i]:
                scalar = rows[k][i]
                rows[k] = [b-scalar*c for b,c in zip(rows[k],rows[i],strict=True)]
    return [r[n:] for r in rows]


def sv(a,b):
    return [r[0] for r in solve(a,[[x] for x in b])]


def ref_keys(columns, lam):
    # Direct QR-independent FEATURE-coordinate suffix systems. For each j store
    # the conditional coefficients of all earlier fixed residuals.
    gram = [[dot(u,v)+(lam if i==j else 0) for j,v in enumerate(columns)]
            for i,u in enumerate(columns)]
    d = len(columns)
    out = [[]]
    for j in range(1,d):
        tail = [row[j:] for row in gram[j:]]
        rhs = [row[:j] for row in gram[j:]]
        out.append(solve(tail,rhs)[0])
    return out


def code(v):
    return min(3,max(-3,round(v)))


def ref_path(keys,weights):
    codes,values,f = [],[],[]
    for j,w in enumerate(weights):
        v = w-dot(keys[j],f)
        q = code(v)
        values.append(v)
        codes.append(q)
        f.append(q-w)
    return codes,values


def residual_plan(columns, lam, rank):
    cdim = len(columns[0])-rank
    retained = [x[:rank] for x in columns]
    discarded = [x[rank:] for x in columns]
    a = eye(rank,lam)
    cross = [[F(0)]*rank for _ in range(cdim)]
    schur = eye(cdim,lam)
    complement_gram = eye(cdim,lam)
    beta = F(0)
    steps = []
    for y,e in reversed(list(zip(retained,discarded,strict=True))):
        g = sv(a,y)
        d = 1+dot(y,g)
        v = [u-z for u,z in zip(e,mv(cross,g),strict=True)]
        steps.append((y,g,d,v,beta))
        add_outer(a,y,y)
        add_outer(cross,e,y)
        add_outer(complement_gram,e,e)
        add_outer(schur,v,v,1/d)
        beta += dot(v,v)/d
        if rank and cdim:
            correction = mm(cross,solve(a,transpose(cross)))
            original = [[x-z for x,z in zip(row,off,strict=True)]
                        for row,off in zip(complement_gram,correction,strict=True)]
        else:
            original = complement_gram
        assert original==schur
        assert sum((schur[i][i]-lam for i in range(cdim)),F(0))==beta
    return steps[::-1]


def interval_squared(v,d,b,beta,lam):
    a = dot(v,v)/d
    z = dot(v,b)/d
    base = lam+a
    if len(b) <= 1:
        return z/(base+beta), F(0)
    center = (1/base + 1/(base+beta))*z/2
    dp = beta/(base*(base+beta))
    dt = beta/(lam*(lam+beta))
    bperp2 = dot(b,b) - (dot(v,b)**2/dot(v,v) if any(v) else 0)
    radius2 = ((dp*z)**2 + (a/d)*dp*dt*bperp2)/4
    return center,radius2


def cell_margin(center,q):
    edge = []
    if q != -3:
        edge.append(center-q+F(1,2))
    if q != 3:
        edge.append(q+F(1,2)-center)
    return min(edge)


def sqrt_upper(x):
    """Exact rational upper square root, exact at zero and dyadic squares."""
    assert x >= 0
    scale=1<<80
    numerator=x.numerator*scale*scale
    root=isqrt(numerator//x.denominator)
    if root*root*x.denominator<numerator:
        root+=1
    return F(root,scale)


def audit_adjacent(columns,lam,w,codes,values):
    n=len(columns[0])
    beta=sum((dot(x,x) for x in columns),F(0))
    prev=[F(0)]*n
    actual=[F(0)]*n
    carry=remainder=F(0)
    certified=0
    for j,t in enumerate(columns):
        sq=dot(t,t)
        beta-=sq
        error=[z-carry*u for z,u in zip(actual,prev,strict=True)]
        assert dot(error,error)<=remainder**2
        theta=dot(t,prev)/sq if sq else F(0)
        perp=[u-theta*v for u,v in zip(prev,t,strict=True)]
        cm,r2=interval_squared(t,F(1),prev,beta,lam)
        lmin=sq/(lam+sq+beta)
        lmax=sq/(lam+sq)
        ell=max(lmin,min(F(1,2),lmax))
        gain=sqrt_upper(ell*(1-ell)/lam)
        center=w[j]-carry*cm
        radius=abs(carry)*sqrt_upper(r2)+gain*remainder
        assert abs(values[j]-center)<=radius
        q=code(center)
        if radius==0 or cell_margin(center,q)>radius:
            assert q==codes[j]
            certified+=1
        f=codes[j]-w[j]
        actual=[u+f*v for u,v in zip(actual,t,strict=True)]
        remainder+=abs(carry)*sqrt_upper(dot(perp,perp))
        carry=f+theta*carry
        prev=t
    return certified


def audit_path(plan,lam,w,codes,values):
    y,_,_,v,_=plan[0]
    h,b = [F(0)]*len(y),[F(0)]*len(v)
    certified=0
    for j,(y,g,d,v,beta) in enumerate(plan):
        alpha=dot(y,h)
        center,radius2 = interval_squared(v,d,b,beta,lam)
        scalar_center = w[j]-alpha-center
        assert (values[j]-scalar_center)**2<=radius2
        q=code(scalar_center)
        margin=cell_margin(scalar_center,q)
        if (margin>0 and margin**2>radius2) or radius2==0:
            assert q==codes[j]
            certified+=1
        change=codes[j]-w[j]+alpha
        h=[s+k*change for s,k in zip(h,g,strict=True)]
        b=[s+k*change for s,k in zip(b,v,strict=True)]
    return certified


def check_schur(seed, trials):
    rng=Random(seed)
    cells=certs=plans=adjacent_cells=adjacent_certs=0
    for i in range(trials):
        n,d=rng.randrange(2,6),rng.randrange(3,8)
        columns=[[F(rng.randint(-3,3),rng.randint(1,4)) for __ in range(n)] for _ in range(d)]
        lam=F(rng.randrange(1,5),rng.randrange(1,5))
        keys=ref_keys(columns,lam)
        weights=[[F(rng.randrange(-27,28),8) for _ in range(d)] for __ in range(3)]
        paths=[ref_path(keys,w) for w in weights]
        for w,(codes,values) in zip(weights,paths,strict=True):
            adjacent_certs+=audit_adjacent(columns,lam,w,codes,values)
            adjacent_cells+=d
        for rank in range(n+1):
            plan=residual_plan(columns,lam,rank)
            plans+=1
            for w,(codes,values) in zip(weights,paths,strict=True):
                certs+=audit_path(plan,lam,w,codes,values)
                cells+=d
    t,b,lam=[F(1),F(0)],[F(1),F(1)],F(1)
    c,r2=interval_squared(t,F(1),b,F(1),lam)
    endpoints=[]
    for line in ([F(2),F(1)],[F(2),F(-3)]):
        s=eye(2,lam)
        add_outer(s,t,t)
        for norm2 in (F(1,5),F(4,5)):
            add_outer(s,line,line,norm2/dot(line,line))
        value=dot(t,sv(s,b))
        assert (value-c)**2==r2
        endpoints.append(value)
    assert endpoints==[F(1,4),F(7,12)]
    special=[[F(1),F(0)],[F(0),F(0)],[F(0),F(0)],[F(1),F(1)],[F(2),F(2)]]
    w=[F(1,4),F(1,2),F(1,2),F(3,8),F(1,2)]
    q,values=ref_path(ref_keys(special,F(1)),w)
    audit_adjacent(special,F(1),w,q,values)
    return dict(trials=trials,plans=plans,conditional_enclosures=cells,certified_local_cells=certs,
                adjacent_enclosures=adjacent_cells,adjacent_local_cells=adjacent_certs,
                consecutive_zero_columns_checked=True,noncollinear_extremizers=list(map(str,endpoints)))


def cayley(n,signs):
    plus,minus=eye(n),eye(n)
    it=iter(signs)
    for i in range(n):
        for j in range(i+1,n):
            value=F(next(it),4*n)
            plus[i][j]=value
            plus[j][i]=-value
            minus[i][j]=-value
            minus[j][i]=value
    return mm(plus,solve(minus,eye(n)))


def check_information(n):
    bits=n*(n-1)//2
    lam=F(1,50)*2*n/(2*n+1)
    eta=min(F(1,4),lam/4)
    covered=set()
    min_margin=None
    loss_flips=0
    for signs in product((-1,1),repeat=bits):
        q=cayley(n,signs)
        assert mm(q,transpose(q))==eye(n)
        cols=transpose(q)+eye(n)+[[F(0)]*n]
        keys=ref_keys(cols,lam)
        actual=[]
        for i in range(n):
            w=[eta if k==i else F(0) for k in range(n)]+[F(1,2)]*n+[F(3)]
            codes,values=ref_path(keys,w)
            assert codes[:n]==[0]*n and codes[-1]==3
            predicted=[int(q[j][i]>0) for j in range(n)]
            assert codes[n:2*n]==predicted
            product_residual=[codes[n+j]-F(1,2)-eta*q[j][i] for j in range(n)]
            loss=dot(product_residual,product_residual)
            for j in range(i+1,n):
                actual.append(1 if codes[n+j] else -1)
                assert abs(q[j][i])>=F(1,3*n)
                margin=abs(values[n+j]-F(1,2))
                assert margin>=eta/(3*n*(lam+1))
                min_margin=margin if min_margin is None else min(margin,min_margin)
                flipped=product_residual.copy()
                flipped[j]+=1-2*codes[n+j]
                assert dot(flipped,flipped)-loss==2*eta*abs(q[j][i])
                loss_flips+=1
        assert actual==[-s for s in signs]
        covered.add(tuple(actual))
    assert len(covered)==2**bits
    return dict(n=n,encoded_bits=bits,distinct_code_tables=len(covered),product_loss_flips=loss_flips,
                smallest_checked_margin=str(min_margin),proved_margin=str(eta/(3*n*(lam+1))))


def check_pairs(n):
    rotation=cayley(n,[(-1)**i for i in range(n*(n-1)//2)])
    basis=[]
    for j in range(n):
        before=[F(0)]*n
        before[j]=F(24,25)
        before[(j+1)%n]=F(7,25)
        u=mv(rotation,before)
        assert dot(u,u)==1
        basis.append(u)
    lam=F(1,50)*5*n/(2*n+1)
    covered=set()
    checks=0
    for delta in (F(0),1/(16*(n+lam))):
        bank=product((-1,1),repeat=n) if not delta else [(1,)*n]
        for signs in bank:
            columns=[]
            for u,s in zip(basis,signs,strict=True):
                columns.extend(([2*x for x in u],[s*x for x in u]))
            columns.append([F(0)]*n)
            w=[(F(1,2)+delta)/2,F(1,2)-delta]*n+[F(3)]
            codes,values=ref_path(ref_keys(columns,lam),w)
            assert codes[:-1:2]==[0]*n and codes[1:-1:2]==[int(s>0) for s in signs] and codes[-1]==3
            assert audit_path(residual_plan(columns,lam,0),lam,w,codes,values)==2*n+1
            assert audit_adjacent(columns,lam,w,codes,values)==2*n+1
            for k in range(1,2*n,2):
                assert cell_margin(values[k],codes[k])>0
            if not delta:
                covered.add(tuple(codes))
            checks+=len(codes)
    assert len(covered)==2**n
    return dict(n=n,sign_tables=len(covered),guard_free_certified_codes=checks,ambient_rank=n)


def prefix_scope_example():
    transform=cayley(2,[1])
    columns=transpose(transform)+eye(2)+[[F(0),F(0)]]
    w=[F(1,4),F(0),F(1,2),F(1,2),F(3)]
    reference,_=ref_path(ref_keys(columns,F(1)),w)
    assert reference==[0,0,1,0,3]
    def loss(codes):
        error=mv(transpose(columns),[q-v for q,v in zip(codes,w,strict=True)])
        return dot(error,error)
    ref=loss(reference)
    changed=loss([1,0,0,1,3])
    assert (ref,changed)==(F(269,1040),F(157,1040))
    return dict(forced_prefix_loss=str(ref),alternative_prefix_loss=str(changed))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension",type=int,default=4)
    p.add_argument("--trials",type=int,default=24)
    p.add_argument("--seed",type=int,default=1432)
    args=p.parse_args()
    if not 2<=args.dimension<=5 or args.trials<1:
        p.error("choose 2 to 5 dimensions and a positive trial count")
    print(json.dumps(dict(schur=check_schur(args.seed,args.trials),paired=check_pairs(args.dimension),
                          orthogonal_information=check_information(args.dimension),
                          prefix_scope=prefix_scope_example()),indent=2))


if __name__=="__main__":
    main()
