"""Exact decisions and laws for one rounded row in a fixed pair of products.

W is the stack of the two transposed right factors, labels are task 0 or 1.
Exhaustive minor recognition is intended only for small examples.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import floor,ceil


def dot(u,v):
    return sum(x*y for x,y in zip(u,v,strict=True))


def mul(W,x):
    return tuple(dot(w,x) for w in W)


def det(W):
    if not W:
        return 1
    if len(W)==1:
        return W[0][0]
    return sum((-1)**i*a*det([r[:i]+r[i+1:] for r in W[1:]])
               for i,a in enumerate(W[0]) if a)


def obstruction(W):
    """Return the first bad square in order of size, or None."""
    for d in range(2,min(len(W[0]),len(W))+1):
        for J in combinations(range(len(W[0])),d):
            for I in combinations(range(len(W)),d):
                B=tuple(tuple(W[i][j] for j in J) for i in I)
                if abs(det(B))>1:
                    return B,J
    return None


def columns(B):
    """Integer columns of twice the inverse of a minimal obstruction."""
    z=det(B)
    assert abs(z)==2
    def cofactor(i,j):
        return (-1)**(i+j)*det([r[:j]+r[j+1:] for k,r in enumerate(B) if k!=i])
    out=[tuple((z//2)*cofactor(i,j) for j in range(len(B))) for i in range(len(B))]
    assert all(set(v)<=set((-1,1)) for v in out)
    return out


def null_vector(rows,d):
    """One exact null direction, or None at full rank."""
    basis={}
    for row in rows:
        v=list(map(F,row))
        for k,b in basis.items():
            if v[k]:
                v=[x-v[k]*y for x,y in zip(v,b)]
        j=next((j for j,x in enumerate(v) if x),None)
        if j is not None:
            basis[j]=[x/v[j] for x in v]
    free=next((j for j in range(d) if j not in basis),None)
    if free is None:
        return None
    x=[F(0)]*d
    x[free]=F(1)
    for j,b in reversed(basis.items()):
        x[j]=-dot(x,b)
    return tuple(x)


def step(rows,z,v):
    t=min((b-dot(a,z))/dot(a,v) for a,b in rows if dot(a,v)>0)
    assert t>0
    return tuple(x+t*r for x,r in zip(z,v)),t


def decompose(rows,p):
    """The active face contains an integral vertex. Use at most d+1 atoms."""
    out={}
    mass=F(1)
    for i in range(len(p)+1):
        z=p
        while True:
            tight=[a for a,b in rows if dot(a,z)==b]
            v=null_vector(tight,len(p))
            if v is None:
                break
            z,_=step(rows,z,v)
        assert set(z)<={0,1}
        atom=tuple(map(int,z))
        if z==p:
            out[atom]=mass
            return out
        p,t=step(rows,p,tuple(x-y for x,y in zip(p,z)))
        out[atom]=mass*t/(1+t)
        mass/=1+t
    raise AssertionError("affine dimension did not fall")


def ordinary(W,p,B):
    d=len(p)
    rows=[]
    for a in list(W)+[tuple(int(i==j) for j in range(d)) for i in range(d)]:
        h=dot(a,p)
        rows.extend([(a,ceil(h)),(tuple(-x for x in a),-floor(h))])
    if B:
        # Keep a halfspace through the axes at signed distance one.
        signs=[1 if dot(a,p)*2>=sum(a) else -1 for a in B]
        normal=tuple(-dot(w,signs) for w in zip(*B))
        rows.append((normal,sum(normal)//2-1))
    return decompose(rows,p)


def floor_cost(x):
    z=x-floor(x)
    return z*(1-z)


class Outside(Exception):
    """Outside the certified class, without a conclusion about feasibility."""


def curve(W,tasks,source):
    """All lower convex vertices, (second, first, law on shared row words)."""
    if (not W or not source or len(W)!=len(tasks) or set(tasks)-{0,1}
        or any(len(w)!=len(source) or set(w)-{-1,0,1} for w in W)
        or any(type(x) not in (int,F) or abs(x)>1 for x in source)):
        raise ValueError("invalid fixed-grid problem")
    # Ternary 1.0 compares equal to 1. Do not let a field change the arithmetic.
    if any(type(a) not in (int,F,float) for row in W for a in row):
        raise ValueError("real ternary entries required")
    W=tuple(tuple(map(int,row)) for row in W)
    x=tuple(map(F,source))
    J=[i for i,t in enumerate(x) if t!=floor(t)]
    p=tuple(x[j]-floor(x[j]) for j in J)
    M=tuple(tuple(int(w[j]) for j in J) for w in W)
    base=[sum(floor_cost(dot(w,x)) for w,t in zip(W,tasks) if t==i) for i in (0,1)]

    def lift(law):
        def encode(u):
            bits=dict(zip(J,u,strict=True))
            return tuple(floor(v)+bits.get(i,0) for i,v in enumerate(x))
        return {encode(z):a for z,a in law.items() if a}

    if not p:
        return [(base[1],base[0],lift({():F(1)}))]
    bad=obstruction(M)
    B=None
    if bad:
        B,cols=bad
        if len(cols)!=len(p):
            raise Outside("a proper subset of the fractional coordinates already fails")
        twice=columns(B)
        d=mul(B,[v-F(1,2) for v in p])
        delta=1-sum(map(abs,d))
        if delta>0:
            # c[t,j] counts copies up to sign of basic row j in task t.
            costs=[[sum(int(t==i and (w==b or w==tuple(-a for a in b)))
                        for w,t in zip(M,tasks)) for i in (0,1)] for b in B]
            pairs={}
            for j,(f,s) in enumerate(costs):
                law=defaultdict(F)
                for k,v in enumerate(twice):
                    for sign in (-1,1):
                        word=tuple((1+sign*z)//2 for z in v)
                        law[word]+=max(0,sign*d[k])+(delta/2 if j==k else 0)
                pairs[base[1]+s*delta,base[0]+f*delta]=lift(law)
            ans=[]
            for y,x1 in sorted(pairs):
                if ans and x1>=ans[-1][1]:
                    continue
                while len(ans)>=2:
                    a,b,_=ans[-2]
                    c,e,_=ans[-1]
                    if (e-b)*(y-c)<(x1-e)*(c-a):
                        break
                    ans.pop()
                ans.append((y,x1,pairs[y,x1]))
            return ans
    return [(base[1],base[0],lift(ordinary(M,p,B)))]


def at(points,budget):
    if type(budget) not in (int,F):
        raise ValueError("exact budget required")
    if budget<points[0][0]:
        return None
    for (y,x,u),(z,w,v) in zip(points,points[1:]):
        if budget<z:
            t=F(budget-y,z-y)
            law=defaultdict(F)
            for terms,mass in ((u,1-t),(v,t)):
                for h,prob in terms.items():
                    law[h]+=prob*mass
            return budget,(1-t)*x+t*w,{k:q for k,q in law.items() if q}
    return points[-1]
