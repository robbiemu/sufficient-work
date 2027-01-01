"""Direct diagnostics for the 9-row formula and a 10-row family."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod, isqrt
from classify import NINE

def chi(x,p):
    return (pow(x, (p-1)//2, p)+1)%p-1


def legendre(a,p):
    return sum(chi(i*(i-1)*(i-a),p) for i in range(p))


def signs(x,y,p):
    return tuple(chi(v,p) for v in (x,x-1,y,y-1,y-x))


def moments(x,y,p):
    # Direct physical signs, omitting infinity, 0, 1, x, y in that order.
    rows = [[1]*(p+1)]
    for b in (0,1,x,y):
        rows.append([1]+[chi(i-b,p) or -1 for i in range(p)])
    return tuple(sum(prod(row[c] for j,row in enumerate(rows) if j!=i)
                     for c in range(p+1)) for i in range(5))


def coord(a,b,c,d,p):
    # The old infinity is represented by None.
    v = [a,b,c,d]
    def delta(i,j):
        x,y = v[i],v[j]
        return 1 if x is None else -1 if y is None else x-y
    return delta(3,1)*delta(2,0)*pow(delta(2,1)*delta(3,0), -1,p)%p


def parts(edges,p):
    out=[]
    for j in (4,3,2,1,0):
        d=defaultdict(list)
        for i,(x,y) in enumerate(edges):
            pts=[None,0,1,x,y]
            u=coord(*(a for k,a in enumerate(pts) if k!=j),p)
            d[u].append(i)
        out.append(tuple(sorted(tuple(ns) for ns in d.values())))
    return tuple(out)


def nine(p,t):
    a,b=-t*(t+1)%p,-t*t%p
    X=[a*pow(t,k,p)%p for k in (0,-4,-5,-3)]
    Y=[b*pow(t,k,p)%p for k in (0,-1,-4,-3)]
    E=[(X[i],Y[j]) for i,j in ((0,0),(0,1),(1,0),(1,2),(2,1),
                               (2,3),(3,1),(3,2),(3,3))]
    assert parts(E,p)==NINE
    assert {signs(*e,p) for e in E}=={(-1,1,-1,-1,1)}
    ws={moments(*e,p) for e in E}
    S=legendre(a,p)
    expected=(S==legendre(X[3],p) and legendre(-t,p)==0 and legendre(b,p)==0)
    assert (len(ws)==1)==expected
    if expected:
        assert ws=={(0,4-S,0,0,4+S)}
        print('nine',p,t,E[0],ws)
    return expected


def ten():
    p=743
    v=[None,0,1,3,478]
    E=[]
    for d,j in product((1,-1),range(5)):
        a,b,c,x,y=(v[(j+d*k)%5] for k in range(5))
        E.append((coord(a,b,c,x,p),coord(a,b,c,y,p)))
    assert len(set(E))==10
    assert all(len(block)==2 for part in parts(E,p) for block in part)
    assert {signs(*e,p) for e in E}=={(1,1,1,1,1)}
    ws={moments(*e,p) for e in E}
    assert ws=={(24,-24,24,-24,24)}
    print('ten',p,E[0],ws)


if __name__=='__main__':
    n=m=0
    for p in range(7,2000,4):
        if any(p%k==0 for k in range(2,isqrt(p)+1)):
            continue
        for t in range(2,p):
            if (t**4+t**3+2*t*t+2*t+1)%p==0 and chi(t,p)==1:
                n+=1
                m+=nine(p,t)
    print('quartic tests', n, 'exact',m)
    ten()
