"""Rational full-law projections for shared rounding and its graph test."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from runpy import run_path

import clique

if not __debug__:
    raise RuntimeError("assertions required")

# Pure finite projection and cycle enumeration utilities from the companion.
oracle=run_path(str(Path(__file__).resolve().parents[1]/"trees"/"check.py"))
words=oracle["WORDS"]
pairs=tuple(combinations(range(4),2))


def show(u):
    return tuple(str(x) for x in u)


def graph_oracle(laws,examples):
    # For each law precompute violation masses in the six difference columns.
    # Signs can be complemented *after* computing these masses.
    count=odd=gap=fail=0
    for means in examples:
        violations={tuple(sum(m for a,m in law if words[a][i]!=words[a][j])
                          for i,j in pairs) for law in laws[means]}
        for signs in product((1,-1),repeat=6):
            # Test if a switching makes all signs negative.
            bad=any(all(t[i]*t[j]*e==-1 for (i,j),e in zip(pairs,signs))
                    for t in product((-1,1),repeat=4))
            odd+=bad
            sgs=[(i,j,e,1+(j==3),1) for (i,j),e in zip(pairs,signs)]
            d,_=oracle["lower"](means,sgs)
            direct=oracle["hull"](oracle["charge"](sgs,
                        [u if e==1 else 1-u for u,e in zip(m,signs)])
                        for m in violations)
            relax=oracle["hull"](oracle["charge"](sgs,[u+t for u,t in zip(z,d,strict=True)])
                        for z in oracle["covers"](sgs,d))
            if direct!=relax:
                assert bad and means!=(F(1,2),)*4,(means,signs,direct,relax)
                fail+=1
                if means==(F(1,3),)*4 and signs==(-1,)*6:
                    gap=min(a+b for a,b in direct)-min(a+b for a,b in relax)
                    assert gap==F(2,3)
            count+=1
    assert gap
    print("signed K4 full boundaries",count,"odd K4",odd,"cycle gaps",fail,
          "all-sum third means gap",gap)
    assert min(sum(w[i]==w[j] for i,j in combinations(range(5),2))
               for w in product((0,1),repeat=5))==4
    print("fair K5 minimum 4 vs caps 10/3")


def evaluate(rows,mix):
    assert sum(mix.values())==1 and min(mix.values())>0
    assert all(len(w)==len(rows) and set(w)<={0,1} for w in mix)
    assert tuple(sum(m*w[i] for w,m in mix.items()) for i in range(len(rows)))==rows
    e=[0,0]
    for i,j in combinations(range(len(rows)),2):
        e[0 if j==len(rows)-1 else 1]+=sum(
            m*(w[i]+w[j]-rows[i]-rows[j])**2 for w,m in mix.items())
    return tuple(e)


def clique_oracle(laws,examples):
    cases=knots=checks=maxwords=0
    for x in examples:
        p,q=x[:-1],x[-1]
        grid=clique.knots(p,q)
        assert clique.law(p,q,grid[0]-F(1,10**8)) is None
        knots+=len(grid)
        candidates=[]
        for b in grid+[(u+v)/2 for u,v in zip(grid,grid[1:])]+[grid[-1]+1]:
            y,z,mix=clique.law(p,q,b)
            assert (y,z)==evaluate(x,mix) and y<=b and len(mix)<=2*len(x)
            maxwords=max(maxwords,len(mix))
            checks+=1
            candidates.append((y,z))
        got=oracle["hull"](candidates)
        true=oracle["hull"](evaluate(x,{words[i]:t for i,t in l}) for l in laws[x])
        assert got==true,(x,got,true)
        cases+=1
    print("clique and star full projections",cases,"candidate budgets",knots,
          "direct mixtures",checks,"largest support",maxwords)
    examples=[(F(1,4),F(1,2),F(1,2),F(1,2)),
              (F(1,3),F(1,3),F(7,12),F(1,2))]
    sig=[]
    for x in examples:
        p,q=x[:-1],x[-1]
        a=[sum(p)-t for t in p]
        b=[t+q for t in p]
        sig.append(tuple(sum(i*j for i,j in zip(u,v)) for u,v in [(a,a),(a,b),(b,b)]))
    assert sig[0]==sig[1]
    assert [clique.knots(x[:3],x[3])[0] for x in examples]==[F(3,16),F(17,48)]
    print("same output Gram",show(sig[0]),"second minima 3/16 17/48")
    x=tuple(F((13*i+3)%23,22) for i in range(23))
    grid=clique.knots(x[:-1],x[-1])
    for b in grid:
        y,z,mix=clique.law(x[:-1],x[-1],b)
        assert (y,z)==evaluate(x,mix)
    print("23 shared bits",len(grid),"knot laws",show(grid[:1]+grid[-1:]))


def operands():
    # A and B in the product description, explicitly multiplied before pricing.
    def mat(x,y):
        table=[[int(i==a)-int(i==b) for a,b in pairs] for i in range(4)]
        a=[[t*int(i==j) for j in range(4)]+[-abs(v) for v in table[i]]
           for i,t in enumerate(x)]
        b=table+[[t*int(i==j) for j in range(6)] for i,t in enumerate(y)]
        return tuple(tuple(sum(u*v for u,v in zip(row,col,strict=True))
                         for col in zip(*b)) for row in a)
    draws=0
    for p in [(F(1,3),)*4,(F(1,2),F(1,3),F(1,4),F(3,4))]:
        for share in [F(0),F(2,5),F(1)]:
            q=tuple((1-share)*p[i]+share*(1-p[j]) for i,j in pairs)
            shifts=[sum(2*(p[i]-t)*(t+p[j]-1) for t,(i,j) in zip(q,pairs)
                        if int(j!=3)==k) for k in range(2)]
            target=mat(p,q)
            for b in sorted(set(clique.knots(p[:3],p[3])+[F(1)])):
                out=clique.law(p[:3],p[3],b)
                if out is None:
                    continue
                d2,d1,mix=out
                losses=[F(0)]*2
                avg=[[F(0)]*6 for _ in range(4)]
                my=[F(0)]*6
                for w,prob in mix.items():
                    # A single common coin for all six private copies suffices.
                    for flip,t in [(0,1-share),(1,share)]:
                        if not t:
                            continue
                        y=[1-w[j] if flip else w[i] for i,j in pairs]
                        z=mat(w,y)
                        for e,(_,j) in enumerate(pairs):
                            my[e]+=prob*t*y[e]
                            for i in range(4):
                                avg[i][e]+=prob*t*z[i][e]
                                losses[int(j!=3)]+=prob*t*(z[i][e]-target[i][e])**2
                assert list(q)==my and tuple(map(tuple,avg))==target
                assert losses==[d2+shifts[0],d1+shifts[1]]
                draws+=1
    print("direct stochastic two-factor decodes",draws,"bits",2*10**2,"vs",2*4*7)
    # Copying two identical inputs cannot have iid marginals under zero loss.
    zeros=[z for z in product((0,1),repeat=4)
           if all(z[i]==z[j] for i in range(2) for j in range(2,4))]
    assert len(zeros)==2 and all(z[2]==z[3] for z in zeros)
    count=0
    for mult in product(range(5),repeat=4):
        if sum(mult)!=4:
            continue
        a=F(mult[2]+mult[3],4)
        c=F(mult[1]+mult[3],4)
        v=F(mult[1]+mult[2],4)
        for y in range(9):
            # All input masses are eighths, so this list contains an optimal Y.
            raw=min(sum((2*m-t)*(i+j)+t*(2-i-j) for (i,j),m,t in
                        zip(product((0,1),repeat=2),mult,chosen))
                    for chosen in product(*(range(2*m+1) for m in mult))
                    if sum(chosen)==y)
            assert F(raw,8)==max(v,abs(a+c-F(y,4)))
            count+=1
    print("fixed endpoint laws and private caps",count,"independent input boundary checked")


if __name__=="__main__":
    common=[(F(1,j),)*4 for j in (2,3,4)]
    panel=common+[(F(1,8),F(1,3),F(1,2),F(13,16)),
                  (F(2,5),F(3,5),F(9,10),F(1,4))]
    allx=panel+[(F(0),F(1,3),F(2,3),t) for t in (F(0),F(1),F(2,5))]
    allx.extend([(F(1,4),F(1,2),F(1,2),F(1,2)),
                 (F(1,3),F(1,3),F(7,12),F(1,2))])
    # basic_laws permits constrained means exactly one for clamped coordinates.
    laws=oracle["basic_laws"]([(1,)+w for w in words],{x:(1,)+x for x in allx})
    graph_oracle(laws,panel)
    clique_oracle(laws,allx)
    operands()
