"""Exact regressions for words.py. Enumeration here uses only tiny grids."""
from collections import Counter
from functools import cache
from itertools import combinations,product
from math import ceil,floor,lcm
from fractions import Fraction as F

import words as w


def direct(W,tags,x,point):
    y1,x1,mix=point
    assert sum(mix.values())==1 and all(q>0 for q in mix.values())
    L=[F(0)]*2
    for k,h in enumerate(x):
        assert all(floor(h)<=z[k]<=ceil(h) and type(z[k]) is int for z in mix)
        assert sum(z[k]*q for z,q in mix.items())==h
    for a,j in zip(W,tags,strict=True):
        t=w.dot(a,x)
        L[j]+=sum(q*(w.dot(a,z)-t)**2 for z,q in mix.items())
    assert (y1,x1)==(L[1],L[0])


def determinant(A):
    # Independently by integer elimination with exact divisions.
    A=[list(x) for x in A]
    den=sgn=1
    for i in range(len(A)-1):
        if not A[i][i]:
            j=next((j for j in range(i+1,len(A)) if A[j][i]),None)
            if j is None:
                return 0
            A[i],A[j]=A[j],A[i]
            sgn=-sgn
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                A[j][k]=(A[i][i]*A[j][k]-A[i][k]*A[j][i])//den
        den=A[i][i]
    return sgn*A[-1][-1]


@cache
def bases(k):
    Z=list(product((0,1),repeat=k))
    out=[]
    for support in combinations(range(len(Z)),k+1):
        M=tuple((1,)+Z[i] for i in support)
        h=determinant(M)
        if h==0:
            continue
        cof=tuple(tuple((-1)**(i+j)*determinant(
                  [r[:j]+r[j+1:] for a,r in enumerate(M) if a!=i])
                        for j in range(k+1)) for i in range(k+1))
        out.append((support,h,cof))
    return Z,out


@cache
def laws(numer,d):
    """All BFS of the nonnegative mass equations on the shared bits."""
    Z,choices=bases(len(numer))
    out=set()
    D=d*lcm(*(h for _,h,_ in choices))
    for support,h,cof in choices:
        m=[0]*len(Z)
        for i,row in zip(support,cof):
            a=sum(x*y for x,y in zip((d,)+numer,row))*(D//(d*h))
            if a<0:
                break
            m[i]=a
        else:
            assert sum(m)==D
            assert all(sum(t*z[j] for t,z in zip(m,Z))*d==n*D for j,n in enumerate(numer))
            out.add(tuple(m))
    assert out
    return D,tuple(out)


def projection(W,tags,x):
    offset=tuple(map(floor,x))
    d=lcm(*(t.denominator for t in x))
    p=tuple(int((t-b)*d) for t,b in zip(x,offset))
    D,masses=laws(p,d)
    Z,_=bases(len(p))
    residuals=[tuple((sum(a*(h*d-r) for a,r,h in zip(row,p,z)))**2 for z in Z) for row in W]
    return {(F(sum(sum(a*b for a,b in zip(t,m)) for t,tag in zip(residuals,tags) if tag==1),D*d*d),
             F(sum(sum(a*b for a,b in zip(t,m)) for t,tag in zip(residuals,tags) if tag==0),D*d*d))
            for m in masses}


def full(W,tags,x):
    got=w.curve(W,tags,x)
    poly=projection(W,tags,x)
    assert got[0][0]==min(b for b,_ in poly)
    assert got[-1][1]==min(a for _,a in poly)
    for pt in got:
        direct(W,tags,x,pt)
        assert pt[:2] in poly
        assert w.at(got,pt[0])[:2]==pt[:2]
    last=None
    for (b,a,_),(d,c,_) in zip(got,got[1:]):
        assert b<d and a>c
        price=(a-c)/(d-b)
        assert last is None or price<last
        last=price
        assert min(u*price+v for u,v in poly)==a+price*b
        r=(2*b+d)/3
        pt=w.at(got,r)
        assert pt[:2]==(r,(2*a+c)/3)
        direct(W,tags,x,pt)
    assert w.at(got,got[0][0]-F(1,101)) is None
    assert w.at(got,got[-1][0]+1)==got[-1]
    return [(str(b),str(a)) for b,a,_ in got]


def golden(W):
    # Out-of-range 2x2 minors precede a possible full size-3 obstruction.
    for a,b in combinations(W,2):
        for i,j in combinations(range(len(a)),2):
            if abs(a[i]*b[j]-a[j]*b[i])>1:
                return 2
    return len(W) if abs(determinant(W))>1 else 0


def small(W,B,J):
    # Use the first column of twice the inverse to get the tiny input.
    # The other column moves the single unit of extra error onto row two.
    d=len(B)
    a,b=w.columns(B)[:2]
    def pad(v):
        z=[0]*len(W)
        for j,y in zip(J,v):
            z[j]=y
        return z
    x=pad(a)
    u=pad([(z+t)//2 for z,t in zip(a,b)])
    v=pad([(z-t)//2 for z,t in zip(a,b)])
    assert all(i+j==t and i*j==0 and max(abs(i),abs(j))<=1 for i,j,t in zip(u,v,x))
    assert w.mul(B,a)==(2,)+(0,)*(d-1)
    assert w.mul(B,b)==(0,2)+(0,)*(d-2)
    # Law on u,v,zero with masses 1/8192,1/8192,8190/8192.
    # Read actual second moments in units 1/8192 and subtract the floor
    # second moments, which are abs(mean) for this tiny source.
    for row in W:
        i,j,t=w.dot(row,u),w.dot(row,v),w.dot(row,x)
        assert i+j==t
        z=tuple(row[k] for k in J)
        assert i*i+j*j-abs(t)==2*int(z==B[1] or z==tuple(-e for e in B[1]))


@cache
def scores(k,p,W):
    D,M=laws(p,4)
    Z,_=bases(k)
    cols=[[sum(a*(4*h-r) for a,r,h in zip(row,p,z))**2 for z in Z] for row in W]
    return D,tuple(tuple(sum(a*b for a,b in zip(m,row)) for row in cols) for m in M)


def census(k):
    counts=Counter()
    cases=critical=inside=outside=0
    for item in product((-1,0,1),repeat=k*k):
        W=tuple(item[i:i+k] for i in range(0,k*k,k))
        m=golden(W)
        bad=w.obstruction(W)
        assert m==(len(bad[0]) if bad else 0)
        counts[m]+=1
        if m:
            small(W,*bad)
        if m!=k:
            continue
        for p in product((1,2,3),repeat=k):
            # Negating one output has no influence on square errors.
            D,rows=scores(k,p,tuple(min(v,tuple(-a for a in v)) for v in W))
            r=[sum(a*t for a,t in zip(v,p)) for v in W]
            h=[D*(t%4)*(4-t%4) for t in r]
            distance=sum(abs(t-2*sum(v)) for t,v in zip(r,W))
            delta=4*D*max(0,4-distance)
            assert min(map(sum,rows))==sum(h)+delta
            best=[u for u in rows if sum(u)==sum(h)+delta]
            for j in range(k):
                cases+=1
                assert min(u[j] for u in rows)==h[j]
                assert min(sum(u)-u[j] for u in rows)==sum(h)-h[j]
                assert min(u[j] for u in best)==h[j]
                assert max(u[j] for u in best)==h[j]+delta
                inside+=distance<4
                critical+=distance==4
                outside+=distance>4
    print(k,"TU or smallest bad order",sorted(counts.items()),"tiny tests",sum(counts.values())-counts[0])
    print("  minimal, grid and split cases",cases,"inside/on/outside",inside,critical,outside)
    print("  fields for one row",2*k*(k+1),"bits, moment bases",len(bases(k)[1]))


def larger():
    B=((1,1,0),(1,0,1),(0,1,1))
    W=[B[0]]*3+[B[1]]*2+[B[2]]*3+[(1,1,1),(1,0,0)]
    tasks=[1,1,1,0,1,0,0,0,0,1]
    for p in ((F(1,2),)*3,(F(3,4),F(1,2),F(1,2)),(F(1,8),F(5,8),F(3,8)),
              (F(-1,4),F(-1,2),F(1,2))):
        print("rectangular",list(map(str,p)),full(W,tasks,p))
    for a in (-1,0,1):
        x=F(3,4)+F(a,4096),F(3,4),F(1,2)
        pts=full(W,tasks,x)
        print("distance 1 offset",a,"/2048",len(pts),"knots")
        assert len(pts)==(3 if a<0 else 1)
    print("fixed fields",2*3*(1+len(W)))
    W4=((1,1,1,1),(1,1,0,0),(1,0,1,0),(1,0,0,1))
    for x in [(F(1,2),)*4,(F(2,3),F(1,3),F(1,2),F(-1,2)),(F(3,4),)*4]:
        print("four",list(map(str,x)),full(W4,[0,1,1,1],x))
    print("four fields",2*4*(1+len(W4)),"moment bases",len(bases(4)[1]))
    print("integral inputs",full(W,tasks,(F(1),F(-1),F(0))))
    print("partly integral",full(W,tasks,(F(1,2),F(-1),F(1,4))))
    # The triangular and two-row conflicts share row 1 and can share one miss.
    outside=[(1,1,0),(1,-1,0),(1,0,1),(0,1,-1)]
    # Row 0 requests inequality, others request equality, inequality, equality.
    # The triangle 1,2,3 conflicts as well as the parallel pair 0,1.
    tags=[0,1,0,0]
    x=(F(1,2),)*3
    try:
        w.curve(outside,tags,x)
        raise AssertionError("not refused")
    except w.Outside:
        pass
    Y=projection(outside,tags,x)
    assert min(a+b for a,b in Y)==1
    assert min(a+2*b for b,a in Y)==2
    assert min(a+2*b for a,b in Y)==1  # Swapping the coordinates changes this price.
    assert min(a for b,a in Y if b==0)==2
    assert (F(1),F(0)) in Y and (F(0),F(2)) in Y
    print("overlap refused, exact contacts (second,first) (0,2), (1,0), minimum total 1, fields",2*3*5)
    for f in (lambda:w.curve([(2,0)],[0],(F(1),F(0))),
              lambda:w.curve([(1,0)],[0],(F(2),F(0))),lambda:w.at([(0,0,{})],0.1)):
        try:
            f()
        except ValueError:
            pass
        else:
            raise AssertionError("invalid accepted")
    print("invalid and range checks passed")
    square=((1,1),(1,-1))
    x=(F(1,3),)*2
    pts=w.curve([(1.,1.),(1.,-1.)],[0,1],x)
    assert pts==w.curve(square,[0,1],x)
    point=w.at(pts,F(1,3))
    assert point[:2]==(F(1,3),F(5,9))
    direct(square,[0,1],x,point)
    # The inactive last coordinate conceals a bad minor in the first task.
    A=((1,1,0,1),(1,0,1,-1),(0,1,1,0))
    assert determinant(tuple((r[0],r[-1]) for r in A[:2]))==-2
    assert w.obstruction(tuple(r[:-1] for r in A[:2])) is None
    z=(F(1,2),F(1,2),F(1,2),0)
    pts=w.curve(A,[0,0,1],z)
    assert [u[:2] for u in pts]==[(0,1),(1,0)]
    for u in pts:
        direct(A,[0,0,1],z,u)
    print("ternary floats kept exact, inactive-column caveat verified")


if __name__=="__main__":
    assert __debug__
    census(2)
    census(3)
    larger()
