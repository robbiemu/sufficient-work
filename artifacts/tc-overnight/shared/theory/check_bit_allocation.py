"""Rational fixtures for the rate-allocation theorem. No model inputs."""
from fractions import Fraction as F
from itertools import product
from positive_vectors import (E, g, z, c, e as e1, f as e2, scale, add, cols,
                              det, inv, mv, mm, distance2)


def spread(r):
    return [add(g,scale(F(i,100*r),e1)) for i in range(r-1)]


def fixture(p):
    first = (g,(2,3))
    low = [cols(add(g,scale(-F(1,i),z)),scale(F(1,6),z)) for i in (6,4)]
    side = [(g,scale(2,g)),(scale(F(1,2),first[1]),first[1])]
    targets = [cols(g,scale(2,g)),cols(g,scale(2,g))]
    high = [cols(gi,scale(3,z)) for gi in spread(p)]
    targets.extend(mm(s,cols(*first)) for s in high)
    source = []
    for i,s in enumerate(low+high):
        x = mm(s,inv(E))
        w = scale(12 if i<2 else 30,e2)
        y2 = mv(E,w)
        v = side[i] if i<2 else first
        for j,row in enumerate(v):
            y1 = mv(E,row)
            a,b = mv(x,y1),mv(x,y2)
            assert a == mv(targets[i],(e1,e2)[j])
            assert b == scale(2 if i<2 else 90,z)
            assert det(x)>0 and det(cols(a,b))!=0
            assert all(0<t<=30 for t in x[0]+x[1]+y1+y2)
            pr = F(1,8) if i<2 else F(1,4*(p-1))
            source.append((i,j,pr,x,y1,y2,a,b))
    assert sum(rec[2] for rec in source)==1
    assert len({rec[-2:] for rec in source})==2*p
    assert len({a for _,_,_,_,y,_,a,_ in source if y==mv(E,g)})==p
    assert len({rec[3] for rec in source})==p+1
    assert len({rec[4] for rec in source})==4
    return source,high,targets[2:]


def costs(source,matrices,first,second):
    # A repeated observed input must have the same word on every draw.
    seen = [{},{},{}]
    d1 = d2 = 0
    for i,j,pr,x,y1,y2,a,b in source:
        m,u,v = matrices[i],first[i][j],second[i]
        for book,arg,value in zip(seen,[x,y1,y2],[m,u,v]):
            assert book.setdefault(arg,value)==value
        d1 += pr*distance2(a,mv(m,u))
        d2 += pr*distance2(b,mv(m,v))
    return d1,d2,tuple(len(set(t.values())) for t in seen)


def run(b):
    p = 1<<(b-2)
    source,high,hcols = fixture(p)
    # Integer allocation counts include all non-power-of-two alphabet sizes.
    splits = [(r,h,q) for r in range(p,2*p+1) for h in range(2,5) for q in (1,2)
              if r*h*q<=4*p]
    assert [t for t in splits if t[2]!=1]==[(p,2,2)]
    assert all(h<=3 or r==p for r,h,q in splits)
    base = [(g,(2,3))]*(p+1)
    for A in (10,16,32,128):
        for u in (F(0),F(1,3),F(4,5),F(999,1000),F(1)):
            theta = 2*(1-u)
            s = F(7,5)
            lam = 3*theta/(A*A-18)
            low = cols(add(g,scale(-lam*s,c)),scale(lam,c))
            a = [low]*2+high
            w = [(3,3*s+(theta/lam if theta else 0))]*2+[scale(30,e2)]*(p-1)
            d = (scale(A,(F(1,2),-F(1,2))),scale(A,(F(1,12),F(1,4))))
            # The transformed first and second books are used in real coordinates.
            m = [mm(v,d) for v in a]
            v = [[mv(inv(d),r) for r in pair] for pair in base]
            w = [mv(inv(d),r) for r in w]
            assert max(abs(z0) for block in m+v+[w] for row in block for z0 in row)<=A
            l1,l2,size = costs(source,m,v,w)
            assert (l1,l2)==(lam*lam/40,u*u)
            assert size==(p,2,2)
        eps = F(1,A)
        d = ((1,-eps/2),(0,1))
        mats = [cols(g,scale(eps,z))]*2+high
        mats = [mm(v,d) for v in mats]
        words = [[mv(inv(d),r) for r in pair] for pair in base]
        sec = [mv(inv(d),scale(2/eps,e2))]*2+[mv(inv(d),scale(30,e2))]*(p-1)
        assert min(z0 for block in mats+words+[sec] for row in block for z0 in row)>0
        assert costs(source,mats,words,sec)[:2]==(25*eps*eps/2,0)
    # Four private vectors, one second word, two distinct low matrices.
    mats = [cols(g,add(scale(2,g),scale(F(1,15),z))),
            cols(add(g,scale(-F(1,30),z)),scale(2,g))]+hcols
    v = [(e1,scale(2,e1)),(scale(F(1,2),e2),e2)]+[(e1,e2)]*(p-1)
    assert costs(source,mats,v,[(-60,30)]*(p+1)) == (0,0,(p+1,4,1))
    assert (p+1).bit_length()+2 == b+1
    print("bits",b,"draws",len(source),"pairs",2*p,"possible splits after lower bounds",len(splits))


def edge():
    # Fit every deterministic assignment, and both endpoint orders of every edge.
    rows = [(0,0),(0,1),(1,1)]
    def losses(assign,i,u):
        values = [F(0),F(0)]
        for l in (0,1):
            w = [((u if l else 1-u) if j==i else (1 if x==l else 0)) for j,x in enumerate(assign)]
            if sum(w):
                for d in (0,1):
                    mean = F(sum(r[d]*t for r,t in zip(rows,w)),sum(w))
                    values[d] += sum((r[d]-mean)**2*t for r,t in zip(rows,w))/3
        return tuple(values)
    grid = [F(j,12) for j in range(13)]
    dets = [losses(a,-1,F(0)) for a in product((0,1),repeat=3)]
    assert min(x for x,y in dets if y<=F(1,9))==F(1,6)
    for u in grid:
        assert losses((0,0,1),1,u)==(u/(3*(1+u)),(1-u)/(3*(2-u)))
    points = [losses(a,i,u) for a in product((0,1),repeat=3) for i in range(3) for u in grid]
    assert min(x for x,y in points if y<=F(1,9))==F(1,9)
    print("Joint edge test",len(dets),len(points),"at 1/9 deterministic 1/6 stochastic 1/9")


def exceptional():
    # Coefficients on the first two private basis vectors when one limiting
    # matrix is invertible and the other one is singular.
    possibilities = set()
    for flag in ("L","J"):
        for third in (False,True):
            if flag=="L":
                coeff = (F(1,2) if third else F(1), 2)
            else:
                coeff = (1,4 if third else 2)
            possibilities.add((coeff[0],coeff[1]-2*coeff[0]))
    assert possibilities=={(1,0),(F(1,2),1),(1,2)}
    for t in (F(5,2), F(0), F(-3), F(4)):
        obj = (2*(t-3)**2+2)/4+t*t/10
        assert obj==F(5,4)+F(3,5)*(t-F(5,2))**2
    print("Singular low coefficients t, t/2+y, t+2y. Minimum bound 5/4")


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    edge()
    exceptional()
    for b in range(3,10):
        run(b)
