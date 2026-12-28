"""Exact rational instances of prescribed missing minima and cap schedules."""
from fractions import Fraction as F
from itertools import product


def unit(j,n=3):
    return tuple(F(i==j) for i in range(n))


def pair(t):
    return (1-t*t)/(1+t*t),2*t/(1+t*t)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def mult(s,x):
    return tuple(s*t for t in x)


def decode(cols,w):
    return tuple(dot(u,w) for u in zip(*cols))


def distance(a,b):
    return sum((x-y)**2 for x,y in zip(a,b,strict=True))


def schedule(angles,mask):
    target,enabled = [],[]
    for i,(c,s) in enumerate(angles):
        assert c*c+s*s==1
        for sign in (-1,1):
            f = (F(0),c,sign*s)
            g = (F(0),s,-sign*c)
            enabled.append((len(target),bool(mask>>i&1)))
            target.extend([f,g,unit(0)] if mask>>i&1 else [unit(0),g,f])
    target.extend((unit(0),unit(0),unit(2)))
    return target,enabled


def test(angle,angles,mask,cap):
    x,y = angle
    assert x*x+y*y==1 and x>=0 and y>=0 and cap>=1
    w = (F(0),x,y)
    t = len(angles)
    n = 6*t+3
    b = y*y/2
    cols,slots = schedule(angles,mask)
    book = [(dot(f,unit(0)),dot(f,w)) for f in cols]
    forced = {j for j,on in slots if on and not any(book[j])}
    holes = [c*c/2 for j,(c,s) in enumerate(angles) if mask>>j&1]
    assert (b in holes)==bool(forced)
    # Allow either orientation. A shared slot must vanish in both at a hole.
    other = (F(0),x,-y)
    assert (b in holes)==any(not dot(cols[j],other) for j,on in slots if on)
    big = (mult(1/cap,unit(0)),mult(1/cap,w))
    words = [mult(cap,r) for r in book]
    z = (cap,cap)
    small = []
    for j,on in slots:
        if on:
            a = book[j][1]
            a = max(abs(a),1/cap**2)*(-1 if a<0 else 1)
            words[j] = (F(0),a*cap)
            u = ((-1/(cap*a),1/cap,F(0)),(1/(cap*a),F(0),F(0)))
        else:
            u = ((1/cap,F(0),F(0)),(-1/cap,1/cap,F(0)))
        small.append(u)
        assert decode(u,words[j])==unit(0) and decode(u,z)==unit(1)
    private2 = ((F(0),cap*x),z)
    for vector in [*words,*private2,*big,*(v for u in small for v in u)]:
        assert max(map(abs,vector))<=cap
    first = sum(distance(f,decode(big,v)) for f,v in zip(cols,words,strict=True))/(2*n)
    second = distance(unit(1),decode(big,private2[0]))/2
    lower = (2*t+1-2*b)/(2*n)
    gap = first-lower
    near = min([abs(b-h) for h in holes],default=F(1))
    assert second==b and 0<=gap<=F(t,n)*max(0,1/cap**2-2*near)**2
    assert gap==sum(distance(a,mult(cap,r)) for a,r in zip(words,book,strict=True))/(2*n*cap**2)
    if forced:
        assert gap>=1/(2*n*cap**4)
    return bool(forced),gap==0


def run():
    angles = [pair(F(j,7)) for j in range(1,5)]
    t = len(angles)
    grid = sorted({pair(F(j,7)) for j in range(8)} | {(s,c) for c,s in angles},key=lambda xy:xy[1])
    masks = range(1<<t)
    calls = holes = equal = 0
    common,_ = schedule(angles,0)
    for mask in masks:
        data,slots = schedule(angles,mask)
        assert sorted(data)==sorted(common) and len(slots)==2*t
        assert all(dot(f,f)==1 for f in data)
        gram = [[dot(x,y) for x in zip(*data)] for y in zip(*data)]
        assert gram==[[2*t+2,0,0],[0,2*t,0],[0,0,2*t+1]]
        for angle,cap in product(grid,map(F,(1,2,3,10,100))):
            missing,tight = test(angle,angles,mask,cap)
            if cap==100:
                assert tight!=missing
            calls += 1
            holes += missing
            equal += tight
    assert holes==5*t*(1<<(t-1))
    print("fixed first-target multiset and Gram, masks",len(masks))
    print("cap schedules",calls,"at missing budgets",holes,"achieving the free value",equal)
    print("tested budgets",*[str(y*y/2) for _,y in grid])


if __name__=="__main__":
    run()
