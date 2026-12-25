"""A width-one exact oracle for pricing.md. Rational lists and no numerical LP."""
from fractions import Fraction as Q
from itertools import pairwise, combinations, product
from random import Random


def intervals(seq):
    """One interior rational point in each open component of the real line."""
    a = sorted(set(seq))
    if not a:
        yield Q(0)
    else:
        yield a[0]-1
        for left, right in pairwise(a):
            yield (left+right)/Q(2)
        yield a[-1]+1


def cells(lines):
    """Each full-dimensional region has interior in a slab free of crossings."""
    vertical, oblique = set(), set()
    for a,b,c in lines:
        if b:
            oblique.add((-a/Q(b),-c/Q(b)))
        elif a:
            vertical.add(-c/Q(a))
    for (a,b),(c,d) in combinations(oblique,2):
        if a!=c:
            vertical.add((d-b)/(a-c))
    for x in intervals(vertical):
        for y in intervals(a*x+b for a,b in oblique):
            yield x,y


def energy(p,q,w,h,k,u,v):
    """Unexpanded loss plus unary costs, even for signed task weights."""
    return (sum(g[x] for g,x in zip(h,u))+sum(g[y] for g,y in zip(k,v))+
            sum(t*(x*y-a*b)**2 for a,x in zip(p,u) for b,y,t in zip(q,v,w)))


def oracle(p,q,w,h,k):
    """h,k are lists of maps from decoded word to unary cost."""
    assert len(p)==len(h)>0 and len(q)==len(w)==len(k)>0
    lines = []
    costs = []
    for b,t,price in zip(q,w,k):
        part = {v:(t*v*v,-2*t*v*b,f) for v,f in price.items()}
        costs.append(part)
        for first,second in combinations(part.values(),2):
            lines.append(tuple(x-y for x,y in zip(first,second)))
    choices = set()
    slabs = 0
    for x,y in cells(lines):
        slabs += 1
        choices.add(tuple(min((a*x+b*y+c,v) for v,(a,b,c) in cost.items())[1]
                          for cost in costs))
    assert len(choices)<=1+len(lines)*(len(lines)+1)//2
    best = None
    for v in sorted(choices):
        squares = sum(t*y*y for t,y in zip(w,v))
        cross = sum(t*y*b for t,y,b in zip(w,v,q))
        u = tuple(min((f+squares*x*x-2*cross*a*x,x) for x,f in g.items())[1]
                  for a,g in zip(p,h))
        score = energy(p,q,w,h,k,u,v)
        if best is None or score<best[0]:
            best = score,u,v
    return best,len(choices),slabs


def brute(p,q,w,h,k):
    return min(energy(p,q,w,h,k,u,v) for u in product(*h) for v in product(*k))


def check_cells():
    # Generic and degenerate arrangements including walls through an optimum.
    assert set(cells([]))=={(0,0)}
    test = [(0,0,1),(0,0,0),(0,1,0),(1,0,0),(1,0,0),
            (1,1,0),(2,2,0),(1,0,-2),(0,1,1)]
    seen = {tuple(a*x+b*y+c>0 for a,b,c in test) for x,y in cells(test)}
    assert len(seen)==13
    p = [Q(2),Q(1)]
    q = [Q(1)]
    # Input options tie at x=y=0, and the optimum forces U to be zero.
    best,n,_ = oracle(p,q,[1],[{0:0,1:100}]*2,[{0:0,1:0}])
    assert best[:2]==(5,(0,0)) and n==2
    rng = Random(94141)
    def price():
        return {Q(u,2):Q(rng.randint(-5,5),6)
                for u in rng.sample(range(-3,4),rng.randint(1,3))}
    maxima = 0
    for trial in range(72):
        p = [Q(rng.randint(-12,12),8) for _ in range(2+trial%2)]
        q = [Q(rng.randint(-12,12),8) for _ in range(3)]
        w = rng.choices([-2,-1,0,1,3],k=2)
        w.append(w[1])
        h = [price() for a in p]
        k = [price() for b in q]
        arg = p,q,w,h,k
        best,n,_ = oracle(*arg)
        assert best[0]==brute(*arg)
        maxima = max(maxima,n)
    print("72 signed exact comparisons, max choice count",maxima,
          "and",len(seen),"regions in degenerate test")


def law(means,events,objective):
    """Events defining one-bits, specified by a predicate constant between cuts."""
    cuts, bits = events
    results = [(b-a,bits(a)) for a,b in pairwise(sorted(set(cuts)))]
    assert all(len(row)==len(means) and set(row)<={0,1} for _,row in results)
    assert sum(d for d,_ in results)==1 and all(d>0 for d,_ in results)
    assert [sum(d*row[i] for d,row in results) for i in range(len(means))]==means
    return tuple(sum(d*f(row) for d,row in results) for f in objective)


def five():
    p, q = [Q(".9"),Q(".6")],[Q(".90"),Q(".95"),Q(".6")]
    x,y = [[2*a*b-1 for b in q[:2]] for a in p]
    z,r = 2*p[0]*q[2]-1,1-2*p[1]*q[2]
    def cost(row,task):
        js = (0,1) if task==0 else (2,)
        return sum((row[i]*row[j+2]-p[i]*q[j])**2 for i in range(2) for j in js)
    def point(t):
        cuts = [0,Q(".1"),Q(".05"),t,p[1]+t,Q(".4")+t,1]
        def bits(u):
            return tuple(int(b) for b in (u>=Q(".1"), t<=u<p[1]+t, u>=Q(".1"),
                                         u>=Q(".05"), not t<=u<Q(".4")+t))
        return law(p+q,(cuts,bits),(lambda v:cost(v,0),lambda v:cost(v,1)))
    vertices = [point(t) for t in (0,Q(".05"),Q(".1"))]
    for lam,delta in [(0,[0,0]),(1,[y[0],0]),(Q(11,4),y)]:
        w = [1,1,lam]
        c0 = sum(t*(a*b)**2 for a in p for b,t in zip(q,w))
        const = c0-lam*r+sum(delta)
        linear = [-sum(x),-sum(y)+lam*r,-delta[0],-delta[1],lam*(r-z)]
        price = [{0:0,1:-g} for g in linear]
        best,n,_ = oracle(p,q,w,price[:2],price[2:])
        assert best[0]==const
        lower = const+sum(a*b for a,b in zip(linear,p+q))
        assert min(a+lam*b for a,b in vertices)==lower
        assert sum(a+lam*b==lower for a,b in vertices)==1+(lam!=0)
        print("lambda",lam,"priced minimum including unary terms",const,
              "lower",lower,"tested input tuples",n)
    # Second-loss floor alone, using the same oracle with zero first price.
    w = [0,0,1]
    c0 = sum((a*q[-1])**2 for a in p)
    h = [{0:0,1:0},{0:0,1:-r}]
    k = [{0:0,1:0},{0:0,1:0},{0:0,1:z-r}]
    best,_,_ = oracle(p,q,w,h,k)
    assert best[0]==c0-r
    assert c0-r+p[1]*r+q[2]*(r-z)==vertices[0][1]
    print("attaining points (D1,D2)",vertices)


def large():
    p = [Q(".9")+Q(1,2**(8+i)) for i in range(1,65)]
    q = [Q(".66")+Q(i,1000) for i in range(24)]
    w = [2]*12+[3]*12
    h = [{0:0,1:0} for a in p]
    k = [{0:0,1:t*sum(2*a*b-1 for a in p)} for b,t in zip(q,w)]
    best,n,slabs = oracle(p,q,w,h,k)
    c0 = sum(t*(a*b)**2 for a in p for t,b in zip(w,q))
    assert best[0]==c0
    assert all(a>b and 2*a*b>1 for a in p for b in q)
    means = p+q
    def check(row):
        return energy(p,q,w,h,k,row[:len(p)],row[len(p):])
    assert law(means,([0]+means+[1],lambda u:[int(u<x) for x in means]),[check])==(c0,)
    print("64 rows, 24 columns, 2^88 tuples, interior samples",slabs,
          "distinct input choices",n)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    check_cells()
    five()
    large()
