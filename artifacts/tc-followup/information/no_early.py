"""Finite fibers and a rational path through a regular cosine crossing."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product


def offsets(m,L,good):
    vals = range(0 if good else -1,L)
    for prefix in product(vals,repeat=m-1):
        yield prefix+(F(1 if good else -1,2)-sum(prefix),)


def passes(d):
    # Visible offsets +p,-p, ||p||=1, rho=4/5.
    # The hidden offsets a=b=(3,-m,0), with unit lengths.
    x,y = 3,-len(d)
    for u in d:
        t = F(5,24)*F(1,1024)*u
        c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
        assert s*s+c*c==1
        x += s
        y += c
    assert x*x+y*y!=9
    return x*x+y*y>9


def check(m,L):
    good = tuple(offsets(m,L,True))
    bad = tuple(offsets(m,L,False))
    assert len(set(good))==L**(m-1) and len(set(bad))==(L+1)**(m-1)
    assert all(passes(d) for d in good) and not any(passes(d) for d in bad)
    cells = Counter()
    def visit(rem,g,b):
        # Stopping in this cell is legal. Its selected bad offsets are inside the cell.
        cells[len(rem)] += 1
        omit = min(rem)
        images = {tuple(x-(i==omit) for i,x in enumerate(d)) for d in g}
        assert len(images)==len(g) and images.issubset(b)
        if len(rem)==1:
            return
        for i in rem:
            pos,neg = defaultdict(list),defaultdict(list)
            for d in g:
                pos[d[i]].append(d)
            for d in b:
                neg[d[i]].append(d)
            for x,part in pos.items():
                visit(rem-{i},part,neg[x])
    visit(set(range(m)),good,bad)
    print("rows",m,"L",L,"strict pass/fail",len(good),len(bad),
          "prefix cells",sum(cells.values()),"factor",F(len(bad),len(good)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    for m in (2,3,4,5):
        check(m,3)
    assert F(1,20)*F(100001,100000)**63<F(50032,10**6)
    print("64 rows, L=100000, ceiling below .050032")
