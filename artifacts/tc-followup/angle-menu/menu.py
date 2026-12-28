"""Minimum message alphabet when earlier depth norms come for free."""
from functools import cache
from math import comb
from scale import ONE,C,D,E,less,Scale


def frontier(options):
    result=[]
    for size,amount in sorted(options.items()):
        if not result or amount>result[-1][1]:
            result.append((size,amount))
    return result


@cache
def tables(r):
    """Threshold maps for each current cell, r future observations."""
    if not r:
        return [[(ONE,1)] for _ in E]
    previous=tables(r-1)
    result=[]
    opt={}
    for j in range(len(E)):
        # Repeating the same prefix permits at least the previous answer.
        for x,n in previous[j]:
            opt[x]=max(n,opt.get(x,0))
        for i in range(j):
            middle=sum(previous[t][-1][1] for t in range(i+1,j))
            gap=C[i+1]*E[j]
            for a,m in previous[i]:
                first=a*gap
                for b,n in previous[j]:
                    x=first*b
                    opt[x]=max(m+middle+n,opt.get(x,0))
        choices=frontier(opt)
        opt=dict(choices)
        result.append([(x,n) for x,n in choices if D[j] is None or x<D[j]])
    return result


def capacity(layers):
    return sum(v[-1][1] for v in tables(layers-1))


def width(n):
    return (n-1).bit_length()


def lt(p,q):
    return p is not None and (q is None or less(*p,*q))


def present(lo,hi,size):
    return hi is None or less(lo[0],lo[1]*size,*hi)


def count(front,lo,hi):
    if hi is None:
        return front[-1][1]
    a,b=0,len(front)
    while a<b:
        k=(a+b)//2
        if present(lo,hi,front[k][0]):
            a=k+1
        else:
            b=k
    return front[a-1][1] if a else 0


def parts(r,d,lo,hi):
    for j,row in enumerate(tables(r)):
        x=(d,E[j])
        y=(d,E[j+1]) if j+1<len(E) else None
        if lo is not None and lt(x,lo):
            x=lo
        if lt(hi,y):
            y=hi
        if lt(x,y):
            n=count(row,x,y)
            assert n>0
            yield j,x,y,n


def encode(norms,total):
    """All squared norms must be positive Python integers in one scale."""
    if not norms or type(total) is not int or any(type(x) is not int for x in norms):
        raise ValueError('expected integer norms')
    if norms[0]<=0 or any(a>b for a,b in zip(norms,norms[1:])) or norms[-1]>total:
        raise ValueError('inconsistent norms')
    lo=hi=None
    index=0
    budget=capacity(len(norms))
    for t,d in enumerate(norms):
        choices=list(parts(len(norms)-1-t,d,lo,hi))
        assert sum(a[3] for a in choices)<=budget
        for j,x,y,n in choices:
            if lt((total,ONE),y):
                assert not lt((total,ONE),x)
                lo,hi,budget=x,y,n
                break
            index+=n
        else:
            raise ValueError('inconsistent total')
    assert index<capacity(len(norms)) and budget==1
    return index


def decode(layers,stream,index):
    """Yield each bin as soon as its norm arrives, without reading ahead."""
    if (type(layers) is not int or layers<1 or type(index) is not int
            or not 0<=index<capacity(layers)):
        raise ValueError('invalid index')
    lo=hi=None
    last=0
    for t,d in enumerate(stream):
        if type(d) is not int or t>=layers or d<=0 or d<last:
            raise ValueError('invalid norm stream')
        last=d
        for j,x,y,n in parts(layers-1-t,d,lo,hi):
            if index<n:
                lo,hi=x,y
                yield j
                break
            index-=n
        else:
            raise ValueError('inconsistent index')


if __name__=='__main__':
    assert __debug__
    print('depths | capacities by initial bin | sum bits | monotone bits | separate bits')
    for l in range(1,13):
        n=capacity(l)
        k=comb(l+7,7)
        print(l,'|',*(v[-1][1] for v in tables(l-1)),'|',n,width(n),'|',k,width(k),'|',3*l)
        assert sum((8-i)*comb(l-1,i) for i in range(8))<=n<=k
    for l in (6,12):
        all_points=[p for r in range(l) for t in tables(r) for p in t]
        print(l,'levels, retained threshold-count pairs',len(all_points),
              'distinct thresholds',len(set(p[0] for p in all_points)))
    print('largest numerator or denominator bits',max(abs(v).bit_length()
            for t,n in all_points for v in (*t.n,t.d)))
