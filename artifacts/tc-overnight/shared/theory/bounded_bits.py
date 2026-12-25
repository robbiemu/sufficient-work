"""Rational replays for bounded-bits.md. Uses only the Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

from scale_graph import analyze


def objective(M,t):
    return ((max(0,4-M*t)**2+128*t*t/(2+t*t))/4,8*t*t/(1+2*t*t))


def derivative(M,t):
    return M*(M*t-4)*(2+t*t)**2+256*t


def root(M,n):
    lo,hi = F(0), F(4,M)
    assert derivative(M,lo)<0<derivative(M,hi)
    for _ in range(n):
        mid = (lo+hi)/2
        if derivative(M,mid)>0:
            hi = mid
        else:
            lo = mid
    assert derivative(M,lo)<=0 and derivative(M,hi)>0 and hi-lo==F(4,M*2**n)
    return lo,hi


def field(weights, mapping, targets, M):
    """Optimize a private field independently on two fixed shared weights.

    The absolute private bound in the normalized coordinates is A^2=M.
    """
    z = [F(0),F(0)]
    for j in (0,1):
        rows = [(u,t) for u,i,t in zip(weights,mapping,targets,strict=True) if i==j]
        w = sum(u*u for u,_ in rows)
        if w:
            z[j] = min(F(M),sum(u*t for u,t in rows)/w)
    return sum((u*z[i]-t)**2 for u,i,t in zip(weights,mapping,targets,strict=True))/4


def one_bit():
    total = active = 0
    for A in (3,4,8,16):
        M = A*A
        lo,hi = root(M,45)
        print("cap",A,"root in millionths",int(lo*10**6),int(hi*10**6)+1)
        for t in [F(i,32) for i in range(33)]+[lo,hi]:
            best = False
            first,second = objective(M,t)
            for z,l,h,v,c,w,r,s in product(range(2),repeat=8):
                total += 1
                weights = tuple((t,F(1))[j] for j in (z,l,h,h))
                d2 = field(weights,(w,w,r,s),(0,0,4,8),M)
                d1 = field(weights,(v,c,v,v),(0,4,8,8),M)
                if d2<2:
                    active += 1
                    assert z==l==0 and h==1 and r!=s
                    assert d1>=first and d2>=second
                if d2==second and d1==first:
                    best = True
            if second<2:
                assert best
            if t<=F(4,M):
                u = t*A
                vb,vc = 16/((2+t*t)*A),F(A)
                wx,wy = 4/((1+2*t*t)*A),F(8,A)
                assert max(u,vb,vc,wx,wy)<=A
                assert ((u*vb)**2+(u*vc-4)**2+2*(A*vb-8)**2)/4==first
                assert (2*(u*wx)**2+(A*wx-4)**2+(A*wy-8)**2)/4==second
        assert field((F(0),F(1),F(1),F(1)), (0,1,0,0), (0,4,8,8), M)==0
        assert field((F(0),F(1),F(1),F(1)), (0,0,0,1), (0,0,4,8), M)==2
    assert objective(16,F(1,8))==(F(161,129),F(4,33)) and derivative(16,F(1,8))<0
    print("local table evaluations",total,"second below two",active)


def partitions(n,k,prefix=(),used=0):
    """All index strings modulo permutations of the k names."""
    if len(prefix)==n:
        yield prefix
    else:
        for i in range(min(used+1,k)):
            yield from partitions(n,k,prefix+(i,),max(used,i+1))


def family(m,n,q):
    base = 2*q+1
    aa = [4*base**i for i in range(m)]
    bb = [q*base**j for j in range(n)]
    c,a = 2*bb[-1],aa[-1]
    targets = [(0,0),(c,0)]+[(u*b,u*l) for u,b,l in product(aa,bb,range(1,q+1))]
    N = len(targets)
    assert len(set(targets))==N==2+m*n*q
    mass = F(1,N)
    wanted = Counter((mass*(c*a*b)**2,mass*(c*a)**2*(r*r+s*s))
                     for b,r,s in product(bb,range(1,q+1),range(1,q+1)))
    leading = Counter()
    count = 0
    for maps in product(*(partitions(N,k) for k in (m+1,n+1,q))):
        count += 1
        rows = list(zip(*maps,strict=True))
        # A high/low state cannot share its predicted second pair with a
        # different second target. Early pruning only uses this conflict.
        second = {(i,l):t for (i,j,l),(_,t) in zip(rows,targets,strict=True)}
        if len(set(second.values())) < m*q+1:
            continue
        info = analyze([(mass,ids,z) for ids,z in zip(rows,targets,strict=True)])
        if "failure" not in info:
            assert info["height"]==1
            leading[info["leading"]] += 1
    assert leading==wanted
    print((m,n,q),"joint orbits",count,"passing",leading.total(),
          "least",*(str(v) for v in min(leading)))
    for A in (a*c,2*a*c):
        for d in (F(0), F(1), F(c,2), F(c)):
            u = d/A
            x = tuple(F(A*r,a) for r in aa)
            v = tuple(F(a*b,A) for b in bb)
            w = tuple(F(a*l,A) for l in range(1,q+1))
            assert max(u,*x,*v,*w)<=A
            decoded = [(u*v[0],u*w[0]),(u*A,u*w[0])]+[
                (i*j,i*l) for i,j,l in product(x,v,w)]
            f,g = [sum(mass*(y[t]-z[t])**2 for y,z in zip(decoded,targets,strict=True))
                   for t in (0,1)]
            assert f==mass*((c-d)**2+(d*a*bb[0])**2/A**4)
            assert g==mass*2*(d*a)**2/A**4


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    one_bit()
    for m,n,q in ((1,1,1),(1,1,2),(1,1,3),(1,2,1),(2,1,1),(2,2,1),(2,1,2),(1,2,2)):
        family(m,n,q)
