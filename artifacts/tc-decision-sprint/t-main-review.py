"""Independent exact-rational review of tc-selection-conditions.md, SHA-256
274a647547806771b97c107606fc43a13b870d418ac1b8f59d00f1a63f9c1f57.

Callable without repository imports. Every logit vector is shifted by +5.
For x in [0,11], the positive Taylor tail after n=55 is bounded by
term56 / (1-x/57). Round both mass endpoints out on a 2^-65 grid.
The two panels use separately normalized probability residuals. The
exhaustive families use the expanded numerator and positive denominator.
"""
if not __debug__:
    raise RuntimeError("requires Python assertions")
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
from math import floor,ceil
C = 16
M = 2 + F(floor(8*(F(1,2)+F(1,8))),4)
assert M == F(13,4)
I = range(C)
t = 15
blocks=({0,1},{1,2})
scale = 2**65
@lru_cache(None)
def ep(x):
    x += 5
    assert 0 <= x <= 11
    tot = term = F(1)
    for k in range(1,56):
        term *= F(x,k)
        tot += term
    major = term * F(x,56) / (1 - F(x,57))
    return floor(tot*scale),ceil((tot+major)*scale)
def dist(z):
    a = tuple(ep(w) for w in z)
    return tuple((F(p,sum(q for _,q in a)),F(q,sum(p for p,_ in a))) for p,q in a)
def residual(dist,label):
    return tuple((p-(i==label),q-(i==label)) for i,(p,q) in enumerate(dist))
def score(px, pv, y, t, h):
    pairs = [[h*l*r for l,r in product(ii,jj)] for ii,jj in zip(residual(px,y),residual(pv,t),strict=True)]
    return sum(min(p) for p in pairs), sum(max(p) for p in pairs)
def candidate(z):
    return dist([M*(i<3)-F(i,64*C)+z*(1-2*(i<2)) for i in I])
vs = [dist([M*(i in ids)-F(i,64*C) for i in I]) for ids in blocks]
cases = list(product(range(C), (F(-1, 4), 0, F(1, 4)), (-2, -1, 0))) + [(2,2,0)]
different = [(i//9,F(2*i-143,572),(i%3)-2) for i in range(144)]+[(2,2,0)]
def verify(cases):
    count = Counter()
    worst = C*3
    for y,z,r in cases:
        H=r+1
        for j,pv in enumerate(vs):
            l,u=score(candidate(z),pv,y,t,H)
            if H==0:
                assert l==u==0
                count['tie']+=1
            else:
                assert l > F(1,512*C) or u < 0
                count['accept' if l>0 else 'reject']+=1
                if abs(z)<=F(1,4):
                    assert (l>0) == ((y in blocks[j])==(H<0))
                    assert l>F(abs(H),400*C) or u<-F(abs(H),400*C)
                    worst=min(worst,max(l,-u)*C/abs(H))
                elif y==2 and z==2:
                    assert u<0
                    print('outside score query',j+1,float(l),float(u))
    assert count == Counter(accept=96, reject=98, tie=96)
    print(dict(count),'minimum normalized inside C·|S|/|H|',float(worst))
verify(cases)
verify(different)
def direct_numerators(X,Y,t):
    xl,xu = [sum(z[j] for z in X) for j in range(2)]
    yl,yu = [sum(z[j] for z in Y) for j in range(2)]
    lower = sum(a[0]*b[0] for a,b in zip(X,Y))-X[t][1]*yu
    upper = sum(a[1]*b[1] for a,b in zip(X,Y))-X[t][0]*yl
    return [(lower-y[1]*xu+(i==t)*xl*yl,upper-y[0]*xl+(i==t)*xu*yu) for i,y in enumerate(Y)], (xl*yl,xu*yu)
def check_states():
    high = [ep(M-F(i,64*C)) for i in I]
    low = [ep(-F(i,64*C)) for i in I]
    @lru_cache(None)
    def masses(ids):
        return [high[i] if i in ids else low[i] for i in I]
    count = 0
    outputs=set()
    subsets = tuple(map(frozenset,combinations(range(t),2)))
    assert len(subsets)==105
    for A,B in product(subsets,repeat=2):
        X=masses(A|B)
        masks=[]
        for J in (A,B):
            Y=masses(J)
            pairs,den = direct_numerators(X,Y,t)
            mask=0
            for i,(l,u) in enumerate(pairs):
                if i in J:
                    assert -400*C*u > den[1]
                    mask |= 1<<i
                else:
                    assert 400*C*l > den[1]
                count+=1
            masks.append(mask)
        outputs.add(tuple(masks))
    assert len(outputs)==105**2
    print('all C=16, m=2, Q=2 outputs at x=c',len(outputs),'distinct of',105**2,'fixed bits',(len(outputs)-1).bit_length(),'number of signs and margins verified',count)
check_states()
def check_flags():
    n=4
    classes=range(n)
    order = [1,2,3]
    t=0
    counts=Counter()
    witness={}
    totals=Counter()
    for anchor in product((0,4),repeat=n):
        P=tuple(map(ep,anchor))
        all_x=[[ep(a+z) for a,z in zip(anchor,deviation)] for deviation in product((-F(1,4),F(1,4)),repeat=n)]
        for v in product((-4,0,4),repeat=n):
            R=tuple(map(ep,v))
            ordered=sorted(order,key=lambda i:(-v[i],i))
            r=[(-sum(p[1] for p in R[1:]),-sum(p[0] for p in R[1:])),*R[1:]]
            def charges(s):
                A0=A1=B0=B1=0
                for p,ri in zip(P,r):
                    A0+=p[0]*max(ri[0]-s[1],0)
                    A1+=p[1]*max(ri[1]-s[0],0)
                    B0+=p[0]*max(s[0]-ri[1],0)
                    B1+=p[1]*max(s[1]-ri[0],0)
                return A0-2*B1,B0-2*A1
            tests=[]
            for m in (1,2):
                lx,hx=ordered[m],ordered[m-1]
                lo,hi=charges(r[lx])[0],charges(r[hx])[1]
                passes=(lo>0,hi>0)
                counts[passes]+=1
                if v[lx]==v[hx]:
                    totals['boundary tie tables']+=1
                    assert not all(passes)
                tests.append((ordered[:m],lo,hi))
                witness.setdefault(passes,(anchor,v,m))
            for X in all_x:
                numerators,den=direct_numerators(X,R,t)
                for J,lo,hi in tests:
                    for y,(l,u) in enumerate(numerators):
                        passed=hi>0 if y in J else lo>0
                        if not passed: continue
                        totals['unscaled certificates']+=1
                        assert u<0 if y in J else l>0
                        if lo>0 and hi>0:
                            totals['both-flag margins']+=1
                            g=min(lo,hi)
                            assert 2*sum(p[1] for p in P)*sum(q[1] for q in R) * max(l,-u) >= g*den[1]
                        for h in (-3,0,1):
                            pred=h<0 if y in J else h>0
                            if pred:
                                assert min(h*l,h*u)>0
                            else:
                                assert max(h*l,h*u)<=0
                            totals['signed strict comparisons']+=1
    assert sum(counts.values()) == 2592 and len(counts) == 4
    assert totals['signed strict comparisons'] == 196992
    assert totals['boundary tie tables'] == 1152
    print('independent flag checks', counts,totals,witness)
check_flags()
