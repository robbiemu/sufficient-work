"""Exact checks for the 64-row simplex example and fourth-power coefficients."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod

ONE = F(1)
RHO = F(4, 5)


def dot(x, y):
    return sum(a*b for a,b in zip(x, y, strict=True))


def case(t, d):
    p = 6-48*t
    rows = [(t,t,t)]*15+[(-t,0,0)]*47+[(p,t,0),(p,0,t)]
    q = (1,1,2)
    cuts, updates = [], []
    for m in (2,3):
        def score(i):
            g = rows[i][:m]
            r2 = int(m==3 and i>=62)
            n = dot(g,q[:m])
            return n*abs(n)/(dot(q[:m],q[:m])*(dot(g,g)+r2))
        ranking = sorted(range(64), key=score, reverse=True)
        cuts.append(set(ranking[:16]))
        assert score(ranking[15])>score(ranking[16])
        w = [int(i in cuts[-1])-F(1,4) for i in range(64)]
        updates.append((*[dot(w,col) for col in zip(*rows, strict=True)], *w[-2:]))
    assert cuts == [set(range(15))|{i} for i in (62,63)]

    def cosine(s):
        def gram(a,b):
            return dot(a,b)+s*(a[-1]*b[-2]+a[-2]*b[-1])
        x,y = [gram(w,w) for w in updates]
        z = gram(*updates)
        assert x==y==(3-t)**2+265*t*t+(10-6*s)*F(1,16)>0
        assert z==(3-t)**2+264*t*t+(-6+10*s)*F(1,16)
        a = 1-F(8,37)*(6*t-261*t*t)
        assert z-RHO*x==F(37,40)*(s+a)
        return z/x,2*(z-RHO*x)

    pred,mu = cosine(0)
    bad,low = cosine(-1)
    pos,high = cosine(ONE/d)
    risk = ONE/(d+1)
    assert risk*low+(1-risk)*high==mu
    assert bad<RHO<pred<pos
    bound = (mu-low)**2/((mu-low)**2+d*mu**2)
    assert risk<bound
    return tuple(round(float(x),10) for x in (pred,bad,risk,bound,risk/bound))


def walks(n):
    vertices = range(n)
    edges = list(combinations(vertices,2))
    weight = {e:F((e[0]+1)*(e[1]+2)+1,7) for e in edges}

    def w(i,j):
        return weight.get(tuple(sorted((i,j))),0)
    s = sum(x*x for x in weight.values())
    h = sum(x**4 for x in weight.values())
    l = sum(weight[e]**2*weight[f]**2 for e,f in combinations(edges,2) if set(e)&set(f))
    t = sum(w(i,j)**2*w(i,k)*w(j,k) for i,j,k in permutations(vertices,3) if i<j)
    c = sum(w(i,j)*w(j,k)*w(k,b)*w(b,i) for i,j,k,b in permutations(vertices,4))/F(8)
    tr = sum(w(i,j)*w(j,k)*w(k,b)*w(b,i) for i,j,k,b in product(vertices,repeat=4))
    assert 2*h+4*l+8*c==tr<=4*s*s and t<=l
    mass = 0
    types = Counter()
    for es in combinations_with_replacement(edges,4):
        degree = Counter(i for e in es for i in e)
        if min(degree.values())==1:
            continue
        coeff = 24//prod(factorial(m) for m in Counter(es).values())
        types[coeff] += 1
        mass += coeff*prod(weight[e] for e in es)
    assert set(types) <= {1,6,12,24}
    assert mass==h+3*(s*s-h)+12*t+24*c<=15*s*s-8*h
    return sorted(types.items())


def sharp(k,d,t):
    assert d%2==1 and k>1
    kappa = F(2)
    r = (F(d)**k+F(d)**(1-k))/(d+1)
    eta = (kappa-1)/(r-1)
    assert 0<eta<1
    # First coordinate is a fixed simplex vertex. Pairs (probability, squared dot).
    mix = [(eta/(d+1),ONE),(d*eta/(d+1),ONE/(d*d)),(1-eta,ONE/d)]
    assert sum(p*s2 for p,s2 in mix)==ONE/d
    assert sum(p*(d*s2)**k for p,s2 in mix)==kappa
    a = 1-F(8,37)*(6*t-261*t*t)
    assert 1>a>0 and a*a>ONE/d
    fail = mix[0][0]
    u = d*a*a
    bound = (kappa-1)/(u**k-k*u+k-1)
    assert 0<fail<bound
    if k==2:
        assert fail<=(kappa-1)/((u-1)**2+kappa-1)<bound
    return round(float(fail/bound),9)


if __name__=="__main__":
    assert __debug__
    for d in (1,2,64,1024):
        for den in (1000,10**9):
            print("case",d,den,case(F(1,den),d))
    for n in range(2,7):
        print("walks",n,walks(n))
    for k in (2,3,4,9):
        print("ratios",k,[sharp(k,d,F(1,d*d)) for d in (33,255,4095,65535)])
