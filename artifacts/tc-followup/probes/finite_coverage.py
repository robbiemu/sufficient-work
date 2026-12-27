"""Exact checks for the adaptive precision example and the numerical upper bound."""
from math import comb
from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict
from decimal import Decimal, localcontext
from same_function import tail, exactly, D, delta


def display(x):
    with localcontext() as c:
        c.prec = 8
        return f"{Decimal(x.numerator)/Decimal(x.denominator):.6E}"


def margins():
    # All candidate completions and shear bounds in same_function.py are unchanged.
    u = F(1, 2**24)
    guard = (1-u)**(-220)
    J = 65536
    assert F(J,J-1) > guard
    a = [2*i+delta*(i<=16) for i in range(1,65)]
    head = sorted(F(x*x,x*x+delta*delta) for x in a)
    assert min(y/x for x,y in zip(head,head[1:])) > guard**2
    q = tail(5*2**18-5,21)
    assert sum(x*x for x in [1,2,1024,*q]) == 9*2**18
    assert all(exactly(x/1024) for x in q)
    S = 2**40
    assert D==2**22 and D*2**18==S
    assert max(a)*2**8+3*J < 2**24
    for j in range(1,J+1):
        v = [3*j,*tail(2**36-9*j*j,36)]
        assert sum(x*x for x in v)==2**36
        assert exactly(2*j/S) and all(exactly(x/S) and exactly(64*x/S) for x in v)
    nz = 2 + 1 + len(v) + 1 + 34 + 2 + 1
    assert max(nz,3+len(q))<=100
    print("scores, variable block width, query pad, norm term cap",J,len(v),len(q),nz)


def constants(k,n,b):
    t0 = b-k
    gamma = F(n,n-t0+k-1)
    assert 2*k<=b<k+n and k*gamma<=n
    for s in range(k):
        t = b-s
        if t>n:
            continue
        j = k-s
        a, c = 1-s*gamma/n, 1-F(t,n)
        assert a>=gamma*(c+F(j,n))
        if s==0:
            assert k*gamma/n <= 1-c*gamma
        # Worst allowed ratios of the prior, including the first few steps.
        for d in range(1,30):
            p = gamma**d*c**(d-1)
            p += j*gamma/n*sum(gamma**i*a**(d-i-1)*c**(i-1) for i in range(1,d))
            assert p<=gamma*a**(d-1)
    return gamma


def draws(size, stop, rate, excluded, reserve):
    # Brute force the labelled clocks observed on the finite interval.
    start = tuple(reserve)
    z = {start:F(1)}
    for pos in stop:
        nxt = defaultdict(F)
        for x,p in z.items():
            for mark in range(-1,size):
                a = 1-size*rate if mark==-1 else rate
                y = list(x)
                if mark!=-1 and mark!=excluded and x[mark]==reserve[mark]:
                    y[mark] = pos
                nxt[tuple(y)] += p*a
        z = nxt
    assert sum(z.values())==1
    return z


def toy(k,n,b,L):
    # A special bad panel at theta=0 pays for the whole lower boundary.
    gamma = constants(k,n,b)
    P,B = defaultdict(F),defaultdict(F)
    I = list(range(2*L+1,2*L+k+1))
    O = list(range(-n,-1))+[0]
    extra = (1-1/gamma)*gamma**(-L)
    for i in range(k):
        for iv,ip in draws(k,range(1,2*L,2),gamma/n,i,I).items():
            x = list(iv+tuple(O))
            x[i] = -1
            assert sorted(x,reverse=True)[k-1:k+1]==[0,-1]
            B[tuple(x)] += extra*ip/k
    for theta in range(1,L+1):
        mass = (1-1/gamma)*gamma**(theta-L)
        outs = draws(n,range(2*theta-2,0,-2),F(1,n),None,O)
        for i in range(k):
            ins = draws(k,range(2*theta+1,2*L,2),gamma/n,i,I)
            for (iv,ip),(ov,op) in product(ins.items(),outs.items()):
                x = list(iv+ov)
                x[i] = 2*theta-1
                assert min(x[:k])>max(x[k:])
                P[tuple(x)] += mass*ip*op/k
                for o in range(n):
                    y = x.copy()
                    y[k+o] = 2*theta
                    assert sorted(y,reverse=True)[k-1:k+1]==[2*theta,2*theta-1]
                    B[tuple(y)] += mass*ip*op/(k*n)
    assert sum(P.values())==sum(B.values())-extra==1-gamma**(-L)
    q = 1-F(b-k,n)
    count = 0
    for ids in combinations(range(k+n),b):
        def seen(xx):
            rows = defaultdict(F)
            for x,p in xx.items():
                rows[tuple(x[i] for i in ids)] += p
            return rows
        p,r = seen(P),seen(B)
        assert all(r[z]>=q*v for z,v in p.items())
        count += len(p)
    print("toy k n b L and labelled marginal histories",k,n,b,L,count)


def policy():
    # Prefix contains 15 I's and 16 O's. Adjacent levels are the worst.
    r = F(45,44)
    a = sum(comb(47-d,15)*r**d for d in range(1,33))/comb(47,16)
    assert sum(comb(47-d,15) for d in range(1,33))==comb(47,16)
    assert 15*a>16
    print("adaptive base and worst gap factor",r,display(a))
    for levels in (76,1064,65536):
        saving = (15*a-16)*r**(1-levels)/768
        assert 0<saving<F(1,100)
        q = F(2,3)
        gain = F(1,20)*saving/(q*(q-saving))
        print("alphabet and guaranteed positive gain",levels,display(gain))


if __name__=="__main__":
    assert __debug__
    margins()
    toy(2,4,4,4)
    toy(2,4,5,3)
    toy(3,4,6,3)
    policy()
    for b in (32,33,47,48,61,62,63):
        g = constants(16,48,b)
        for L in ([5,499,32735] if b==32 else [32735]):
            e = g**(-L)
            diff = e*(1-1/g)/(1-e)*F(48,20*(64-b))
            print("b, prior ratio, steps, additive upper error",b,g,L,display(diff))
            if b==32 and L==32735:
                assert 10**298 * diff<1
