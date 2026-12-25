"""Closed-form angle and rate examples, using rational trigonometric coordinates."""
from fractions import Fraction as F
from itertools import product,combinations


def unit(t):
    return (1-t*t)/(1+t*t),2*t/(1+t*t)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def wedge(a,b):
    return a[0]*b[1]-a[1]*b[0]


def near(a,b):
    return dot(a,b),abs(wedge(a,b))


def mul(a,b):
    x,y=a
    u,v=b
    return x*u-y*v,x*v+y*u


def test_budgets():
    x=unit(F(1,5))
    target=(F(3,5),F(4,5))
    pair=near(target,x)
    assert x == (F(12,13),F(5,13)) and pair == (F(56,65),F(33,65))
    assert (2-2*pair[0],2-2*x[0]) == (F(18,65),F(2,13))
    assert (pair[1]**2,x[1]**2) == (F(1089,4225),F(25,169))
    assert mul((pair[0],-pair[1]),target) == x
    print("split", "fixed",F(18,65),F(2,13),"free",F(1089,4225),F(25,169))
    directions = sorted({unit(F(i,n)) for n in range(1,10) for i in range(n+1)},
                        key=lambda p:p[1])
    probes=0
    for a,b in product(directions,repeat=2):
        sep=near(a,b)
        for z in directions:
            if z[1]>sep[1]:
                continue
            y=near(sep,z)
            assert mul(y,z)==sep
            # Recover matching representatives for both directions of rotation.
            if a[1]>=b[1]:
                c1=(y[0],-y[1])
                c2=mul(b,z)
            else:
                c1=y
                c2=mul(b,(z[0],-z[1]))
            assert dot(c1,c2)==a[0] and dot(c1,c1)==dot(c2,c2)==1
            assert abs(dot(c2,b))==z[0]
            assert c1[0] == y[0]
            probes+=1
    print("rational angle pairs and splits",probes)


def spacing(lst,v):
    return sorted(min((x-y)%v,(y-x)%v) for x,y in combinations(lst,2))


def design():
    examples = [[0,1],[0,1,3],[0,1,3,9],[0,1,4,14,16],[0,1,3,8,12,18]]
    for book in examples:
        m=len(book)
        v=m*(m-1)+1
        assert {(x-y)%v for x,y in product(book,repeat=2) if x!=y} == set(range(1,v))
        assert spacing(book,v) == list(range(1,v//2+1))
        print("one book",m,"modulus",v,"radius/pi",F(1,2*v))
    distinct=0
    for m,n,M in product(range(1,9),range(1,9),range(1,9)):
        terms = sorted(2*(i*n+j+s*m*n)+1 for i in range(m) for j in range(n) for s in range(M))
        assert terms == list(range(1,2*M*m*n,2))
        distinct += 1
    print("separate books, exact midpoint lists",distinct)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test_budgets()
    design()
