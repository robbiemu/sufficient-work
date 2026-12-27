"""Small exact tests, using the law only for construction."""
from fractions import Fraction as F
from itertools import product,combinations
from math import ceil,floor

from law import rounds,states,column,number

if not __debug__:
    raise RuntimeError("checks need assertions")


def inner(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def norm(y):
    return inner(y,y)


def phi(y):
    return abs(y)-y*y


def check(x,cols,verbose=False):
    x=tuple(map(F,x))
    cols=list(map(lambda v:tuple(map(F,v)),cols))
    atoms=rounds(x,cols)
    assert all(m>0 for u,V,m in atoms) and sum(m for u,V,m in atoms)==1
    assert len(atoms)<=(1<<len(x))*(1+2*len(x)*len(cols))
    def mean(pairs,t):
        assert all(type(v) is int and floor(t)<=v<=ceil(t) for v,m in pairs)
        assert sum((m.scale(v) for v,m in pairs),number(0))==t
        return sum((m.scale((v-t)**2) for v,m in pairs),number(0))

    for i,t in enumerate(x):
        mean([(u[i],m) for u,V,m in atoms],t)
    scores=[]
    for j,col in enumerate(cols):
        cost=number(0)
        for i,t in enumerate(col):
            cost+=mean([(V[j][i],m) for u,V,m in atoms],t)
        s=inner(x,col)
        cost+=mean([(inner(u,V[j]),m) for u,V,m in atoms],s)
        score=sum(map(phi,col))+phi(s)
        assert cost==score
        scores.append(score)
    if verbose:
        print("example atoms",len(atoms),"costs",list(map(str,scores)))
        for u,v,m in atoms:
            assert set(m.v)=={1}
            print(" ",u,v,m.v[1])
    return len(cols),len(atoms),int(any(len(t.v)>1 or set(t.v)!={1} for _,_,t in atoms))


def demo():
    x=(F(1,7),F(7,17))
    a,b=x
    y=(F(49,53),F(-17,53))
    z=(F(1,3),F(2,3))
    assert inner(x,y)==0 and inner(x,z)==F(115,357)
    assert norm(y)==F(2690,2809)
    assert norm(z)+inner(x,z)**2<1
    assert check(x,[y,z],True)==(2,9,0)
    gap=2*(a+y[0]-1-a*b)
    assert gap==F(108,6307)
    # Attaining law for the independence restriction on the two shared bits.
    # On active coordinates, select both labels when both bits occur.
    # Add mass g in each one-bit state and finish the residuals when inactive.
    g=gap/2
    j=a*b+g
    rem=(y[0]-j,-y[1]-j)
    assert 0<=rem[0]<=1-a and 0<=rem[1]<=1-b
    mean=loss=F(0)
    vv=[F(0)]*2
    for u in product((0,1),repeat=2):
        p=(a if u[0] else 1-a)*(b if u[1] else 1-b)
        active=1 if sum(u)==2 else g/p if sum(u)==1 else 0
        assert 0<=active<=1
        probs=[active if t else rem[i]/(1-x[i]) for i,t in enumerate(u)]
        for v in product((0,1),repeat=2):
            mass=p
            for bit,h in zip(v,probs):
                mass*=h if bit else 1-h
            d=u[0]*v[0]-u[1]*v[1]
            mean+=mass*d
            loss+=mass*d*d
            for i in range(2):
                vv[i]+=mass*v[i]
    assert vv==[y[0],-y[1]] and mean==0 and loss==gap
    print("independent shared-bit excess",gap,"bits",2*2*(3+2))


def grid():
    choices=[F(a,4) for a in range(-4,5)]
    fits=atoms=radicals=0
    for x in product([F(a,4) for a in range(5)],repeat=2):
        ys=[y for y in product(choices,repeat=2) if norm(y)+inner(x,y)**2<=1]
        n,m,r=check(x,ys)
        fits+=n
        atoms+=m
        radicals+=r
    print("25 quarter-grid rows, compatible columns",fits,"atoms",atoms,"radical laws",radicals)
    for x in [(F(-2,5),F(-1,5),F(4,5)),(0,-1,F(-3,8),F(1,2)),
              (F(1,7),F(1,4),F(-2,3),F(3,5)),(1,1,1,1,1)]:
        pool=[tuple(F(t,4) for t in w) for w in product((-1,1),repeat=len(x))]
        cols=[v for v in pool if norm(v)+inner(x,v)**2<=1]
        print("row",list(map(str,x)),"columns, atoms, radicals",check(x,cols))
    for x,col in [((1,),((1,),)),((F(1,3),),((0.5,),)),((1,2),((0,0),))]:
        try:
            rounds(x,col)
            raise AssertionError("expected refusal")
        except ValueError:
            pass


def boundary():
    # Outside the norm condition the specified shared law can fail.
    for j in (3,7,128,2**16):
        x=(F(1,j),F(1,2))
        y=(F(1),F(-2,j))
        assert inner(x,y)==0 and norm(y)==1+F(4,j*j)
        rows=states(x)
        assert any(w==(0,) and t>0 for w,t in rows)
        try:
            column(x,y,rows)
            raise AssertionError("unexpected realization")
        except ValueError as err:
            assert str(err)=="insufficient capacity for this law"
    print("outside norm failures through squared norm 1 + 1/1073741824")
    # Jointly overlapping omitted rows, even with norm strictly below one.
    H=((1,0),(0,1),(1,1),(1,-1))
    for s in (-1,1):
        y=(F(1,4),F(s,4))
        t=tuple(inner(h,y) for h in H)
        assert norm(t)==F(3,8)
        words=[v for v in product((0,1),(0,s))
               if all(floor(u)<=inner(h,v)<=ceil(u) for h,u in zip(H,t))]
        assert words==[(0,0)]
    print("two overlapping residual rows force only zero at these pivots")


def simplex():
    # Complete-graph edge columns span the sum-zero 4-space. The first ten
    # pivot rows are independent via task two.
    e=list(combinations(range(5),2))
    D=[[int(t==i)-int(t==j) for i,j in e] for t in range(5)]
    assert all(inner(x,y)==5*(i==j)-1 for i,x in enumerate(D) for j,y in enumerate(D))
    assert F(1,4)+F(5,128**2)<1 and F(100,16**2)<1
    n1=F(5)+F(20,128)-F(10,4)-F(20,128**2)
    n2=sum(F(i,16)-F(i*i,256) for i in range(1,11))
    assert (n1,n2)==(F(10875,4096),F(495,256))
    # Non-TU pivot orientations arise by a rational left rotation on two
    # coordinates. Rotate e_0 with e_14, leaving the other four bottom rows.
    # Normal magnitudes (3/5,1,1,1,1,4/5) after choosing e_13 as omitted.
    # Only those five pivots with nonzero coefficients need dependent laws.
    row=(F(3,5),F(-4,5),F(-1),F(-1),F(-1))
    cols=[]
    for i,j in e:
        f=lambda k:F((i==k)-(j==k),128)
        t=F((i,j)==e[0],2)
        a=F(4,5)*t-F(3,5)*f(4)
        b=F(3,5)*t+F(4,5)*f(4)
        v=(a,b,f(0),f(1),f(2))
        cols.append(v)
        assert inner(row,v)==f(3)
    cols[0:0]=[(F(1,20),F(3,80),0,0,0)]+[(F(0),)*5]*9
    # The remaining nine pivot coordinates round separately as identity rows.
    print("simplex rank 14 bits",2*14*(15+20),"floor pair",str(n1),str(n2))
    print("rotated simplex core, columns, atoms, radicals",check(row,cols))


if __name__=="__main__":
    demo()
    grid()
    boundary()
    simplex()
