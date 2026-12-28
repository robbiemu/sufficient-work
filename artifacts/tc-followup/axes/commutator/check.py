"""Rational Gram tests and exact coefficients of sqrt(2) - 1."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def matmul(A,B):
    return [[sum(a*b for a,b in zip(u,v,strict=True)) for v in zip(*B)] for u in A]


def block(d,e,t):
    # Eigenvalues d and e. Top line proportional to (1,t).
    return [[(d+e*t*t)/(1+t*t),(d-e)*t/(1+t*t)],
            [(d-e)*t/(1+t*t),(e+d*t*t)/(1+t*t)]]


def assemble(planes,tail):
    m=2*len(planes)+len(tail)
    H=[[F(0)]*m for _ in range(m)]
    for i,h in enumerate(planes):
        for j,row in enumerate(h):
            H[2*i+j][2*i:2*i+2]=row
    for j,x in enumerate(tail,start=2*len(planes)):
        H[j][j]=x
    return H


def spectra(H,J):
    a,b=matmul(H,J),matmul(J,H)
    k=[[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]
    g=matmul(list(zip(*k)),k)
    assert all(a==0 for i,row in enumerate(g) for j,a in enumerate(row) if i!=j)
    return sorted(g[i][i] for i in range(len(g)) if g[i][i])


def root(q):
    a=F(isqrt(q.numerator),isqrt(q.denominator))
    assert a*a==q
    return a


def penalty(H):
    # For the admissible aligned or rank-one tilted blocks, compute the
    # coefficient of beta from the decoded one-column supports.
    a,b=H[0]
    if not b:
        return 0
    assert a==abs(b)==H[1][1]
    s=root(2*a)
    # Probability mass of a nonzero in each of the two cells = s/sqrt(2).
    assert 2*a==s*s
    return s


def cases():
    p=2
    d1,d2=F(3,4),F(2,3)
    h1,h2=d1*d1,d2*d2
    tails=([F(1,9),F(1,16)],[F(1,4),F(1,9)])
    for a,b in product((F(0),F(1,16)),(F(0),F(1,9))):
        target=(h1-a)*(h2-b)/2
        found=set()
        for bits in product((0,1),repeat=p):
            for signs in product((-1,1),repeat=p):
                first=[block(h1,a,t*z) for t,z in zip(bits,signs)]
                second=[block(h2,b,(1-t)*z) for t,z in zip(bits,signs)]
                H=assemble(first,tails[0])
                J=assemble(second,tails[1])
                vals=spectra(H,J)
                assert vals==[target**2]*(2*p)
                if a and any(bits) or b and not all(bits):
                    continue
                u=sum(map(penalty,first))
                v=sum(map(penalty,second))
                assert d1*(h2-b)*u+d2*(h1-a)*v==sum(map(root,vals))
                found.add((str(u),str(v)))
        assert len(found)==(0 if a and b else (1 if a or b else 3))
        size=2*6*(6+4+4+2*int(bool(a))+2*int(bool(b)))
        print("least eigenvalues",str(a),str(b),"commutator singular value",target,
              "four times, fields in bits",size,"contact coefficients",sorted(found))
    for c in [F(1),F(4097,4096),F(4095,4096)]:
        H=assemble([block(h1,F(0),t) for t in (1,c)],tails[0])
        J=assemble([block(h2,F(0),0)]*2,tails[1])
        ratios=[root(a)*2/(h1*h2) for a in spectra(H,J)]
        assert ratios==[2*c/(1+c*c)]*2+[1]*2
        assert (min(ratios)==1)==(c==1)
        print("slope",c,"smaller normalized singular value",ratios[0])


def matching():
    # All axial, diagonal-line and zero columns in four output coordinates.
    # Run equality tests with unit active singular values via projectors.
    lines=[z for z in product((-1,0,1),repeat=4) if 0<sum(map(abs,z))<=2
           and next(v for v in z if v)==1]
    def proj(a):
        return [[F(i*j,sum(map(abs,a))) for i in a] for j in a]
    def combine(x,y):
        return [[a+b for a,b in zip(i,j)] for i,j in zip(x,y)]
    frames=[]
    for i,x in enumerate(lines):
        for y in lines[:i]:
            if sum(a*b for a,b in zip(x,y))==0:
                frames.append((combine(proj(x),proj(y)),sum(map(abs,x+y))-2))
    count=contacts=0
    for H,u in frames:
        for J,v in frames:
            A,B=matmul(H,J),matmul(J,H)
            K=[[a-b for a,b in zip(r,s)] for r,s in zip(A,B)]
            # A real four-dimensional skew matrix has two paired singular values.
            # ||K||_*^2 = 2 ||K||_F^2 + 8 |pf(K)|.
            pf=K[0][1]*K[2][3]-K[0][2]*K[1][3]+K[0][3]*K[1][2]
            price=2*sum(t*t for row in K for t in row)+8*abs(pf)
            if not price:
                continue
            count+=1
            assert price<=(u+v)**2
            if price==(u+v)**2:
                sv=spectra(H,J)
                assert sv==[F(1,4)]*(2*(u+v))
                contacts+=1
    print("rank two in four coordinates",len(frames),"frames",count,
          "noncommuting ordered pairs",contacts,"contacts")


if __name__=="__main__":
    assert __debug__
    cases()
    matching()
