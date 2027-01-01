"""Check the two encodings and the sign tests on small Walsh examples."""
from itertools import product

def sign(x): return (-1)**x
def walsh(x,y): return sign((x & y).bit_count())
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def apply(A,x): return [dot(r,x) for r in A]
def cost(A,D,z):
    return sum((2 if 2*i<len(A) else 1)*(dot(row,z)**2+dot(row,[a*b for a,b in zip(z,D)])**2) for i,row in enumerate(A))
def check(A):
    t=len(A)
    assert all(len(row)==t and set(row)<={1,-1} for row in A)
    assert all(dot(u,v)==(i==j)*t for i,u in enumerate(A) for j,v in enumerate(A))

def run(n,a,b):
    P=[[walsh(i,j) for j in range(n)] for i in range(n)]
    Q=[[a[i]*b[j]*P[i][j] for j in range(n)] for i in range(n)]
    G=sum(dot(x,y) for x,y in zip(P,Q))
    assert G==sum(a)*sum(b)
    V=[[P[i][j]*Q[i][j] for j in range(n)] for i in range(n)]
    assert G==V[0][0]*sum(V[0])*sum(r[0] for r in V)
    A=[r+[s*x for x in t] for s in (1,-1) for r,t in zip(P,Q)]
    D=[sign(i) for i in range(2*n)]
    check(A)
    for s in (-1,1):
        tot=sum(cost(A,D,list(u)+[s*x for x in u]) for u in product((-1,1),repeat=n))
        assert tot==2**n*(12*n*n+4*s*G)
    labels=list(product(range(2),range(2),range(n)))
    A=[[sign(c*j+i*k)*(Q if j==i==1 else P)[y][x] for j,k,x in labels] for c,i,y in labels]
    D=[sign(k) for j,k,x in labels]
    check(A)
    for c in (0,1):
        piece=0
        for y in range(n):
            Y=labels.index((c,1,y))
            C=apply(A,[u*v for u,v in zip(A[Y],D)])
            assert dot(C,C)==len(A)**2
            piece+=len(A)**2+sum((1+(g==i))*v*v for (g,i,_),v in zip(labels,C))
        assert piece*2*n*n==n*len(A)**2*(5*n*n+sign(c)*G)

for n in (2,4):
    signs=list(product((-1,1),repeat=n))
    for a in signs:
        for b in signs:
            run(n,a,b)

count=0
n=6
tests=[a for a in product((-1,1),repeat=n) if sum(a)==2]
for c in product(range(-2,6),repeat=n):
    if all(dot(a,c)>0 for a in tests):
        count+=1
        assert sum(c)>0 and sum(abs(n*x-sum(c)) for x in c)<=8*sum(c)
print("All 272 signed Walsh pairs passed both means, both Gram tests and cubic recovery.")
print("Scalar sign inequality checked on",count,"six-coordinate examples.")
