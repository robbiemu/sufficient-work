"""Exact finite checks for the public Walsh comparison. Python standard library."""
from fractions import Fraction
from itertools import combinations

def chi(i,x):
    return (-1)**((i & x).bit_count() % 2)

def walsh(v):
    out=v[:]
    width=1
    while width<len(out):
        for j in range(0,len(out),2*width):
            for k in range(j,j+width):
                a,b=out[k],out[k+width]
                out[k],out[k+width]=a+b,a-b
        width*=2
    return out

def setup(h):
    n=16*h**5
    H=[]
    for j in range(h):
        forbidden=set(H)|{i^j^k for i,j,k in combinations(H,3)}
        H.append(next(x for x in range(h**3) if x not in forbidden))
    assert len({i^j for i,j in combinations(H,2)})==h*(h-1)//2
    g=h**3
    # The tail comprises 2p+3 bits. Its first two are paired.
    tail=[(-1 if x%4==3 else 1)*(1 if x//4<h*h+1 else -1)
          for x in range(8*h*h)]
    assert sum(tail)*2*h*h==len(tail)
    assert max(map(abs,walsh(tail)))*2<=len(tail)
    r=[tail[x//(2*g)] for x in range(n)]
    return n,H,g,r

def run(h):
    n,H,g,r=setup(h)
    P=[(i,j) for i in H for j in H]
    zeta=Fraction(h,100*n)
    mu=2*zeta+Fraction(h,n)
    theta=Fraction(1,2*h*h)
    assert theta**2*n==4*h
    # Fixing g and taking all Walsh correlations checks all possible
    # signed inner rows on each class of the first physical half.
    for s in (1,-1):
        x=[a if chi(g,i)==s else 0 for i,a in enumerate(r)]
        assert max(map(abs,walsh(x)))*4<=n
    checked=0
    for changes in ((),(0,),(1,2,4)):
        a=r[:]
        for i in changes:
            a[i]*=-1
        freq=walsh(a)
        for orientation in (-1,1):
            # Free signs can vary outside the two measured sets.
            b=[orientation if i in H or (i^g) in H else chi(7,i) for i in range(n)]
            for eps in (-1,1):
                measured=0
                for j in H:
                    for shift in (0,g):
                        u=[chi(j^shift,i) for i in range(n)]
                        # Direct raw response via the two constituent Walsh factors.
                        left=walsh([x*y for x,y in zip(r,u)])
                        right=[x*y for x,y in zip(b,walsh([x*y for x,y in zip(a,u)]))]
                        top=[x+eps*y for x,y in zip(left,right)]
                        bottom=[x-eps*y for x,y in zip(left,right)]
                        assert sum(x*x for x in top+bottom)==(2*n)**2
                        measured+=sum(top[i^shift]**2 for i in H)
                direct=2*zeta+Fraction(measured,h*(2*n)**2)
                formula=2*zeta+sum((theta*(i==j)+eps*b[i]*Fraction(freq[i^j],n))**2
                                  for i,j in P)/(2*h)
                assert direct==formula
                if eps*orientation<0:
                    assert direct<Fraction(85,100)*mu
                    if not changes:
                        assert direct==2*zeta
                else:
                    assert Fraction(7,2)*mu<direct<15*mu
                    if not changes:
                        assert direct==2*zeta+Fraction(8*h,n)
                checked+=1
    print(f"h={h} n={n} H={H} checked={checked} public mean={mu} endpoint ratios=1/51,401/51")

def noise_proxy():
    # All random sign choices on a smaller auxiliary Walsh space.
    # Check the mean and variance formulas for a nonconstant mean.
    n=8
    H=[0,1,2]
    h=len(H)
    w=[sum((i^j)==x for i in H for j in H) for x in range(n)]
    assert sum(w)==h*h and sum(x*x for x in w)==h*h+4*h*(h-1)//2
    m=[Fraction(chi(i,5),4) for i in range(n)]
    total=ez=ez2=0
    for bits in range(2**n):
        signs=[chi(bits,1<<j) for j in range(n)]
        prob=Fraction(1)
        for j,s in enumerate(signs):
            prob*=(1+s*m[j])/2
        diff=walsh([s-y for s,y in zip(signs,m)])
        z=sum(x*x*y for x,y in zip(diff,w))/n**2
        total+=prob
        ez+=prob*z
        ez2+=prob*z*z
    assert total==1 and ez==Fraction(h*h,n)*Fraction(15,16)
    K=[[Fraction(sum(w[k]*chi(k,i^j) for k in range(n)),n*n)
        for j in range(n)] for i in range(n)]
    assert sum(x*x for row in K for x in row)==Fraction(sum(x*x for x in w),n**2)
    diag=sum(K[j][j]**2*4*m[j]**2*(1-m[j]**2) for j in range(n))
    off=sum(4*K[i][j]**2*(1-m[i]**2)*(1-m[j]**2) for i,j in combinations(range(n),2))
    assert ez2-ez**2==diag+off
    print(f"noise proxy mean={ez} variance={ez2-ez**2}")

if __name__=='__main__':
    for h in (2,4):
        run(h)
    noise_proxy()
