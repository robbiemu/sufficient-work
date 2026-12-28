"""Local bounded independent controls. Run from repository root, PYTHONPATH=scripts."""
from fractions import Fraction as F
from itertools import product
from math import prod
from exact_tc_t2_fallback import score_bounds

cut = F(1,4)
def score(rows, u, z, label=1):
    a = (0,) + tuple(A+u*B+(u*u+z)*C for A,B,C in rows) + (2,)
    b = (0,) + tuple(row[0] for row in rows) + (2,)
    l,h = score_bounds(a, b, label, 0, 1, 64)
    assert l > cut or h < cut
    return l > cut

# Distinct features do not imply distinct slopes with jitter at one index.
u2=1+F(1,4096)
z2=u2-u2*u2
assert abs(z2)<F(1,40)
for u,z in [(1,0),(u2,z2)]:
    assert u*u+z == u and score([(-4,13,-8)],u,z)
print("one-index collinear accepted features",u2,z2)
# One central logarithm fails to certify two rejections on distinct slopes.
A=[(-4,16,-8)]
B=[(-4,136,-128)]
assert A[0][1]+A[0][2] == B[0][1]+B[0][2] == 8
assert [score(H,1,z) for H in [A,B] for z in (0,F(1,40))]==[False,False,False,True]
print("rejection central measurement collision ok")
# Endpoints and midpoints across all subsets. Minimize each ordinary logit
# independently over a larger box than the true centered errors.
checks=0
minimum=F(100)
for n in range(1,7):
    eta=F(1,4096*n*n)
    for mask in range(1,2**n):
        R=[i for i in range(1,n+1) if mask>>(i-1)&1]
        for s,sign in product(R,[-1,0,1]):
            slope=s+sign*eta
            z=s*(slope-s)
            L={i:prod((slope-j+(-eta if j<i else eta)) for j in R if j!=i) for i in R}
            den=sum(L.values())
            assert den
            P={i:F(L[i],den) for i in R}
            assert min(P.values())>=0 and sum(P.values())==1
            assert all(P[i]*abs(i-s)<=8*eta for i in R)
            lower=0
            for i in R:
                m=abs(i-s)
                lower+=P[i]*(4-8*m*m-F(1+m+m*m,4)-F(33,4)*abs(z))
            assert lower>F(7,2)
            checks+=1
            minimum=min(minimum,lower)
print("repeated slope lower endpoints",checks,"minimum",float(minimum))
# Every nonzero box difference for N<=3, M=1, with each index omitted,
# selected for acceptance, or selected for rejection. Check both shifts.
cases=[0,0,0]
for n in range(1,4):
    I=tuple(range(1,n+1))
    for status in product([-1,0,1],repeat=n):
        accepted=[i for i,t in zip(I,status) if t==1]
        rejected=[i for i,t in zip(I,status) if t==0]
        kind=min(len(accepted),2)
        d=[len(rejected),n+len(rejected),2*n][kind]
        original=[(4-8*i*i,16*i-F(3*(i in accepted),i),-8) for i in I]
        for h in product(range(-1,2),repeat=d):
            if not any(h): continue
            db=[0]*n
            dc=[0]*n
            if kind==0:
                for i,t in zip(rejected,h): db[i-1]=t
            elif kind==1:
                db=list(h[:n])
                for i,t in zip(rejected,h[n:]):
                    db[i-1]-=accepted[0]*t
                    dc[i-1]=t
            else: db,dc=h[:n],h[n:]
            def delta(s,i): return s*db[i-1]+s*s*dc[i-1]
            def shifted(k):
                rows=[(a,b+k*l,c+k*r) for (a,b,c),l,r in zip(original,db,dc)]
                assert max(max(abs(x.numerator),x.denominator) for row in rows for x in row)<=32*n**4
                return rows
            shifted(1)
            found=next(((s,i) for s in accepted for i in I if delta(s,i)),None)
            if found:
                s,i=found
                scale=8*n*n*(1 if delta(s,i)>0 else -1)
            else:
                assert kind < 2
                s=max(rejected,key=lambda i:abs((dc if kind else db)[i-1]))
                scale=F(-3,delta(s,s))
                assert all(abs(scale*delta(s,i))<=3 for i in I)
            assert score(shifted(scale),s,0) == (s in rejected)
            cases[kind]+=1
print("finite differences by 0/1/2+ accepted",cases,"M=1, N=1..3")
