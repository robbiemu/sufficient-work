from fractions import Fraction as Q
from itertools import combinations
from math import comb

def weights(mask, n, B):
    return tuple(B if mask & (1 << i) else Q(1) for i in range(n))

def phi(x, k):
    return (x+k)/(1+k*x)

def deterministic(nmax=8):
    checks = 0
    for n in range(1, nmax+1):
        for B in map(Q, ("1", "9/8", "33/31", "3/2", "2", "5", "31")):
            k = (B-1)/(B+1)
            W = [weights(mask, n, B) for mask in range(2**n)]
            for m in range(n+1):
                t, j = n-m, m%2
                lo, hi = Q(t-j, n), Q(t+j, n)
                d = ((phi(hi,k)-phi(lo,k))/(hi-lo) if j
                     else (1-k*k)/(1+k*lo)**2)
                R = (phi(hi,k)+phi(lo,k))/2
                worst = Q(0)
                for w in W:
                    z = sum(w)
                    actual = sum(abs(a/z-d/n) for a in w[:m])+sum(w[m:])/z
                    worst = max(worst, actual)
                assert worst == R
                known = tuple([1,-1]*(m//2)+[1]*j)
                targets = []
                for s in (1, -1):
                    values = known + (s,)*t
                    w = tuple(B if v == s else Q(1) for v in values)
                    targets.append(sum(a*v for a,v in zip(w,values))/sum(w))
                assert (targets[0]-targets[1])/2 == R
                checks += 1
    return checks

def good_sizes(nmax=12):
    checks = 0
    for n in range(1, nmax+1):
        for r in range(1, n+1):
            hidden = list(combinations(range(n), r))
            for m in range(n+1):
                missed = sum(all(i >= m for i in S) for S in hidden)
                assert Q(missed, len(hidden)) == Q(comb(n-m,r), comb(n,r))
                checks += 1
    return checks

def stability(nmax=12):
    checks = 0
    for n in range(1, nmax+1):
        for pp in range(n+1):
            for pn in range(n+1-pp):
                for np in range(n+1-pp-pn):
                    nn = n-pp-pn-np
                    x, q, zx = (Q(pp+pn-np-nn,n), Q(pp-pn+np-nn,n),
                                Q(pp-pn-np+nn,n))
                    for k in map(Q, ("1/128", "1/32", "1/8", "1/2", "3/4")):
                        c = 1-k*k
                        y = (x+k*zx)/(1+k*q)
                        gap = 1-(y-c*x)/k
                        d = 1-zx
                        assert gap == (d+k*(q-x)+c*x*q)/(1+k*q)
                        assert gap >= (1-k)**2*d/(2*(1+k))
                        if x >= 0 and zx >= 0:
                            # In the test construction use v=X, A the orientation,
                            # and z=XA, giving E(X)=x, E(z)=q, E(A)=zx.
                            bad = (1-zx)/2
                            assert q <= x+2*bad
                            if bad <= Q(1,8):
                                lower=(x+k*(1-2*bad))/(1+k*(x+2*bad))
                                assert y >= lower
                        checks += 1
    return checks

def inverse(n, r, a):
    D = comb(n, r)
    for t in range(r-1, n):
        f0, f1 = Q(comb(t,r),D), Q(comb(t+1,r),D)
        if a <= f1:
            return t + (a-f0)/(f1-f0)
    return Q(n)

if __name__ == "__main__":
    print("Exact deterministic radius instances:", deterministic())
    print("Exhaustively counted hypergeometric misses:", good_sizes())
    print("Stability and planted-sign contingency instances:", stability())
    for a in (Q(1,8),Q(1,4)):
        print("F(64,3,", a, ") =", inverse(64,3,a))
    print("R(n=5,m=3,B=2) =", (phi(Q(3,5),Q(1,3))+phi(Q(1,5),Q(1,3)))/2)
