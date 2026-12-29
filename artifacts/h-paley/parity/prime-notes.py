"""Replay the identities on small critical inputs and the 34759 boundary."""
from math import isqrt

def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))

def trace(a, p, n):
    u, v = 2, a
    for _ in range(n):
        u, v = v, a*v-p*u
    return u

def check(p):
    assert prime(p) and p % 16 == 7 and p != 7
    chi = [-1]*p
    for i in range(1, p):
        chi[i*i % p] = 1
    chi[0] = 0
    roots = [t for t in range(p) if (t*t+t+2) % p == 0]
    assert len(roots) == 2
    t, s = roots
    assert chi[t] == chi[s] == -1 and chi[t-1] == chi[s-1] == 1

    def moment(r):
        r %= p
        return sum(chi[x]*chi[x-1]*chi[x-r] for x in range(p))
    A, B, C, D, E = [moment(r) for r in (t,s,-t,t*t,s*s)]
    assert D == -E and D % 16 == 0
    assert (A+B-3*(p+1)) % 32 == 0
    assert (A-B-D-2*C) % 32 == 0
    u = pow(-s,(p+1)//4,p)
    assert (C % 16 == 0) == (chi[(1+u) % p] == -1)
    assert (C % 3 == 0) == (p % 3 == 1)
    v = 2*t+1
    for x in range(p):
        assert ((x*x-5)**2 + (4*x-2*v)**2) % p != 0
    if p % 3 == 1:
        def cube(x):
            return pow(x,(p-1)//3,p) == 1
        for r, W in ((t,A),(s,B),(-t,C),(t*t,D),(s*s,E)):
            r %= p
            delta = (4*r*(1-r))**2 % p
            z = [(4*(1-r+r*r)-3*e) % p for e in range(p) if e**3 % p == delta]
            assert (W % 3 == 0) == any(chi[j] == -1 for j in z)
            if z and W % 3:
                assert ((p+1+W) % 9 == 0 or (p+1-W) % 9 == 0)
        if D % 3 == 0:
            assert cube(2*t) and cube(2*s)
        if D % 3 == 0 and cube(2) and A % 3:
            assert (p+1+A) % 9 == 0 or (p+1-A) % 9 == 0
    for k in range(1,60):
        d = trace(4,p,2*k+1)-4
        assert (d & -d) == 8*(k & -k)
    tau = 1 if p % 32 == 23 else -1
    print((p,t,s), (A+4,B+4,C,D,E), "mod 3", all(j%3 == 0 for j in (A-4*tau,B-4*tau,C,D,E)))

if __name__ == "__main__":
    for p in (71,263,599,2647,4663,5527,9319,34759):
        check(p)
