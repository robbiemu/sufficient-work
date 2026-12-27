"""Tangent rank, finite tilt and the private-space projection. Exact fractions."""
from fractions import Fraction as Q
from itertools import combinations


def rank(rows):
    basis = {}
    for row in rows:
        z = list(map(Q, row))
        for i, x in enumerate(z):
            if x and i in basis:
                z[:] = [a-x*b for a,b in zip(z,basis[i])]
            elif x:
                basis[i] = [a/x for a in z]
                break
    return len(basis)


def tangent(n):
    # Coordinates of Z on the basis (e_i-e_last) of the centered space.
    def cell(r,i,j):
        return [int(a==r)*(int(b==i)-int(b==j))
                for a in range(n) for b in range(n-1)]
    eq = []
    for i,j in combinations(range(n),2):
        eq.extend(cell(r,i,j) for r in range(n) if r not in (i,j))
        eq.append([a-b for a,b in zip(cell(i,i,j),cell(j,i,j))])
    return rank(eq)


def tilt(n,t):
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    assert c*c+s*s==1
    def change(z):
        a,b = z[:2]
        return [(c-1)*a-s*b,s*a+(c-1)*b]+[Q(0)]*(n-2)
    u2 = sum(x*x for i in range(n) for x in change(
        [int(i==j)-Q(1,n) for j in range(n)]))
    h = delta = 0
    for i,j in combinations(range(n),2):
        d = [int(i==r)-int(j==r) for r in range(n)]
        z = change(d)
        same = all(w*(w+v)>0 for w,v in zip(d,z) if w)
        if abs(t)<=Q(1,8):
            assert same
        h += sum(abs(v) for w,v in zip(d,z) if not w)
        delta += sum(abs(w+v) for w,v in zip(d,z))-2
    linear = h-n*u2/2
    if abs(t)<=Q(1,8):
        assert linear == delta and 2*delta > h > 0
    return h,delta,linear


def free_directions():
    edges = list(combinations(range(1,6),2))
    e = lambda ij: edges.index(ij)
    j12,j13,j14,j23,j24 = map(e,[(1,2),(1,3),(1,4),(2,3),(2,4)])
    lam = [Q(0)]*10
    lam[j12],lam[j13],lam[j14],lam[j23],lam[j24] = 2,-1,-1,1,1
    for i in range(1,6):
        assert sum(z*((u==i)-(v==i)) for (u,v),z in zip(edges,lam))==0
    d = [Q(j+2) for j in range(10)]
    d[j23],d[j24] = Q(127,128),Q(125,128)
    normal = lam+[-x*y for x,y in zip(d,lam)]
    def legal(v):
        return sum(a*b for a,b in zip(v,normal)) == 0
    free = [j for j,z in enumerate(lam) if not z]
    assert len(free)==5
    def kept(v):
        return [0 if i in free else z for i,z in enumerate(v)]
    # Test a spanning set of the hyperplane.
    pivot = normal.index(1)
    for i in range(20):
        if i==pivot:
            continue
        v = [Q(j==i) for j in range(20)]
        v[pivot] = -normal[i]
        assert legal(v) and legal(kept(v))
    # A pure available edge defeats an attempted bound on all columns.
    pure = [Q(i==free[0]) for i in range(20)]
    assert legal(pure) and not any(kept(pure))
    # Conversely, projecting away a coupled direction can break membership.
    v = [Q(i==j12)+2*Q(i==j13) for i in range(20)]
    assert legal(v) and v==kept(v)
    v[j13]=0
    assert not legal(v)
    print("free edges",*(edges[i] for i in free),"coupled deletion changes space")


if __name__=="__main__":
    assert __debug__
    for n in range(2,10):
        r = tangent(n)
        assert r==n*(n-1)-(n==2)
        if n>=5:
            for a in (8,64,4096,2**20):
                for sign in (-1,1):
                    tilt(n,Q(sign,a))
            h,delta,linear = tilt(n,Q(1))
            assert delta==0 and linear<0
        print("vertices", n, "tangent dimension", n*(n-1)-r)
    print("40 small rotations and 5 sign-changing controls")
    free_directions()
