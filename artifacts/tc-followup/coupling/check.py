"""Small exact product computations and coupling checks. Python standard library."""
from fractions import Fraction as F
from itertools import permutations,product
from math import cos,pi

if not __debug__:
    raise RuntimeError("Assertions required")


def tr(A):
    return tuple(zip(*A,strict=True))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def gram(A):
    return tuple(tuple(dot(x,y) for y in A) for x in A)


def words(n):
    return tuple(product((-1,1),repeat=n))


def join(A,B):
    return tuple(x+y for x,y in zip(A,B,strict=True))


def eye(n):
    return tuple(tuple(int(j==i) for j in range(n)) for i in range(n))


def zeros(m,n):
    return ((0,)*n,)*m


def negabs(M):
    return tuple(tuple(-abs(v) for v in x) for x in M)


def matrices(M,other=None):
    m,n = len(M),len(M[0])
    P = join(eye(m),negabs(M))
    Q = M+eye(n)
    if other is not None:
        P = join(join(P,negabs(other)),zeros(m,m))
        Q += zeros(n,n)+other
    return P,Q


def scaled(A,B,m,n,x,y):
    """Twice each matrix. The selected diagonals have value 1 for the source."""
    def rows(Z):
        return [[2*v for v in z] for z in Z]
    a,b = rows(A),rows(B)
    for i in range(m):
        a[i][i] = 1+x[i]
    for j in range(n):
        b[m+j][j] = 1+y[j]
    return tuple(map(tuple,a)),tuple(map(tuple,b))


def losses(M,tasks,x,y):
    ans = [0,0]
    for i,row in enumerate(M):
        for j,r in enumerate(row):
            if r and r*x[i]!=y[j]:
                ans[tasks[j]] += 1
    return tuple(ans)


def check(M,tasks,other=None):
    m,n = len(M),len(M[0])
    P,Q = matrices(M,other)
    a,b = scaled(P,Q,m,n,[0]*m,[0]*n)
    C = tuple(tuple(dot(p,q) for q in tr(b)) for p in a)
    assert all(C[i][j]==2*(M[i][j]-abs(M[i][j])) for i in range(m) for j in range(n))
    pairs = set()
    for x in words(m):
        for y in words(n):
            u,v = scaled(P,Q,m,n,x,y)
            errors = tuple(tuple(dot(p,q)-c for q,c in zip(tr(v),row)) for p,row in zip(u,C))
            for i in range(m):
                for j in range(n):
                    assert errors[i][j]==2*(M[i][j]*x[i]-abs(M[i][j])*y[j])
            val = tuple(sum(e*e for row in errors for e,t in zip(row,tasks) if t==k)//16
                        for k in (0,1))
            assert val==losses(M,tasks,x,y)
            pairs.add(val)
    return gram(a+tr(b)),pairs


def compact():
    M = ((1,1),(1,-1))
    counts = {}
    for x,y in product(words(2),repeat=2):
        W = ((1+x[0],-2,-2),(-2,1+x[1],-2))
        V = ((2,2),(2,-2),(1+y[0],1+y[1]))
        A0,B0 = ((1,-2,-2),(-2,1,-2)),((2,2),(2,-2),(1,1))
        C = tuple(tuple(dot(a,b) for b in tr(B0)) for a in A0)
        assert C==((-4,4),(-4,-8))
        vals = tuple(sum((dot(w,v)-c[j])**2 for w,c in zip(W,C)) for j,v in enumerate(tr(V)))
        z = losses(M,(0,1),x,y)
        assert vals==tuple(16*h for h in z)
        counts[z] = counts.get(z,0)+1
    assert min(map(sum,counts))==1 and counts[(0,1)]==counts[(1,0)]==4
    print("compact product, all 16 draws",sorted(counts.items()))


def signed_blocks(pairing):
    return tuple(tuple(-1 if i==j and i<2 else int(pairing[i]==pairing[j])
                       for j in range(4)) for i in range(4))


def iid_price(M,tasks,weights):
    """Uniform input words in each task. Marginals joined by permutation.
    Enumerate conditional weight choices by independent row minimization.
    """
    n = tasks.count(0)
    assert n==tasks.count(1)<=3
    W = words(n)
    def val(a,b):
        cols = (iter(a),iter(b))
        y = tuple(next(cols[j]) for j in tasks)
        return sum(min(sum(weights[tasks[j]] for j,z in enumerate(row) if z and z*s!=y[j])
                       for s in (-1,1)) for row in M)
    costs = [[val(a,b) for b in W] for a in W]
    return F(min(sum(costs[i][j] for i,j in enumerate(p)) for p in permutations(range(len(W)))),len(W))


def same():
    tasks = (0,1,0,1)
    P = signed_blocks((0,0,1,1))
    Q = signed_blocks((0,1,1,0))
    g0,S = check(P,tasks,Q)
    g1,T = check(Q,tasks,P)
    assert len(g0)==8 and g0==g1
    assert (0,0) in S and min(map(sum,T))==2 and {(0,2),(2,0)}<=T
    for price in ((0,1),(1,0),(1,1),(2,5),(7,3)):
        assert iid_price(P,tasks,price)==0
        assert iid_price(Q,tasks,price)==2*min(price)
    print("two 4 by 16 and 16 by 4 products, identical full stacked Gram")
    print("minimum total loss",min(map(sum,S)),min(map(sum,T)),"same with iid blocks")


def cycle(n,frustrated):
    return tuple(tuple(((-1 if frustrated and i==n-1 else 1) if j==(i+1)%n else int(j==i))
                       for j in range(n)) for i in range(n))


def cycles():
    for n in range(2,6):
        tasks = tuple(i%2 for i in range(n))
        A = cycle(n,True)
        _,pairs = check(A,tasks)
        assert min(map(sum,pairs))==1 and {(0,1),(1,0)}<=pairs
        d = n*(1-cos(pi/(2*n)))
        print("length",2*n,"draws",1<<(2*n),"min",min(map(sum,pairs)),"PSD total",round(d,8))


def independent():
    # Four columns on a cycle, one weight sign per degree-two row.
    for frustrated in (False,True):
        C = cycle(4,frustrated)
        for tasks in ((0,1,0,1),(0,0,1,1)):
            cross = tasks[0]!=tasks[1]
            for a,b in ((0,1),(1,0),(1,1),(7,3),(2,5)):
                expected = min(a,b) if cross else F(a+b,2)
                assert iid_price(C,tasks,(a,b))==expected
    # Three-edge alternating path, one- and three-matched conflict choices.
    P = cycle(4,False)[:3]
    for w in ((0,1),(1,0),(1,1),(7,3),(2,5)):
        assert iid_price(P,(0,1,0,1),w)==F(min(w),2)
    print("25 iid-block assignment optima matched the path and cycle formulas")


if __name__=="__main__":
    compact()
    same()
    cycles()
    independent()
